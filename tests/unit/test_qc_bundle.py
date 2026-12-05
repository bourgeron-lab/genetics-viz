"""The QC bundle for ghfc-individuals: ghfc-ngs's cohort tables, verbatim."""

import csv
import io
import json
import os
import zipfile
from datetime import datetime, timezone

import datagen

from genetics_viz.utils import qc_bundle
from genetics_viz.utils import sample_qc_acks as acks


class Cohort:
    def __init__(self, data_dir, name="DEMO"):
        self.name = name
        self.path = data_dir / "cohorts" / name


def _qc(data_dir, label, kind):
    return data_dir / "cohorts" / "DEMO" / "qc" / f"DEMO.{label}.{kind}.tsv"


def _open(content: bytes) -> zipfile.ZipFile:
    return zipfile.ZipFile(io.BytesIO(content))


def _manifest(archive: zipfile.ZipFile) -> dict:
    lines = archive.read("manifest.tsv").decode().splitlines()
    return dict(line.split("\t") for line in lines)


def _acks(archive: zipfile.ZipFile):
    reader = csv.DictReader(
        io.StringIO(archive.read("acks.tsv").decode()), delimiter="\t"
    )
    return reader.fieldnames, list(reader)


def _append_acks(data_dir, *rows):
    with open(acks.ack_file(data_dir), "a") as f:
        for row in rows:
            f.write("\t".join(row) + "\n")


def test_the_cohort_tables_byte_for_byte(data_dir):
    datagen.add_genomeqc_tables(data_dir)
    archive = _open(qc_bundle.build_qc_bundle(Cohort(data_dir), data_dir, "9.9.9"))
    assert archive.namelist() == [
        "manifest.tsv",
        "sampleqc/samples.tsv",
        "sampleqc/pairs.tsv",
        "sampleqc/flags.tsv",
        "sampleqc/inputs.tsv",
        "genomeqc/samples.tsv",
        "genomeqc/flags.tsv",
        "genomeqc/inputs.tsv",
        "acks.tsv",
    ]
    # The genomeqc label shares the qc/ directory and the file names: each
    # folder holds its own step's tables.
    for kind in qc_bundle.SAMPLEQC_KINDS:
        source = _qc(data_dir, datagen.QC_LABEL, kind)
        assert archive.read(f"sampleqc/{kind}.tsv") == source.read_bytes()
    for kind in qc_bundle.GENOMEQC_KINDS:
        source = _qc(data_dir, datagen.GQC_LABEL, kind)
        assert archive.read(f"genomeqc/{kind}.tsv") == source.read_bytes()
    manifest = _manifest(archive)
    assert list(manifest) == [
        "format_version",
        "cohort",
        "sampleqc_label",
        "genomeqc_label",
        "genetics_viz_version",
        "tables_modified_at",
    ]
    assert manifest["format_version"] == "1" and manifest["cohort"] == "DEMO"
    assert manifest["sampleqc_label"] == datagen.QC_LABEL
    assert manifest["genomeqc_label"] == datagen.GQC_LABEL
    assert manifest["genetics_viz_version"] == "9.9.9"
    # Not the time of making: the newest table (the genomeqc ones, a second later).
    newest = int(os.stat(_qc(data_dir, datagen.GQC_LABEL, "flags")).st_mtime)
    assert manifest["tables_modified_at"] == datetime.fromtimestamp(
        newest, tz=timezone.utc
    ).isoformat(timespec="seconds")
    for info in archive.infolist():
        assert info.date_time == (1980, 1, 1, 0, 0, 0)
        assert info.compress_type == zipfile.ZIP_STORED


def test_the_same_data_gives_the_same_bytes(data_dir):
    datagen.add_genomeqc_tables(data_dir)
    cohort = Cohort(data_dir)
    first = qc_bundle.build_qc_bundle(cohort, data_dir, "1.0.0")
    assert qc_bundle.build_qc_bundle(cohort, data_dir, "1.0.0") == first
    # A new acknowledgement changes the file; a flag of another cohort does not.
    _append_acks(
        data_dir,
        ["CELL_LINE", "1001", "S3", "", "confirmed", "", "bob", "2026-12-01T09:00"],
    )
    second = qc_bundle.build_qc_bundle(cohort, data_dir, "1.0.0")
    assert second != first
    _append_acks(
        data_dir,
        ["LOW_DEPTH", "9999", "X1", "", "explained", "", "bob", "2026-12-01T09:01"],
    )
    assert qc_bundle.build_qc_bundle(cohort, data_dir, "1.0.0") == second


def test_acks_of_these_flags_without_notes(data_dir):
    datagen.add_genomeqc_tables(data_dir)
    _append_acks(
        data_dir,
        # A genome QC flag: its ack key is Sample QC's.
        ["CELL_LINE", "1001", "S3", "", "confirmed", "lab note", "bob", "2026-12-01"],
        # No such flag in the cohort tables.
        ["NOT_PARENT", "1001", "S9", "S3", "explained", "x", "bob", "2026-12-01"],
        # An unknown status is not a decision: the earlier row stands.
        ["SEX_MISMATCH", "AU-X-1", "S6", "", "maybe", "", "bob", "2026-12-02"],
    )
    archive = _open(qc_bundle.build_qc_bundle(Cohort(data_dir), data_dir))
    columns, rows = _acks(archive)
    assert columns == qc_bundle.ACK_COLUMNS and "Note" not in columns
    by_key = {(r["Flag"], r["FID"], r["SampleA"], r["SampleB"]): r for r in rows}
    assert set(by_key) == {
        ("CELL_LINE", "1001", "S3", ""),
        ("CONSANGUINITY", "1001", "S1", "S2"),
        ("CRYPTIC_RELATED", "1001,AU-X-1", "S2", "S5"),
        ("POSSIBLE_CONTAMINATION", "1001", "S3", ""),
        ("SEX_MISMATCH", "AU-X-1", "S6", ""),
    }
    # The last row of a key, a withdrawal included.
    assert by_key[("POSSIBLE_CONTAMINATION", "1001", "S3", "")]["Status"] == "withdrawn"
    assert by_key[("SEX_MISMATCH", "AU-X-1", "S6", "")]["Status"] == "explained"
    assert by_key[("CELL_LINE", "1001", "S3", "")]["User"] == "bob"
    text = archive.read("acks.tsv").decode()
    assert "cousins" not in text and "lab note" not in text
    # read_acks stands on the same decisions, without the withdrawn one.
    standing = acks.read_acks(data_dir)
    assert ("POSSIBLE_CONTAMINATION", "1001", "S3", "") not in standing
    assert standing[("SEX_MISMATCH", "AU-X-1", "S6", "")].status == "explained"


def test_without_genome_qc_its_folder_and_acks_are_left_out(data_dir):
    _append_acks(
        data_dir,
        ["CELL_LINE", "1001", "S3", "", "confirmed", "", "bob", "2026-12-01"],
    )
    archive = _open(qc_bundle.build_qc_bundle(Cohort(data_dir), data_dir))
    assert not [n for n in archive.namelist() if n.startswith("genomeqc/")]
    assert "genomeqc_label" not in _manifest(archive)
    _, rows = _acks(archive)
    assert "CELL_LINE" not in {r["Flag"] for r in rows}


def test_genome_qc_alone_and_neither(data_dir):
    datagen.add_genomeqc_tables(data_dir)
    for kind in ("samples", "pairs", "flags", "inputs"):
        _qc(data_dir, datagen.QC_LABEL, kind).unlink()
    cohort = Cohort(data_dir)
    archive = _open(qc_bundle.build_qc_bundle(cohort, data_dir))
    assert archive.namelist() == [
        "manifest.tsv",
        "genomeqc/samples.tsv",
        "genomeqc/flags.tsv",
        "genomeqc/inputs.tsv",
        "acks.tsv",
    ]
    assert "sampleqc_label" not in _manifest(archive)
    _, rows = _acks(archive)
    assert rows == []  # every standing ack is of a Sample QC flag
    for kind in ("samples", "flags", "inputs"):
        _qc(data_dir, datagen.GQC_LABEL, kind).unlink()
    assert not qc_bundle.has_bundle(cohort)
    assert qc_bundle.build_qc_bundle(cohort, data_dir) == b""


def test_the_ghfc_ngs_version_of_the_step_run(data_dir):
    cohort = Cohort(data_dir)
    # The default run record ran ancestry and roh only: no version is guessed.
    archive = _open(qc_bundle.build_qc_bundle(cohort, data_dir))
    assert "ghfc_ngs_version" not in _manifest(archive)

    path = cohort.path / ".ghfc-ngs.state.json"
    state = json.loads(path.read_text())
    qc_run = dict(
        state["last_run"],
        run_id="run-2",
        pipeline={"version": "1.3.0", "commit_id": "0123456789"},
        steps_requested=["sampleqc"],
        completion={"sampleqc": {"done": 3, "total": 3, "pct": 100.0}},
    )
    state["history"] = [qc_run, *state["history"]]
    state["last_run_by_step"] = {
        "sampleqc": {
            "last": {"run_id": "run-2", "status": "success"},
            "last_success": {"run_id": "run-2", "status": "success"},
        }
    }
    path.write_text(json.dumps(state))
    manifest = _manifest(_open(qc_bundle.build_qc_bundle(cohort, data_dir)))
    assert manifest["ghfc_ngs_version"] == "1.3.0"
    assert list(manifest)[2] == "ghfc_ngs_version"
