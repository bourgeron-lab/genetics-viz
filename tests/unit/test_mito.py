"""The mito step's tables (utils/mito.py): discovery, reading, display rules."""

import os
from types import SimpleNamespace

import datagen
import pytest

from genetics_viz.utils import mito


@pytest.fixture
def demo(data_dir):
    datagen.add_mito(data_dir)
    return SimpleNamespace(
        path=data_dir / "cohorts" / "DEMO", name="DEMO", params_file=None
    )


@pytest.fixture
def family(data_dir, demo):
    return mito.load_family_mito(data_dir, "1001")


def _by(rows, variant, sample=None):
    return next(
        r
        for r in rows
        if r["variant"] == variant and (sample is None or r["sample"] == sample)
    )


# ---------------------------------------------------------------------------
# Discovery and reading
# ---------------------------------------------------------------------------


def test_probes_and_labels(data_dir, demo):
    assert mito.probe_family_mito(data_dir, "1001")
    assert not mito.probe_family_mito(data_dir, "1002")
    assert mito.probe_cohort_mito(demo)
    assert mito.find_family_labels(data_dir, "1001") == ["mt_v1"]


def test_the_params_label_wins_over_the_newest(data_dir, demo, tmp_path):
    directory = mito.cohort_mito_dir(demo)
    for kind in ("samples", "sites", "artefacts"):
        src = directory / f"DEMO.mt_v1.{kind}.tsv"
        dest = directory / f"DEMO.mt_v2.{kind}.tsv"
        dest.write_text(src.read_text())
        os.utime(src, (1_700_000_000, 1_700_000_000))
    assert mito.load_cohort_mito(demo).label == "mt_v2"
    params = tmp_path / "DEMO.params.yml"
    params.write_text("mito_label: mt_v1\n")
    demo.params_file = params
    assert mito.load_cohort_mito(demo).label == "mt_v1"
    # A label never written falls back to the newest.
    assert mito.pick_label(["mt_v2", "mt_v1"], "mt_v9") == "mt_v2"


def test_family_tables_and_member_metrics(family):
    assert family.label == "mt_v1"
    assert {r["sample"] for r in family.lineage} == {"S1", "S2", "S3"}
    assert set(family.samples) == {"S1", "S2", "S3"}
    s3 = family.samples["S3"]
    assert s3["mtcn"] == 175.0 and s3["haplogroup"] == "H1c3"
    # Missing values are null, integers stay integers.
    assert s3["contamination_level"] is None
    assert isinstance(s3["n_het"], int)
    assert family.status_of("S1") == "CELL_LINE"
    row = next(
        r for r in family.transmission if r["pos"] == 5460 and r["sample"] == "S3"
    )
    assert row["tier"] == "HET" and row["transmission"] == "de_novo"
    assert row["mother_level"] == pytest.approx(0.002)


def test_cohort_tables(demo):
    data = mito.load_cohort_mito(demo)
    assert len(data.samples) == 6 and len(data.artefacts) == 2
    # family_id is a string even when numeric-looking.
    assert {r["family_id"] for r in data.samples} == {"1001", "1002", "AU-X-1"}
    assert mito.status_counts(data.samples) == {
        "OK": 2, "CONTAMINATED": 1, "CELL_LINE": 1, "HYPERMUTATED": 1, "LOW_MTCN": 1,
    }  # fmt: skip


def test_missing_columns_are_added_as_nulls(tmp_path):
    path = tmp_path / "x.tsv"
    path.write_text("pos\tref\talt\n263\tA\tG\n")
    df = mito.read_mito_table(path, "sites")
    assert "flags" in df.columns and df["flags"][0] is None
    assert mito.read_mito_table(tmp_path / "missing.tsv", "sites") is None


# ---------------------------------------------------------------------------
# Display rules
# ---------------------------------------------------------------------------


def test_low_tier_is_hidden_until_the_toggle(family):
    hidden = mito.transmission_rows(family.transmission)
    assert not [r for r in hidden if r["_tier"] == "LOW"]
    # An allele seen only at LOW goes whole, with its members' counts rows.
    assert not [r for r in hidden if r["variant"] == "m.16129G>A"]
    shown = mito.transmission_rows(family.transmission, show_low=True)
    assert _by(shown, "m.16129G>A", "S3")["tier"] == "LOW"
    assert len(shown) == len(family.transmission)


def test_filtered_calls_and_artefact_sites_are_greyed(family):
    rows = mito.transmission_rows(family.transmission)
    filtered = _by(rows, "m.9477G>A", "S2")
    assert filtered["_muted"] and "strand_bias" in filtered["note"]
    # The child's level from the counts has no filter of its own.
    assert not _by(rows, "m.9477G>A", "S3")["_muted"]
    artefact = _by(rows, "m.12684G>A", "S3")
    assert artefact["_muted"] and "artefact site" in artefact["note"]
    assert not _by(rows, "m.5460G>A", "S3")["_muted"]


def test_a_cell_line_heteroplasmy_is_greyed_its_homoplasmy_not(family):
    rows = mito.transmission_rows(family.transmission)
    het = _by(rows, "m.4216T>C", "S1")
    assert het["_muted"] and het["status"] == "Cell line"
    assert "Cell line" in het["note"]
    assert not _by(rows, "m.263A>G", "S1")["_muted"]


@pytest.mark.parametrize("status", ["CELL_LINE", "CONTAMINATED", "HYPERMUTATED"])
def test_each_greyed_status(status):
    row = {"tier": "HET", "gatk_filter": "PASS", "called": "yes"}
    assert mito.muted_reasons(row, status)
    assert not mito.muted_reasons({**row, "tier": "HOM"}, status)
    assert not mito.muted_reasons(row, "LOW_MTCN")


def test_mother_and_child_side_by_side(family):
    rows = mito.transmission_rows(family.transmission)
    child = _by(rows, "m.302A>AC", "S3")
    assert (child["level"], child["mother_level"]) == ("45.0%", "30.0%")
    assert child["shift"] == "↑15.0 pts"
    assert child["transmission_badges"][0]["label"] == "inherited"
    assert _by(rows, "m.9477G>A", "S3")["transmission"] == "lost"


def test_member_selection(family):
    rows = mito.transmission_rows(family.transmission, members=["S3"])
    assert {r["sample"] for r in rows} == {"S3"}


def test_member_cards_and_lineage_wording(family):
    cards = {c["sample"]: c for c in mito.member_cards(family, ["S1", "S3"], True)}
    assert cards["S1"]["status"]["label"] == "Cell line"
    assert cards["S3"]["haplogroup"] == "H1c3"
    assert cards["S3"]["maternal"]["label"] == "Maternal line consistent"
    assert mito.lineage_summary(family, ["S2", "S3"], True)[0] == (
        "Maternal line consistent (H1c3)"
    )
    assert mito.lineage_summary(family, ["S1"], True)[0].startswith("No mother")


def test_a_maternal_mismatch_is_neutral_for_readers():
    assert mito.maternal_check_info("MISMATCH", True)["label"].startswith(
        "Maternal mismatch"
    )
    reader = mito.maternal_check_info("MISMATCH", False)["label"]
    assert "mother" not in reader.lower() and "swap" not in reader.lower()


def test_site_rows_hide_low_and_grey_artefacts(demo):
    data = mito.load_cohort_mito(demo)
    rows = mito.site_rows(data.sites)
    variants = {r["variant"] for r in rows}
    assert "m.16129G>A" not in variants  # LOW only
    assert "m.16129G>A" in {
        r["variant"] for r in mito.site_rows(data.sites, show_low=True)
    }
    assert _by(rows, "m.12684G>A")["_muted"]
    assert _by(rows, "m.8860A>G")["_muted"]  # numt_like
    assert not _by(rows, "m.263A>G")["_muted"]
    assert _by(rows, "m.263A>G")["hom"] == "6/6"
    kept = mito.site_rows(data.sites, hide_greyed=True)
    assert not [r for r in kept if r["_muted"]]
    assert {r["gene"] for r in mito.site_rows(data.sites, gene="nd1")} == {"MT-ND1"}
    assert [r["variant"] for r in mito.site_rows(data.sites, gene="302")] == [
        "m.302A>AC"
    ]
    assert {
        r["locus_class"] for r in mito.site_rows(data.sites, locus_class="rRNA")
    } == {"rRNA"}
    assert all(
        r["het"] != "0/6" for r in mito.site_rows(data.sites, heteroplasmic_only=True)
    )


def test_cohort_sample_rows_follow_the_filter_and_grey(demo):
    data = mito.load_cohort_mito(demo)
    rows = mito.cohort_sample_rows(
        data.samples, {("1001", "S3"), ("1002", "S4")}, "DEMO", True
    )
    assert [r["sample"] for r in rows] == ["S3", "S4"]
    s4 = rows[1]
    assert s4["_muted"] and s4["status"] == "Contaminated"
    assert s4["_href"] == "/cohort/DEMO/family/1002?tab=mt"
    assert not rows[0]["_muted"]


def test_nothing_is_worded_as_pathogenic():
    text = str(mito.CONFIG).lower()
    for word in ("pathogenic", "reportable", "acmg"):
        assert word not in text
