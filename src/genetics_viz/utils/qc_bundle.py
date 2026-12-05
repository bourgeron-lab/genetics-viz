"""The QC bundle for ghfc-individuals: ghfc-ngs's cohort QC tables, verbatim.

ghfc-individuals (the lab's register of individuals and samples) imports the
sample QC results of ghfc-ngs. Its contract is ghfc-individuals'
``docs/proposals/qc-from-genetics-viz.md`` §5: the values come from the
pipeline's own cohort tables, never from the tab downloads (worded by role,
filtered, dated). A curator downloads this zip from the cohort Sample QC tab
and uploads it on the register's Imports page.

Entries, in this order::

    manifest.tsv            key<TAB>value, see below
    sampleqc/samples.tsv    \\
    sampleqc/pairs.tsv       | cohorts/<NAME>/qc/<NAME>.<label>.<kind>.tsv of the
    sampleqc/flags.tsv       | newest sampleqc label, byte for byte
    sampleqc/inputs.tsv     /
    genomeqc/samples.tsv    \\
    genomeqc/flags.tsv       | the same for the newest genomeqc label
    genomeqc/inputs.tsv     /
    acks.tsv                the curators' acknowledgements of these flags

Either step may be missing: its folder is left out, and so is its label in
the manifest. A table the step did not write is left out too.

``acks.tsv`` is the last row of each key of ``validations/sampleqc.tsv``
(``withdrawn`` included, so the register sees a withdrawal), only for the keys
of a flag in the included flags tables, without ``Note`` (a note can name a
relationship: "adopted", "first cousins"). UPD and aneuploidy validations
also acknowledge flags in the app; they are left out (a later proposal).

The manifest's keys, in this order, each only when known: ``format_version``,
``cohort``, ``ghfc_ngs_version`` (the run that last succeeded at the step, from
the run record), ``sampleqc_label``, ``genomeqc_label``,
``genetics_viz_version``, ``tables_modified_at`` (the newest mtime of the
included tables, UTC). The register identifies a file by its SHA-256, so the
bytes depend on the data only: no time of making (the contract's ``made_at``
is replaced by ``tables_modified_at``), fixed entry order, a fixed entry
date, and stored entries (a deflate stream can change with the zlib build).
"""

import io
import logging
import zipfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from typing import Any, Iterable, List, Optional, Set, Tuple

from . import genome_qc, sample_qc
from .cohort_state import read_cohort_state
from .sample_qc_acks import AckKey, ack_decisions

logger = logging.getLogger(__name__)

FORMAT_VERSION = 1

#: The tables of each step, in bundle order.
SAMPLEQC_KINDS = ("samples", "pairs", "flags", "inputs")
GENOMEQC_KINDS = ("samples", "flags", "inputs")

#: ``validations/sampleqc.tsv``'s header without ``Note``.
ACK_COLUMNS = ["Flag", "FID", "SampleA", "SampleB", "Status", "User", "Timestamp"]

#: Every entry's date: the zip format's earliest.
_ENTRY_TIME = (1980, 1, 1, 0, 0, 0)


@dataclass
class BundleSources:
    """What the bundle of a cohort would hold."""

    cohort: str
    sampleqc_label: Optional[str] = None
    genomeqc_label: Optional[str] = None
    #: ``(entry name, path)`` of every included table, in bundle order.
    tables: List[Tuple[str, Path]] = field(default_factory=list)

    @property
    def empty(self) -> bool:
        return not self.tables


def bundle_sources(cohort: Any) -> BundleSources:
    """The newest sampleqc and genomeqc labels of the cohort and their tables.

    Each step keeps only its own labels (``#step`` of ``inputs.tsv``), so a
    genomeqc label in the shared ``qc/`` directory is never read as sampleqc.
    """
    out = BundleSources(cohort=cohort.name)
    qc_dir = sample_qc.get_cohort_qc_dir(cohort)
    labels = sample_qc.find_qc_labels(qc_dir, cohort.name)
    if labels:
        out.sampleqc_label = labels[0]
        for kind in SAMPLEQC_KINDS:
            path = sample_qc.qc_path(qc_dir, cohort.name, labels[0], kind)
            if path.is_file():
                out.tables.append((f"sampleqc/{kind}.tsv", path))
    gqc_dir = genome_qc.get_cohort_gqc_dir(cohort)
    gqc_labels = genome_qc.find_cohort_gqc_labels(gqc_dir, cohort.name)
    if gqc_labels:
        out.genomeqc_label = gqc_labels[0]
        for kind in GENOMEQC_KINDS:
            path = genome_qc.gqc_path(gqc_dir, cohort.name, gqc_labels[0], kind)
            if path.is_file():
                out.tables.append((f"genomeqc/{kind}.tsv", path))
    return out


def has_bundle(cohort: Any) -> bool:
    """Whether the cohort has a sampleqc or genomeqc table to bundle."""
    return not bundle_sources(cohort).empty


def _flag_keys(sources: BundleSources) -> Set[AckKey]:
    """The acknowledgement keys of every flag in the included flags tables."""
    keys: Set[AckKey] = set()
    for name, path in sources.tables:
        if name == "sampleqc/flags.tsv":
            rows = sample_qc.flag_rows(sample_qc.read_qc_table(path))
        elif name == "genomeqc/flags.tsv":
            rows = genome_qc.flag_rows(genome_qc.read_gqc_table(path))
        else:
            continue
        keys.update(f.ack_key for f in rows)
    return keys


def acks_tsv(data_dir: Path, flag_keys: Iterable[AckKey]) -> str:
    """``acks.tsv``: the last decision on each of ``flag_keys``, sorted by key."""
    wanted = set(flag_keys)
    decisions = ack_decisions(data_dir)
    lines = ["\t".join(ACK_COLUMNS)]
    for key in sorted(k for k in decisions if k in wanted):
        row = decisions[key]
        lines.append("\t".join(row.get(c) or "" for c in ACK_COLUMNS))
    return "\n".join(lines) + "\n"


def _app_version() -> str:
    try:
        return metadata.version("genetics-viz")
    except metadata.PackageNotFoundError:
        return "unknown"


def ghfc_ngs_version(cohort: Any, steps: Iterable[str]) -> Optional[str]:
    """The ghfc-ngs version of the run that last succeeded at the first of ``steps``.

    Read from the run record (``.ghfc-ngs.state.json``): the step's own last
    success, matched by run id to a record that names the version. ``None``
    when the record, the step's run or its version is not known: no guess
    from another run, which may not have written the tables.
    """
    try:
        state = read_cohort_state(cohort.path)
    except Exception:
        logger.warning(
            "Failed to read the run record of %s", cohort.name, exc_info=True
        )
        return None
    if state is None or state.unsupported:
        return None
    records = [state.last_successful_run, state.last_run, *state.history]
    for step in steps:
        runs = state.by_step.get(step)
        run_id = runs.last_success.run_id if runs and runs.last_success else None
        if not run_id:
            continue
        for record in records:
            if record is not None and record.run_id == run_id:
                if record.pipeline_version:
                    return record.pipeline_version
    return None


def _modified_at(paths: Iterable[Path]) -> str:
    newest = max(p.stat().st_mtime for p in paths)
    stamp = datetime.fromtimestamp(int(newest), tz=timezone.utc)
    return stamp.isoformat(timespec="seconds")


def manifest_tsv(cohort: Any, sources: BundleSources, app_version: str) -> str:
    """``manifest.tsv``: one ``key<TAB>value`` line each, fixed order."""
    steps = [
        step
        for step, label in (
            ("sampleqc", sources.sampleqc_label),
            ("genomeqc", sources.genomeqc_label),
        )
        if label
    ]
    entries: List[Tuple[str, Optional[str]]] = [
        ("format_version", str(FORMAT_VERSION)),
        ("cohort", sources.cohort),
        ("ghfc_ngs_version", ghfc_ngs_version(cohort, steps)),
        ("sampleqc_label", sources.sampleqc_label),
        ("genomeqc_label", sources.genomeqc_label),
        ("genetics_viz_version", app_version),
        ("tables_modified_at", _modified_at(p for _, p in sources.tables)),
    ]
    return "".join(f"{k}\t{v}\n" for k, v in entries if v)


def _entry(name: str) -> zipfile.ZipInfo:
    info = zipfile.ZipInfo(name, date_time=_ENTRY_TIME)
    info.compress_type = zipfile.ZIP_STORED
    info.create_system = 3  # Unix, whatever the platform
    info.external_attr = 0o644 << 16
    return info


def build_qc_bundle(
    cohort: Any, data_dir: Path, app_version: Optional[str] = None
) -> bytes:
    """The bundle of ``cohort``; ``b""`` without a table to bundle.

    Blocking I/O over the data mount: run it off the event loop.
    """
    sources = bundle_sources(cohort)
    if sources.empty:
        return b""
    entries: List[Tuple[str, bytes]] = [
        (
            "manifest.tsv",
            manifest_tsv(cohort, sources, app_version or _app_version()).encode(),
        )
    ]
    entries += [(name, path.read_bytes()) for name, path in sources.tables]
    entries.append(("acks.tsv", acks_tsv(data_dir, _flag_keys(sources)).encode()))
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        for name, content in entries:
            archive.writestr(_entry(name), content)
    return buffer.getvalue()
