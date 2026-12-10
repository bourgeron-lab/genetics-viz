"""The family report: what the family page shows, gathered for a clinician.

The report goes to the referring clinician of a family's centre, who decides
whether to recontact the family. It is not addressed to patients. It recaps:
- the pedigree;
- ancestry;
- Sample QC issues;
- runs of homozygosity;
- a few polygenic scores;
- aneuploidies;
- UPDs;
- the curators' pathogenic and uncertain diagnostics;
- short methods.

Only curators produce it, so it uses the curator wording throughout.

:func:`build_family_report` is blocking and pure. It reads no
``app.storage``: the caller resolves the user on the event loop and runs it
in ``asyncio.to_thread``. Each section is a :class:`Section`, either
``available`` with rows, or not, with the reason. A missing file is a
degraded state, as in the tabs, never an error. :mod:`report_html` renders
the result.

Wording, the traits shown and the methods live in ``config/report.yaml``.
"""

import logging
import math
from dataclasses import dataclass, field
from datetime import datetime
from importlib import metadata
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import polars as pl
import yaml

from genetics_viz.components.diagnostic_loader import load_family_diagnostics
from genetics_viz.models import is_dummy_id
from genetics_viz.components.validation_loader import (
    add_validation_status_to_row,
    load_validation_map,
    merge_validation_maps,
)

from . import aneuploidy as aneuploidy_utils
from . import genome_qc
from . import roh as roh_utils
from . import sample_qc as qc_utils
from . import upd as upd_utils
from . import upd_calls
from .ancestry import (
    AncestryFiles,
    ancestry_export,
    find_ancestry_files,
    get_region_color,
    load_reference_pcs,
    pgs_export,
)
from .ancestry_plots import zoom_window
from .cohort_state import read_cohort_state
from .cytobands import get_cytoband_range
from . import acmg
from .diagnostic_badges import CONFLICTING, verdict_label
from .diagnostic_labels import describe_aneuploidy, describe_str, describe_upd
from .mei_curation import describe as describe_mei
from .mito_curation import describe as describe_mt
from .diagnostic_snapshot import has_snapshot
from .export import person
from .pedigree_labels import PHENO_COLORS, normalize_pheno, normalize_sex
from .pedigree_svg import PedigreePerson, pedigree_svg
from .pipeline_params import load_params
from .family_status import (
    SOLVING_VERDICTS,
    StatusRecord,
    family_statuses,
    status_label,
)
from .report_summaries import FamilySummary, latest_family_summary
from .report_svg import Marker, ordinal, pca_svg, percentile, pgs_distribution_svg
from .sample_qc_acks import ack_summary, load_acks, split_acknowledged
from .str_eh import find_eh_labels, get_family_eh_dir
from .validation_files import VALIDATION_TYPES, validation_path
from .vep import get_consequence_impact, get_consequence_priority

logger = logging.getLogger(__name__)

_CONFIG_PATH = Path(__file__).parent.parent / "config" / "report.yaml"


def _load_config() -> Dict[str, Any]:
    with open(_CONFIG_PATH, "r") as f:
        return yaml.safe_load(f) or {}


CONFIG: Dict[str, Any] = _load_config()

_SEX_TEXT = {"1": "Male", "2": "Female", "-9": "Unknown"}

#: Under a dummy's ID; under a dummy father/mother, shorter (narrow columns).
DUMMY_REPORT_NOTE = "dummy, not sequenced"
DUMMY_PARENT_NOTE = "dummy"
DUMMY_REPORT_FOOTNOTE = (
    "Greyed rows are dummy members: individuals who were not sequenced and are"
    " listed only to link relatives in the pedigree (for instance the shared"
    " parents of twins). No result is reported for them."
)
_PHENO_TEXT = {"2": "Affected", "1": "Unaffected", "-9": "Unknown"}

#: Acrocentric chromosomes: their p arm holds no assessable sequence.


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------


@dataclass
class Plot:
    caption: str
    svg: str
    note: str = ""
    #: CSS width of the plot's box, for an SVG drawn at ``width="100%"``.
    width: str = ""


@dataclass
class Section:
    """One block of the report."""

    key: str
    title: str
    available: bool = True
    #: Why the section is empty or missing, or what it found in one sentence.
    note: str = ""
    #: ``(key, header)`` of the table, in order.
    columns: List[Tuple[str, str]] = field(default_factory=list)
    rows: List[Dict[str, Any]] = field(default_factory=list)
    plots: List[Plot] = field(default_factory=list)
    #: Short paragraphs under the table.
    footnotes: List[str] = field(default_factory=list)
    #: Something the clinician should look at (drawn as an alert).
    attention: bool = False
    #: The line under "Results at a glance"; the note when empty.
    glance: str = ""

    @classmethod
    def missing(cls, key: str, title: str, reason: str) -> "Section":
        return cls(key=key, title=title, available=False, note=reason)


@dataclass
class FamilyReport:
    family_id: str
    cohort_name: str
    generated_at: str
    generated_by: str
    app_version: str
    pipeline: str
    summary: Optional[FamilySummary]
    sections: List[Section]
    methods: List[Tuple[str, str]]
    title: str = CONFIG.get("title", "")
    subtitle: str = CONFIG.get("subtitle", "")
    audience: str = CONFIG.get("audience", "")
    disclaimer: str = CONFIG.get("disclaimer", "")
    methods_source: str = CONFIG.get("methods_source", "")
    #: The curator's review status, without its comment (an internal note).
    status: Optional[StatusRecord] = None

    @property
    def status_text(self) -> str:
        """``Solved (alice, 2026-11-18)``; empty when no curator set one."""
        if self.status is None:
            return ""
        return f"{status_label(self.status.status)} ({self.status.user}, {self.status.date})"

    @property
    def document_title(self) -> str:
        """The browser's default PDF file name."""
        parts = [self.cohort_name, self.family_id, "report", self.generated_at[:10]]
        return "_".join(p.replace(" ", "-") for p in parts if p)

    def section(self, key: str) -> Optional[Section]:
        return next((s for s in self.sections if s.key == key), None)


@dataclass
class _Member:
    iid: str
    father: str
    mother: str
    sex: str
    phenotype: str

    @property
    def color(self) -> str:
        return PHENO_COLORS.get(self.phenotype, PHENO_COLORS["-9"])


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _float(value: Any) -> Optional[float]:
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _fmt(value: Any, digits: int = 3) -> str:
    f = _float(value)
    return "—" if f is None else f"{f:.{digits}f}"


def _truthy(value: Any) -> bool:
    """``is_outlier`` is written as ``True``/``False`` text by the pipeline."""
    if isinstance(value, str):
        return value.strip().lower() in ("true", "1", "yes")
    return bool(value)


def _by_value(rows: List[Dict[str, Any]], key: str) -> str:
    """``"EUR: S1, S2 · CSA: S3"``, or ``"EUR (3 individuals)"`` for one value."""
    groups: Dict[str, List[str]] = {}
    for r in rows:
        groups.setdefault(str(r.get(key) or "—"), []).append(str(r.get("iid") or ""))
    if len(groups) == 1:
        ((value, ids),) = groups.items()
        return f"{value} ({len(ids)} individual{'s' if len(ids) > 1 else ''})"
    return " · ".join(f"{value}: {', '.join(ids)}" for value, ids in groups.items())


def _app_version() -> str:
    try:
        return metadata.version("genetics-viz")
    except metadata.PackageNotFoundError:
        return "unknown"


def _pipeline_text(cohort: Any) -> str:
    if cohort is None:
        return "not recorded (family opened outside its cohort)"
    try:
        state = read_cohort_state(cohort.path)
    except Exception:
        logger.warning(
            "Failed to read the run record of %s", cohort.name, exc_info=True
        )
        state = None
    run = state.reference_run if state is not None and not state.unsupported else None
    if run is None:
        return "not recorded"
    text = f"ghfc-ngs {run.pipeline_version or '?'}"
    if run.short_commit:
        text += f" (commit {run.short_commit})"
    if run.finished_at is not None:
        text += f", run of {run.finished_at.date().isoformat()}"
    return text


class _Defaults(dict):
    def __missing__(self, key: str) -> str:
        return "n/a"


def _upd_label(data_dir: Path, family_id: str) -> str:
    """The upd step's newest label of the family, ``n/a`` without one."""
    try:
        labels = upd_calls.find_upd_labels(
            upd_calls.get_family_upd_dir(data_dir, family_id), family_id
        )
    except OSError:
        labels = []
    return labels[0] if labels else "n/a"


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------


def _parent_cells(m: _Member) -> Dict[str, str]:
    """The father/mother cells, a dummy parent noted under its ID."""
    cells = {"father": m.father or "—", "mother": m.mother or "—"}
    for key, parent in (("father", m.father), ("mother", m.mother)):
        if is_dummy_id(parent):
            cells[f"_{key}_note"] = DUMMY_PARENT_NOTE
    return cells


_SEX_KARYOTYPE = {"1": "XY", "2": "XX"}


def _karyotype_note(sex: str, karyotype: Optional[str]) -> str:
    """The observed karyotype, when atypical or not the declared sex's."""
    if not karyotype or karyotype in ("—", "unknown"):
        return ""
    if not qc_utils.is_typical_karyotype(karyotype):
        return karyotype
    expected = _SEX_KARYOTYPE.get(sex)
    return karyotype if expected and karyotype != expected else ""


def _pedigree_plot(
    family_id: str,
    members: List[_Member],
    dummies: Sequence[_Member],
    karyotypes: Dict[str, str],
) -> Optional[Plot]:
    """The drawing above the family table, sized from its layout."""
    people = [
        PedigreePerson(
            m.iid, m.father, m.mother, m.sex, m.phenotype,
            note=_karyotype_note(m.sex, karyotypes.get(m.iid)),
        )
        for m in members
    ] + [
        PedigreePerson(d.iid, d.father, d.mother, d.sex, d.phenotype, dummy=True)
        for d in dummies
    ]  # fmt: skip
    drawing = pedigree_svg(family_id, people, id_prefix="pedigree-")
    if drawing is None or not drawing.width or not drawing.height:
        return None
    conf = CONFIG.get("pedigree_drawing", {})
    scale = float(conf.get("mm_per_unit", 15))
    width = min(
        drawing.width * scale,
        float(conf.get("max_width_mm", 160)),
        float(conf.get("max_height_mm", 100)) * drawing.width / drawing.height,
    )
    key = conf.get("key", {})
    parts = [key.get("shapes", "")]
    if drawing.has_unsampled:
        parts.append(key.get("unsampled", ""))
    if drawing.has_notes:
        parts.append(key.get("notes", ""))
    return Plot(
        caption="",
        svg=drawing.svg,
        note=" ".join(p for p in parts if p),
        width=f"{width:.0f}mm",
    )


def _pedigree(
    members: List[_Member],
    qc: Optional[qc_utils.QcData],
    dummies: Sequence[_Member] = (),
    family_id: str = "",
) -> Section:
    """The family drawing and table: the sequenced members, then the dummies, muted.

    A dummy has no status and no data: its status and sex chromosomes are
    blank, never "Unknown", which would read as an untested person.
    """
    karyotype = {r.get("sample"): r for r in (qc.sample_rows() if qc else [])}
    plot = _pedigree_plot(
        family_id,
        members,
        dummies,
        {iid: str(r.get("karyotype") or "") for iid, r in karyotype.items()},
    )
    rows = []
    for m in members:
        k = karyotype.get(m.iid) or {}
        rows.append(
            {
                "iid": m.iid,
                **_parent_cells(m),
                "sex": _SEX_TEXT[m.sex],
                "phenotype": _PHENO_TEXT[m.phenotype],
                "_phenotype_color": m.color,
                "karyotype": k.get("karyotype") or "—",
            }
        )
    for d in dummies:
        rows.append(
            {
                "iid": d.iid,
                "_iid_note": DUMMY_REPORT_NOTE,
                **_parent_cells(d),
                "sex": _SEX_TEXT[d.sex],
                "phenotype": "—",
                "karyotype": "—",
                "_muted": True,
                "_dummy": True,
            }
        )
    return Section(
        key="pedigree",
        title="Family",
        columns=[
            ("iid", "Individual"),
            ("father", "Father"),
            ("mother", "Mother"),
            ("sex", "Sex (declared)"),
            ("phenotype", "Status"),
            ("karyotype", "Sex chromosomes (observed)"),
        ],
        rows=rows,
        plots=[plot] if plot else [],
        footnotes=[DUMMY_REPORT_FOOTNOTE] if dummies else [],
    )


def _people(members: List[_Member], family_id: str) -> List[Dict[str, Any]]:
    return [person(family_id, m.iid, m.sex, m.phenotype) for m in members]


def _ancestry(
    files: Optional[AncestryFiles], members: List[_Member], family_id: str
) -> Section:
    title = "Genetic ancestry"
    if files is None or files.pcs_path is None:
        return Section.missing(
            "ancestry", title, "No ancestry results for this family."
        )
    try:
        df = ancestry_export(files, _people(members, family_id))
    except Exception:
        logger.warning("Failed to read the ancestry of %s", family_id, exc_info=True)
        return Section.missing(
            "ancestry", title, "The ancestry results could not be read."
        )
    admix_min = float(CONFIG.get("admixture_min", 0.05))
    admix_cols = [c for c in df.columns if c.startswith("admix_")]
    rows = []
    for r in df.to_dicts():
        parts = sorted(
            ((c[len("admix_") :], _float(r.get(c))) for c in admix_cols),
            key=lambda p: -(p[1] or 0),
        )
        admixture = " · ".join(
            f"{name} {v * 100:.0f}%"
            for name, v in parts
            if v is not None and v >= admix_min
        )
        rows.append(
            {
                "iid": r["IID"],
                "region": r.get("region") or "—",
                "_region_color": get_region_color(r.get("region")),
                "population": r.get("population") or "—",
                "confidence": _fmt(r.get("region_confidence"), 2),
                "admixture": admixture or "—",
                "outlier": "Yes" if _truthy(r.get("is_outlier")) else "",
            }
        )
    section = Section(
        key="ancestry",
        title=title,
        columns=[
            ("iid", "Individual"),
            ("region", "Region"),
            ("population", "Closest population"),
            ("confidence", "Confidence"),
            ("admixture", "Admixture"),
            ("outlier", "Outlier"),
        ],
        rows=rows,
        note=f"Reference bundle {files.label}.",
        glance=_by_value(rows, "region"),
    )
    outliers = [r["iid"] for r in rows if r["outlier"]]
    if outliers:
        section.footnotes.append(
            f"{', '.join(outliers)}: far from every reference genome; the region is"
            " the nearest one, not a close match."
        )
    section.plots = _pca_plots(df, files, rows)
    return section


def _pca_plots(df: pl.DataFrame, files: AncestryFiles, rows: List[Dict]) -> List[Plot]:
    if not {"PC1", "PC2"} <= set(df.columns):
        return []
    points = df.select(["IID", "PC1", "PC2"]).to_dicts()
    colors = {r["iid"]: r["_region_color"] for r in rows}
    markers = [
        (p["IID"], x, y, colors.get(p["IID"], "#111827"))
        for p in points
        if (x := _float(p["PC1"])) is not None and (y := _float(p["PC2"])) is not None
    ]
    if not markers:
        return []
    reference = load_reference_pcs(files.bundle_version)
    ref_points = None
    regions = sorted({r["region"] for r in rows if r["region"] != "—"})
    window = None
    note = ""
    if reference is not None:
        ref_points = [
            (x, y, str(region))
            for x, y, region in zip(
                reference["PC1"].to_list(),
                reference["PC2"].to_list(),
                reference["region"].to_list(),
            )
            if x is not None and y is not None
        ]
        window = zoom_window(points, reference, regions, "PC1", "PC2")
    else:
        note = "Reference panel unavailable: the family is drawn alone."
    plots = []
    if ref_points:
        plots.append(Plot("Whole reference panel", pca_svg(markers, ref_points, None)))
    plots.append(
        Plot(
            "Zoomed on the family's region" if ref_points else "Family",
            pca_svg(markers, ref_points, window),
            note,
        )
    )
    return plots


def _sample_qc(
    data_dir: Path,
    family_id: str,
    family_qc: Optional[qc_utils.QcData],
    cohort: Any,
) -> Section:
    title = "Sample quality control"
    if family_qc is None:
        return Section.missing(
            "sample_qc", title, "No sample QC results for this family."
        )
    cohort_qc = None
    if cohort is not None:
        try:
            cohort_qc = qc_utils.load_cohort_qc(cohort)
        except Exception:
            logger.warning(
                "Failed to read the cohort QC of %s", cohort.name, exc_info=True
            )
    flags = qc_utils.family_flags_with_cohort(
        family_qc, cohort_qc, family_id
    ) + genome_qc.family_flags(cohort, family_id)
    acks = load_acks(data_dir)
    active, acked = split_acknowledged(flags, acks)
    rows = []
    for f in active:
        sev = qc_utils.severity_info(f.severity)
        rows.append(
            {
                "severity": sev["label"],
                "_severity_color": sev["color"],
                "samples": " – ".join(f.samples),
                "issue": qc_utils.flag_title(f, True),
                "_issue_note": f.info.explain,
                "detail": f.evidence,
                "review": "Not reviewed",
            }
        )
    for f in acked:
        rows.append(
            {
                "severity": "Reviewed",
                "_severity_color": "#9e9e9e",
                "samples": " – ".join(f.samples),
                "issue": qc_utils.flag_title(f, True),
                "detail": f.evidence,
                "review": ack_summary(f, acks[f], True),
                "_muted": True,
            }
        )
    counts = qc_utils.count_by_severity(active)
    summary = qc_utils.severity_summary(counts)
    if not rows:
        note = CONFIG["none"]["sample_qc"]
    elif summary:
        note = f"Open issues: {summary}."
    else:
        note = "Every issue raised has been reviewed by a curator."
    if acked:
        note += f" {len(acked)} reviewed and explained or confirmed."
    if cohort is None:
        note += " Relatedness with other families was not checked (no cohort)."
    section = Section(
        key="sample_qc",
        title=title,
        note=note,
        columns=[
            ("severity", "Severity"),
            ("samples", "Individual(s)"),
            ("issue", "Issue"),
            ("detail", "Evidence"),
            ("review", "Curator review"),
        ],
        rows=rows,
        attention=bool(counts.get("high")),
    )
    metrics = []
    for r in family_qc.sample_rows():
        metrics.append(
            {
                "iid": r.get("sample"),
                "depth": _fmt(r.get("depth_mean"), 1),
                "contamination": _fmt(r.get("contamination_charr"), 3),
                "mendelian": _fmt(r.get("trio_mendelian_error_rate"), 4),
            }
        )
    if metrics:
        section.footnotes.append(
            "Per individual — mean depth (somalier sites) / contamination (CHARR) /"
            " trio Mendelian error rate: "
            + "; ".join(
                f"{m['iid']}: {m['depth']}× / {m['contamination']} / {m['mendelian']}"
                for m in metrics
            )
            + "."
        )
    return section


def _roh(
    data_dir: Path, members: List[_Member], family_id: str
) -> Tuple[Section, Optional[pl.DataFrame]]:
    title = "Runs of homozygosity"
    files = roh_utils.find_roh_files(data_dir, family_id)
    froh = None
    if files is not None:
        try:
            froh = roh_utils.read_roh_table(files.path("froh"))
        except Exception:
            logger.warning("Failed to read the ROH of %s", family_id, exc_info=True)
    if froh is None or len(froh) == 0:
        return Section.missing("roh", title, "No ROH results for this family."), None
    people = {p["IID"]: p for p in _people(members, family_id)}
    paired = [(r, people[r["IID"]]) for r in froh.to_dicts() if r.get("IID") in people]
    # A UPD a curator validated is worded as such; one validated absent no
    # longer flags the person.
    upd_validations = upd_utils.standing_validations(
        upd_utils.read_upd_validations(data_dir, family_id)
    )
    export_rows, _ = roh_utils.froh_export(
        paired, show_relationship=True, upd_validations=upd_validations
    )
    rows = []
    for r in export_rows:
        grade = roh_utils.grade_for(r.get("froh_category"))
        pct = _float(r.get("pct_froh_1.5mb_vs_ref_group"))
        rows.append(
            {
                "iid": r["IID"],
                "froh": _fmt(r.get("froh_1.5mb"), 3),
                "pct": (
                    f"{roh_utils.ordinal(pct)} (vs {r.get('ref_group') or '?'},"
                    f" n={r.get('ref_n') or '?'})"
                    if pct is not None
                    else "—"
                ),
                "pattern": r.get("pattern") or "—",
                "grade": grade.grade,
                "_grade_color": grade.color,
                "_grade_note": (
                    grade.relationship
                    if r.get("froh_category") not in (None, "none")
                    else ""
                ),
                "kinship": (
                    f"{_fmt(r.get('parents_kinship'), 3)} (expected F"
                    f" {_fmt(r.get('expected_f'), 3)})"
                    if _float(r.get("parents_kinship")) is not None
                    else "—"
                ),
                "flags": r.get("flags") or "",
            }
        )
    flagged = [
        r
        for r in paired
        if roh_utils.is_flagged(
            r[0],
            upd_validations.get(
                (
                    r[0].get("IID") or "",
                    upd_utils.normalise_chrom(r[0].get("upd_candidate_chrom")),
                )
            ),
        )
    ]
    note = (
        f"Unusual homozygosity in {len(flagged)} of {len(rows)} individual(s)."
        if flagged
        else "Homozygosity within the range of the reference population for everyone."
    )
    return (
        Section(
            key="roh",
            title=title,
            note=note,
            columns=[
                ("iid", "Individual"),
                ("froh", "F_ROH"),
                ("pct", "Percentile"),
                ("pattern", "Pattern"),
                ("grade", "Grade"),
                ("kinship", "Parents' kinship"),
                ("flags", "Flags"),
            ],
            rows=rows,
            footnotes=[roh_utils.GRADE_HELP] if roh_utils.GRADE_HELP else [],
        ),
        froh,
    )


def _pgs(
    files: Optional[AncestryFiles], members: List[_Member], family_id: str
) -> Section:
    title = "Polygenic scores"
    traits = CONFIG.get("pgs_traits") or []
    if files is None or files.pgs_zscore_path is None:
        return Section.missing("pgs", title, "No polygenic scores for this family.")
    try:
        df = pgs_export(files, _people(members, family_id))
    except Exception:
        logger.warning("Failed to read the PGS of %s", family_id, exc_info=True)
        return Section.missing("pgs", title, "The polygenic scores could not be read.")
    by_iid = {r["IID"]: r for r in df.to_dicts()}
    colors = {m.iid: m.color for m in members}
    rows = [{"iid": m.iid} for m in members if m.iid in by_iid]
    columns = [("iid", "Individual")]
    plots = []
    missing = []
    extremes: List[str] = []
    for t in traits:
        tid, label = t["id"], t.get("label", t["id"])
        if tid not in df.columns:
            missing.append(label)
            continue
        columns.append((tid, label))
        markers = []
        for row in rows:
            z = _float(by_iid[row["iid"]].get(tid))
            if z is None:
                row[tid] = "—"
                continue
            row[tid] = f"z {z:+.2f} · {ordinal(percentile(z))}"
            if abs(z) >= 2:
                extremes.append(f"{row['iid']} {label} {ordinal(percentile(z))}")
            markers.append(
                Marker(f"{row['iid']} {ordinal(percentile(z))}", z, colors[row["iid"]])
            )
        plots.append(Plot(label, pgs_distribution_svg(markers), t.get("source", "")))
    if len(columns) == 1:
        return Section.missing(
            "pgs", title, "None of the selected scores is in this family's results."
        )
    footnotes = [CONFIG.get("pgs_note", "")]
    if missing:
        footnotes.append(f"Not computed for this family: {', '.join(missing)}.")
    return Section(
        key="pgs",
        title=title,
        note="Markers: red affected, green unaffected, grey unknown.",
        glance="; ".join(extremes)
        or "No score beyond two standard deviations of the reference.",
        columns=columns,
        rows=rows,
        plots=plots,
        footnotes=[f for f in footnotes if f],
    )


def _validation_text(c: "aneuploidy_utils.AneuploidyCandidate") -> str:
    """``+21: present (47,XY,+21, mosaic)``; ``XXY: not reviewed``."""
    validation = c.validation or {}
    details = [
        p
        for p in (
            validation.get("Karyotype") or "",
            "mosaic" if validation.get("Mosaic") == "yes" else "",
            validation.get("Inheritance")
            if validation.get("Inheritance") not in ("", "unknown", None)
            else "",
        )
        if p
    ]
    status = c.status or "not reviewed"
    return f"{c.label}: {status}" + (f" ({', '.join(details)})" if details else "")


def _aneuploidy(
    data_dir: Path,
    members: List[_Member],
    family_id: str,
    family_qc: Optional[qc_utils.QcData],
) -> Section:
    title = "Aneuploidy"
    has_wcx = aneuploidy_utils.wcx_file(data_dir, family_id).exists()
    if family_qc is None and not has_wcx:
        return Section.missing(
            "aneuploidy", title, "No copy-number or sample QC results for this family."
        )
    # The calls the SVs tabs show: a segment below threshold can span a
    # chromosome with no copy-number change (log2 ratio 0.005).
    calls = aneuploidy_utils.family_calls(data_dir, family_id)
    min_fraction = float(CONFIG.get("aneuploidy_min_fraction", 0.75))
    chrom_events = aneuploidy_utils.chromosome_events(calls, min_fraction)
    qc_rows = family_qc.sample_rows() if family_qc else []
    by_sample = {r.get("sample"): r for r in qc_rows}
    candidates = aneuploidy_utils.family_candidates(
        data_dir,
        family_id,
        [(m.iid, m.sex) for m in members],
        qc_rows,
        family_qc.flags if family_qc else [],
        calls,
        min_fraction,
    )
    per_member: Dict[str, List[aneuploidy_utils.AneuploidyCandidate]] = {}
    for c in candidates:
        per_member.setdefault(c.sample, []).append(c)
    rows = []
    #: One "S5: XXY, +21" per individual with something to report.
    glance = []
    for m in members:
        q = by_sample.get(m.iid)
        mine = per_member.get(m.iid, [])
        # A chromosome a curator validated absent is not reported as found.
        absent = {c.chrom for c in mine if c.status == "absent"}
        found_here = []
        if q is None:
            sex_chroms = "not assessed"
        else:
            karyotype = q.get("karyotype") or "unknown"
            expected = {"1": "XY", "2": "XX"}.get(m.sex)
            sex_chroms = (
                f"{karyotype} (X {_fmt(q.get('x_copies'), 2)},"
                f" Y {_fmt(q.get('y_copies'), 2)})"
            )
            found = ""
            if not qc_utils.is_typical_karyotype(karyotype):
                found = karyotype
            elif expected and karyotype != expected:
                sex_chroms += f" — declared {_SEX_TEXT[m.sex].lower()}"
                found = f"{karyotype}, declared {_SEX_TEXT[m.sex].lower()}"
            if found and aneuploidy_utils.SEX_CHROMS not in absent:
                found_here.append(found)
        if not has_wcx:
            autosomes = "not assessed"
        else:
            autosomes = (
                ", ".join(e.text for e in chrom_events.get(m.iid, []))
                or "none detected"
            )
            found_here += [
                e.text
                for e in chrom_events.get(m.iid, [])
                if aneuploidy_utils.record_chrom(e.chrom) not in absent
            ]
        if found_here:
            glance.append(f"{m.iid}: {', '.join(found_here)}")
        rows.append(
            {
                "iid": m.iid,
                "sex_chroms": sex_chroms,
                "autosomes": autosomes,
                "validation": "; ".join(_validation_text(c) for c in mine) or "—",
                "_attention": bool(found_here),
            }
        )
    found = bool(glance)
    return Section(
        key="aneuploidy",
        title=title,
        note="" if found else CONFIG["none"]["aneuploidy"],
        columns=[
            ("iid", "Individual"),
            ("sex_chroms", "Sex chromosomes (copies)"),
            ("autosomes", "Whole-chromosome gains / losses"),
            ("validation", "Curator validation"),
        ],
        rows=rows,
        footnotes=[CONFIG.get("aneuploidy_note", "")],
        attention=found,
        glance="; ".join(glance),
    )


def _upd(
    data_dir: Path,
    family_id: str,
    members: List[_Member],
    froh: Optional[pl.DataFrame],
    family_qc: Optional[qc_utils.QcData],
    diagnostics: List[Dict[str, Any]],
) -> Section:
    """One row per member and chromosome a UPD step points at or a curator validated.

    The upd step's events count at its default confidences (high, medium) of
    its newest label; a validation's recorded span and type win over the
    event's, so the report says what was validated.
    """
    title = "Uniparental disomy"
    try:
        calls = upd_calls.load_family_upd(data_dir, family_id)
    except Exception:
        logger.warning("Failed to read the UPD calls of %s", family_id, exc_info=True)
        calls = None
    if froh is None and family_qc is None and calls is None:
        return Section.missing(
            "upd", title, "No UPD, ROH or sample QC results for this family."
        )
    member_ids = [m.iid for m in members]
    froh_rows = [
        r
        for r in (froh.to_dicts() if froh is not None else [])
        if r.get("upd_candidate_chrom")
    ]
    candidates = upd_utils.upd_candidates(
        calls.events if calls is not None else [],
        froh_rows,
        family_qc.flags if family_qc is not None else [],
        upd_utils.read_upd_validations(data_dir, family_id),
        upd_calls.DEFAULT_CONFIDENCES,
        member_ids,
    )
    upd_diag = {
        (s.strip(), e.get("Variant")): e.get("Diagnostic", "")
        for e in diagnostics
        if e.get("_source") == "upd"
        for s in (e.get("Sample") or "").split(",")
    }
    rows = []
    for c in candidates:
        event = c.event or {}
        validation = c.validation or {}
        evidence = []
        if event:
            info = upd_calls.confidence_info(event.get("confidence"))
            evidence.append(
                f"UPD step ({calls.label if calls else ''}, {info['label'].lower()})"
            )
        if c.roh:
            evidence.append("ROH")
        if c.flags:
            evidence.append("Sample QC")
        kind = " · ".join(
            p
            for p in (
                upd_calls.composition_label(validation.get("Composition")),
                upd_calls.extent_label(validation.get("Extent")),
            )
            if p
        ) or (upd_calls.event_type(event) if event else "")
        span = c.span
        status = c.status or "not reviewed"
        origin = upd_utils.origin_label(validation.get("Inheritance") or "") or (
            upd_utils.origin_label(event.get("origin") or "") if event else ""
        )
        rows.append(
            {
                "iid": c.sample,
                "chrom": f"chr{c.chrom}",
                "evidence": " + ".join(evidence) or "Curator",
                "type": kind or "—",
                "span": upd_calls.span_text(*span) if span else "—",
                "imprinting": event.get("imprinting") or "—",
                "validation": status,
                "origin": origin or "—",
                "diagnostic": upd_diag.get((c.sample, c.key)) or "—",
                "_muted": status == "absent",
            }
        )
    return Section(
        key="upd",
        title=title,
        note="" if rows else CONFIG["none"]["upd"],
        columns=[
            ("iid", "Individual"),
            ("chrom", "Chromosome"),
            ("evidence", "Evidence"),
            ("type", "Type"),
            ("span", "Span"),
            ("imprinting", "Imprinting"),
            ("validation", "Curator validation"),
            ("origin", "Parental origin"),
            ("diagnostic", "Diagnostic"),
        ],
        rows=rows,
        attention=any(r["validation"] in ("present", "not reviewed") for r in rows),
        glance="; ".join(f"{r['iid']} {r['chrom']} ({r['validation']})" for r in rows),
    )


def consequence_text(impact: str) -> str:
    """VEP's ``a,b&c`` consequence list as words, most severe first.

    A diagnostic stores every consequence across transcripts, without spaces
    (``downstream_gene_variant,missense_variant,…``): one unbreakable word that
    pushed the table off the page. Modifier terms (up/downstream, intronic…)
    are dropped when a coding or splice term is there.
    """
    terms = {
        t.strip()
        for part in (impact or "").split(",")
        for t in part.split("&")
        if t.strip()
    }
    if not terms:
        return ""
    meaningful = {t for t in terms if get_consequence_impact(t) != "MODIFIER"}
    shown = sorted(meaningful or terms, key=get_consequence_priority)
    return ", ".join(t.replace("_", " ") for t in shown)


def _genes(gene_str: str, limit: int = 8) -> str:
    symbols = [
        g.split(":")[0].strip()
        for g in (gene_str or "").replace(";", ",").split(",")
        if g.split(":")[0].strip() not in ("", "-", ".")
    ]
    symbols = list(dict.fromkeys(symbols))
    if len(symbols) > limit:
        return ", ".join(symbols[:limit]) + f" (+{len(symbols) - limit})"
    return ", ".join(symbols)


def _sv_text(variant: str) -> str:
    parts = variant.split(":")
    try:
        chrom, span = parts[0], parts[1]
        start, end = (int(x) for x in span.split("-", 1))
    except (IndexError, ValueError):
        return variant
    kind = parts[2].upper() if len(parts) > 2 else "SV"
    kb = (end - start) / 1000
    size = f"{kb / 1000:.2f} Mb" if kb >= 1000 else f"{kb:.0f} kb"
    band = get_cytoband_range(chrom, start, end)
    return f"{kind} {chrom}:{start}-{end} ({', '.join(p for p in (band, size) if p)})"


def _snapshots(entry: Dict[str, Any]) -> List[Dict[str, Any]]:
    """The merged row's records that carry a snapshot, newest first."""
    return [r for r in entry.get("_entries", []) if has_snapshot(r)]


def hgvs_text(record: Dict[str, Any], gene: str = "") -> str:
    """``NM_030817.3(APOLD1):c.655C>T p.(Gln219Ter)``, from a snapshot record.

    The MANE Select RefSeq ID is shown when there is one (its c. is the
    Ensembl transcript's, by definition of MANE), else the Ensembl ID.
    """
    c = (record.get("HGVSc") or "").strip()
    if not c:
        return ""
    transcript = (record.get("MANE") or record.get("Transcript") or "").strip()
    text = (
        f"{transcript}({gene}):{c}"
        if transcript and gene
        else (f"{transcript}:{c}" if transcript else c)
    )
    p = (record.get("HGVSp") or "").strip()
    if p.startswith("p.") and not p.startswith("p.("):
        # A protein change from VEP is predicted, so in parentheses (HGVS).
        p = f"p.({p[2:]})"
    return f"{text} {p}" if p else text


def _af(value: str) -> str:
    number = _float(value)
    if number is None:
        return value
    return "0" if number == 0 else f"{number:.2g}"


def _gene_overlap(text: str, limit: int = 8) -> str:
    """``SCN2A:exonic,SCN3A:intronic`` → ``SCN2A (exonic), SCN3A (intronic)``."""
    parts = []
    for g in (t.strip() for t in text.split(",")):
        symbol, _, where = g.partition(":")
        if symbol and symbol not in ("-", "."):
            parts.append(f"{symbol} ({where})" if where else symbol)
    if len(parts) > limit:
        return ", ".join(parts[:limit]) + f" (+{len(parts) - limit})"
    return ", ".join(parts)


def diagnostic_details(entry: Dict[str, Any], samples: List[str]) -> str:
    """The "Genotype and evidence" cell of one merged diagnostic, one fact a line.

    Per individual (their newest snapshot): zygosity and segregation. Then,
    from the newest snapshot: carriers, ClinVar, gnomAD, mode of inheritance,
    gene overlap and copy number. An entry without any snapshot says so.
    """
    wording = CONFIG.get("diagnostic_details") or {}
    records = _snapshots(entry)
    if not records:
        return str(wording.get("missing", ""))
    zyg_words = wording.get("zygosity") or {}
    seg_words = wording.get("segregation") or {}
    lines = []
    for sample in samples:
        own = next((r for r in records if r.get("Sample") == sample), None)
        if own is None:
            continue
        parts = [
            zyg_words.get(own.get("Zygosity") or "", own.get("Zygosity") or ""),
            seg_words.get(own.get("Segregation") or "", own.get("Segregation") or ""),
        ]
        said = ", ".join(p for p in parts if p)
        if said:
            lines.append(
                f"{sample}: {said}" if len(samples) > 1 else said[:1].upper() + said[1:]
            )
    newest = records[0]
    carriers = "; ".join(
        dict.fromkeys(
            c.strip()
            for r in records
            for c in (r.get("Carriers") or "").split(";")
            if c.strip() and c.split("(")[0].strip() not in samples
        )
    )
    if carriers:
        lines.append(f"Also carried by: {carriers}")
    if newest.get("ClinVar"):
        lines.append(f"ClinVar: {newest['ClinVar']}")
    af, faf = newest.get("gnomAD_AF") or "", newest.get("gnomAD_FAF95") or ""
    if af == "absent":
        lines.append("Not in gnomAD")
    elif af or faf:
        lines.append(
            "gnomAD "
            + ", ".join(
                t for t in (af and f"AF {_af(af)}", faf and f"FAF95 {_af(faf)}") if t
            )
        )
    if newest.get("MOI"):
        lines.append(f"Mode of inheritance: {newest['MOI']}")
    if newest.get("CopyNumber"):
        lines.append(f"Copy number {newest['CopyNumber']}")
    if newest.get("GeneOverlap"):
        lines.append(f"Genes: {_gene_overlap(newest['GeneOverlap'])}")
    return "\n".join(lines)


def _diagnostics(
    data_dir: Path, family_id: str, diagnostics: List[Dict[str, Any]]
) -> Section:
    verdicts: Dict[str, Dict[str, str]] = CONFIG.get("diagnostic_verdicts") or {}
    kept = [e for e in diagnostics if e.get("Diagnostic") in verdicts]
    validation_maps: Dict[str, Dict] = {}
    curated_note = str(
        (CONFIG.get("diagnostic_details") or {}).get("curated_breakpoints", "")
    )
    rows = []
    for e in kept:
        source = e.get("_source", "")
        # The type label of the source's validation file (``aneuploidy`` ->
        # ``Aneuploidy``, not ``ANEUPLOIDY``).
        kind = {t.lower(): t for t in VALIDATION_TYPES}.get(source, source.upper())
        variant = e.get("Variant", "")
        if source == "str":
            text, _ = describe_str(data_dir, family_id, e)
            finding = f"{_genes(e.get('Gene', '')) or variant} repeat" + (
                f", {text}" if text else ""
            )
        elif source == "upd":
            finding = f"UPD {describe_upd(data_dir, family_id, e)[0]}"
        elif source == "mt":
            finding = f"mtDNA {describe_mt(e)}"
        elif source == "mei":
            finding = describe_mei(e)
        elif source == "aneuploidy":
            finding = f"Aneuploidy {describe_aneuploidy(data_dir, family_id, e)[0]}"
        elif source == "sv":
            finding = _sv_text(e.get("_shown_variant") or variant)
        else:
            finding = variant
        if kind not in validation_maps:
            try:
                validation_maps[kind] = load_validation_map(
                    validation_path(data_dir, kind), family_id
                )
                if kind == "SV":
                    # Vedette calls are keyed as SVs, in a file of their own.
                    validation_maps[kind] = merge_validation_maps(
                        validation_maps[kind],
                        load_validation_map(
                            validation_path(data_dir, "Vedette"), family_id
                        ),
                    )
            except (KeyError, OSError):
                validation_maps[kind] = {}
        validations = []
        # Each sample's validations are filed under its own call's key: the
        # calls of a curated SV differ from one carrier to the next.
        own_keys = dict(e.get("_sample_variants") or [])
        for sample in (s.strip() for s in (e.get("Sample") or "").split(",")):
            if not sample:
                continue
            row: Dict[str, Any] = {}
            add_validation_status_to_row(
                row, validation_maps[kind], own_keys.get(sample, variant), sample
            )
            status = row.get("Validation") or ""
            if status:
                inheritance = row.get("ValidationInheritance") or ""
                validations.append(
                    f"{sample}: {status}" + (f" ({inheritance})" if inheritance else "")
                )
        verdict = e.get("Diagnostic", "")
        # SNV: VEP's consequences; SV: GAIN/LOSS; MEI: the consequence; STR
        # and UPD: an evidence source.
        impact = e.get("Impact", "")
        if source == "snv":
            impact = consequence_text(impact)
        elif source not in ("sv", "mei"):
            impact = ""
        samples = [s.strip() for s in (e.get("Sample") or "").split(",") if s.strip()]
        details, hgvs = "", ""
        if source in ("snv", "sv"):
            details = diagnostic_details(e, samples)
            hgvs = next(
                (
                    t
                    for r in _snapshots(e)
                    if (t := hgvs_text(r, _genes(e.get("Gene", "")).split(", ")[0]))
                ),
                "",
            )
        rows.append(
            {
                "verdict": verdicts[verdict].get("label", verdict),
                "_verdict_color": verdicts[verdict].get("color", "#757575"),
                # The ACMG criteria of the newest record, and an override.
                "_verdict_note": acmg.summary(e, verdict_label)
                if verdict != CONFLICTING
                else "",
                "_rank": list(verdicts).index(verdict),
                "_verdict": verdict,
                "kind": kind,
                "finding": finding,
                # Under the finding: HGVS, then the consequences. An SV's
                # GAIN/LOSS is already its DEL/DUP.
                "_finding_note": "\n".join(
                    t
                    for t in (
                        hgvs,
                        impact if source == "snv" else "",
                        curated_note if e.get("_curated") else "",
                    )
                    if t
                ),
                "details": details,
                "genes": _genes(e.get("Gene", "")) if source != "str" else "",
                "impact": impact,
                "samples": e.get("Sample", ""),
                "validation": "; ".join(validations) or "not validated",
                "curators": e.get("User", ""),
                "comment": e.get("Comment", ""),
            }
        )
    rows.sort(key=lambda r: r["_rank"])
    return Section(
        key="diagnostics",
        title="Findings recorded by the curators",
        note="" if rows else CONFIG["none"]["diagnostics"],
        columns=[
            ("verdict", "Classification"),
            ("kind", "Type"),
            ("finding", "Finding"),
            ("genes", "Gene(s)"),
            ("samples", "Individual(s)"),
            ("details", "Genotype and evidence"),
            ("validation", "Validation (inheritance)"),
            ("comment", "Curator comment"),
        ],
        rows=rows,
        footnotes=[
            str((CONFIG.get("diagnostic_details") or {}).get(key, ""))
            for key, shown in (
                ("note", any(r["details"] for r in rows)),
                ("criteria_note", any(r["_verdict_note"] for r in rows)),
            )
            if shown
        ],
        attention=any(r["_verdict"] in SOLVING_VERDICTS for r in rows),
        glance=" · ".join(
            f"{n} {label.lower()}"
            for label in dict.fromkeys(r["verdict"] for r in rows)
            if (n := sum(r["verdict"] == label for r in rows))
        ),
    )


def _methods(
    sections: Sequence[Section],
    files: Optional[AncestryFiles],
    family_qc: Optional[qc_utils.QcData],
    data_dir: Path,
    family_id: str,
    cohort: Any,
) -> List[Tuple[str, str]]:
    available = {s.key for s in sections if s.available}
    gqc_labels: List[str] = []
    if cohort is not None:
        try:
            gqc_labels = genome_qc.find_cohort_gqc_labels(
                genome_qc.get_cohort_gqc_dir(cohort), cohort.name
            )
        except OSError:
            gqc_labels = []
    diagnostics = next((s for s in sections if s.key == "diagnostics"), None)
    kinds = {r["kind"] for r in diagnostics.rows} if diagnostics else set()
    params: Dict[str, Any] = {}
    if cohort is not None and getattr(cohort, "params_file", None):
        params = load_params(cohort.params_file)
    try:
        catalogs = find_eh_labels(get_family_eh_dir(data_dir, family_id), family_id)
    except OSError:
        catalogs = []
    values = _Defaults(
        bundle=files.bundle_version if files else "n/a",
        tag=files.filter_tag if files else "n/a",
        qc_label=family_qc.label if family_qc else "n/a",
        catalog=catalogs[0] if catalogs else "n/a",
        wcx_bins=(
            f"{params['wisecondorx_binsize']} bp bins"
            if params.get("wisecondorx_binsize")
            else "fixed-size bins"
        ),
        wcx_args=params.get("wisecondorx_predict_args", "default settings"),
        aneuploidy_pct=f"{float(CONFIG.get('aneuploidy_min_fraction', 0.75)) * 100:.0f}",
        upd_label=_upd_label(data_dir, family_id),
        gqc_label=gqc_labels[0] if gqc_labels else "n/a",
    )
    wanted = ["sequencing"]
    if "aneuploidy" in available:
        wanted.append("cnv")
    for key in ("sample_qc", "ancestry", "roh"):
        if key in available:
            wanted.append(key)
        if key == "sample_qc" and gqc_labels:
            wanted.append("genome_qc")
    if "upd" in available:
        wanted.append("upd")
    if "pgs" in available:
        wanted.append("pgs")
    if "STR" in kinds:
        wanted.append("str")
    methods = CONFIG.get("methods") or {}
    out = []
    for key in wanted:
        m = methods.get(key)
        if m:
            out.append((m.get("title", key), str(m.get("text", "")).format_map(values)))
    return out


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


#: Section key -> the cell-line caveat it carries (``caveats`` in genome_qc.yaml).
CELL_LINE_CAVEATS = {"aneuploidy": "cnv", "upd": "upd", "diagnostics": "diagnostic"}


def _cell_line_caveats(
    sections: Sequence[Section], cohort: Any, family_id: str, members: List[str]
) -> None:
    """A footnote on the sections whose results a cell line can make up.

    A member whose DNA comes from a cell line (genome QC ``CELL_LINE``,
    acknowledged or not): its CNVs, isodisomies and de novo variants may come
    from the culture. The Sample QC section already lists the flag.
    """
    if cohort is None:
        return
    try:
        flagged = genome_qc.cell_lines([cohort], family_id)
    except Exception:
        logger.warning("Failed to read the genome QC of %s", family_id, exc_info=True)
        return
    samples = [m for m in members if m in flagged]
    if not samples:
        return
    for section in sections:
        context = CELL_LINE_CAVEATS.get(section.key)
        if context and section.available:
            section.footnotes.insert(0, genome_qc.caveat_text(context, samples))


def build_family_report(
    data_dir: Path,
    family_id: str,
    family: Any,
    cohort: Any = None,
    user: str = "",
) -> FamilyReport:
    """Every section of the family report. Blocking I/O; never raises on data.

    ``family`` is the :class:`models.Family` (its samples give the members,
    in pedigree order). ``cohort`` is ``None`` on the standalone family page:
    no cross-family QC flags, no run record, no workflow parameters then.
    """

    def member(s: Any) -> _Member:
        return _Member(
            iid=s.sample_id,
            father=s.father_id or "",
            mother=s.mother_id or "",
            sex=normalize_sex(s.sex),
            phenotype=normalize_pheno(s.phenotype),
        )

    # Every section reads the sequenced members; only the family table lists
    # the dummies too.
    members = [member(s) for s in (family.samples if family is not None else [])]
    dummies = [member(s) for s in (getattr(family, "dummies", None) or [])]
    member_ids = [m.iid for m in members]
    try:
        family_qc = qc_utils.load_family_qc(data_dir, family_id)
    except Exception:
        logger.warning("Failed to read the sample QC of %s", family_id, exc_info=True)
        family_qc = None
    try:
        files = find_ancestry_files(data_dir, family_id)
    except OSError:
        files = None
    try:
        diagnostics = load_family_diagnostics(data_dir, family_id, member_ids)
    except Exception:
        logger.warning("Failed to read the diagnostics of %s", family_id, exc_info=True)
        diagnostics = []

    roh_section, froh = _roh(data_dir, members, family_id)
    sections = [
        _pedigree(members, family_qc, dummies, family_id),
        _ancestry(files, members, family_id),
        _sample_qc(data_dir, family_id, family_qc, cohort),
        roh_section,
        _pgs(files, members, family_id),
        _aneuploidy(data_dir, members, family_id, family_qc),
        _upd(data_dir, family_id, members, froh, family_qc, diagnostics),
        _diagnostics(data_dir, family_id, diagnostics),
    ]
    _cell_line_caveats(sections, cohort, family_id, member_ids)
    return FamilyReport(
        family_id=family_id,
        cohort_name=cohort.name if cohort is not None else "",
        generated_at=datetime.now().isoformat(sep=" ", timespec="minutes"),
        generated_by=user,
        app_version=_app_version(),
        pipeline=_pipeline_text(cohort),
        summary=latest_family_summary(data_dir, family_id),
        status=family_statuses(data_dir).get(family_id),
        sections=sections,
        methods=_methods(sections, files, family_qc, data_dir, family_id, cohort),
    )
