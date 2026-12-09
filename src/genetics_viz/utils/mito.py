"""mtDNA from the ghfc-ngs ``mito`` step: discovery, reading, display rules.

The step calls chrM with gnomAD's recipe (Mutect2 in mitochondria mode on chrM
and on chrM shifted 8 kb), puts a NUMT floor of ``max(0.01, 3/(1+mtCN))`` under
each sample's heteroplasmies, and writes, under ``mito/`` of each level, files
named by its label (``mito_label``, ``mt_v1``):

- sample: ``<bc>.<label>.tsv`` (one row: depth, mtCN, haplogroup, contamination,
  counts by tier, ``status``) and ``<bc>.<label>.calls.tsv`` (one row per
  allele at 1% or more); also ``counts.tsv.gz`` and ``vcf.gz``, not read here;
- family: ``<FID>.<label>.{lineage,transmission,inputs}.tsv``;
- cohort: ``<NAME>.<label>.{samples,sites,artefacts}.tsv``.

Every table writes ``.`` for a missing value; levels are allele fractions from
0 to 1; positions are rCRS (16,569 bp). The pipeline classifies everything
(tiers, statuses, the maternal check, transmission classes, flags); the app only
words and draws it (``config/mito.yaml``).

Display rules (approved 2026-12-08):

- the ``LOW`` tier (1-5%) is uncalibrated: hidden unless a toggle is on;
- calls that are not PASS, and rows flagged ``artefact_site`` or ``numt_like``,
  are greyed (``muted``);
- every heteroplasmy of a ``CELL_LINE``, ``CONTAMINATED`` or ``HYPERMUTATED``
  sample is greyed, with the status shown;
- an allele listed by MITOMAP (``Cfrm``) or ClinVar (P/LP, 2 stars or more)
  is shown at the ``LOW`` tier too, toggle off: a low level in blood can hide
  a higher one in other tissues (needs the annotation bundle's columns,
  :mod:`genetics_viz.utils.mito_annotation`);
- nothing is worded as pathogenic or reportable: no return-of-findings policy.
"""

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import polars as pl
import yaml

from .ancestry import NULL_VALUES
from .mito_annotation import STRING_COLUMNS as ANNOTATION_STRING_COLUMNS
from .mito_annotation import evidence_fields, is_listed
from .pipeline_params import load_params
from .sharding import get_family_path, get_sample_path
from .tsv import find_labels, read_tsv_or_none

logger = logging.getLogger(__name__)

_CONFIG_PATH = Path(__file__).parent.parent / "config" / "mito.yaml"

MITO_SUBDIR = "mito"
#: rCRS length.
CHRM_LENGTH = 16569

SAMPLE_COLUMNS = [
    "sample", "chrm_mean_depth", "chrm_median_depth", "nuclear_mean_depth",
    "mtcn", "ebv_copies_per_cell", "numt_floor", "haplogroup",
    "haplogroup_quality", "haplocheck_status", "contamination_level", "n_hom",
    "n_het", "n_low", "n_below_floor", "n_gatk_filtered", "status",
    "status_flags",
]  # fmt: skip
CALL_COLUMNS = [
    "pos", "ref", "alt", "variant_type", "region", "gene", "locus_class",
    "level", "alt_reads", "depth", "tier", "gatk_filter", "flags",
]  # fmt: skip
LINEAGE_COLUMNS = [
    "family_id", "sample", "father", "mother", "status", "haplogroup",
    "haplogroup_quality", "mother_haplogroup", "maternal_check",
    "maternal_compared", "maternal_mismatches", "siblings_compared",
    "sibling_mismatch",
]  # fmt: skip
TRANSMISSION_COLUMNS = [
    "family_id", "pos", "ref", "alt", "variant_type", "region", "gene",
    "locus_class", "sample", "father", "mother", "sample_status", "numt_floor",
    "called", "tier", "level", "alt_reads", "depth", "gatk_filter", "flags",
    "mother_level", "mother_alt_reads", "mother_depth", "shift", "transmission",
    "father_level", "transmission_flags",
]  # fmt: skip
COHORT_SAMPLE_COLUMNS = (
    SAMPLE_COLUMNS[:1]
    + ["family_id", "founder"]
    + SAMPLE_COLUMNS[1:]
    + ["maternal_check", "sibling_mismatch"]
)
SITE_COLUMNS = [
    "pos", "ref", "alt", "variant_type", "region", "gene", "locus_class",
    "n_samples", "hom_ac", "hom_an", "het_ac", "low_ac", "het_an",
    "max_het_level", "founders_hom_ac", "founders_hom_an", "founders_het_ac",
    "founders_het_an", "flags",
]  # fmt: skip
ARTEFACT_COLUMNS = [
    "pos", "ref", "alt", "low_carriers", "usable_samples", "share", "numt_rho",
    "reason",
]  # fmt: skip

_COLUMNS = {
    "sample": SAMPLE_COLUMNS,
    "calls": CALL_COLUMNS,
    "lineage": LINEAGE_COLUMNS,
    "transmission": TRANSMISSION_COLUMNS,
    "samples": COHORT_SAMPLE_COLUMNS,
    "sites": SITE_COLUMNS,
    "artefacts": ARTEFACT_COLUMNS,
}

#: Identifiers and codes, read as strings: ``family_id`` and barcodes are
#: numeric-looking, and so is a haplogroup such as ``L3``'s neighbours.
_STRING_COLUMNS = {
    "family_id", "sample", "father", "mother", "status", "status_flags",
    "haplogroup", "mother_haplogroup", "haplocheck_status", "maternal_check",
    "sibling_mismatch", "ref", "alt", "variant_type", "region", "gene",
    "locus_class", "tier", "gatk_filter", "flags", "sample_status", "called",
    "transmission", "transmission_flags", "founder", "reason",
} | ANNOTATION_STRING_COLUMNS  # fmt: skip

_INT_COLUMNS = {
    "pos", "alt_reads", "depth", "n_hom", "n_het", "n_low", "n_below_floor",
    "n_gatk_filtered", "maternal_compared", "maternal_mismatches",
    "siblings_compared", "mother_alt_reads", "mother_depth", "n_samples",
    "hom_ac", "hom_an", "het_ac", "low_ac", "het_an", "founders_hom_ac",
    "founders_hom_an", "founders_het_ac", "founders_het_an", "low_carriers",
    "usable_samples",
}  # fmt: skip


# ---------------------------------------------------------------------------
# Display configuration
# ---------------------------------------------------------------------------


def _load_config() -> Dict[str, Any]:
    with open(_CONFIG_PATH, "r") as f:
        return yaml.safe_load(f) or {}


CONFIG: Dict[str, Any] = _load_config()
STATUSES: Dict[str, Dict[str, Any]] = CONFIG.get("statuses", {})
TIERS: Dict[str, Dict[str, Any]] = CONFIG.get("tiers", {})
TRANSMISSIONS: Dict[str, Dict[str, str]] = CONFIG.get("transmissions", {})
MATERNAL_CHECKS: Dict[str, Dict[str, str]] = CONFIG.get("maternal_checks", {})
FLAGS: Dict[str, Dict[str, Any]] = CONFIG.get("flags", {})
LOCUS_CLASSES: Dict[str, str] = CONFIG.get("locus_classes", {})

#: Statuses whose heteroplasmies are greyed (cell line, contamination...).
GREYED_STATUSES: Set[str] = {k for k, v in STATUSES.items() if v.get("greyed")}
#: Tiers left out unless the toggle is on: ``LOW``, uncalibrated.
HIDDEN_TIERS: Set[str] = {k for k, v in TIERS.items() if v.get("hidden")}
#: Flags that grey a row.
GREYED_FLAGS: Set[str] = {k for k, v in FLAGS.items() if v.get("greyed")}
#: The tiers of a call above the floor.
CALLED_TIERS = ("HOM", "HET", "LOW")


def status_info(status: Optional[str]) -> Dict[str, str]:
    """Label, colour and meaning of a sample status; an unknown one raw, grey."""
    cfg = STATUSES.get(status or "", {})
    return {
        "label": cfg.get("label", status or "—"),
        "color": cfg.get("color", "#9e9e9e"),
        "meaning": cfg.get("meaning", ""),
    }


def tier_info(tier: Optional[str]) -> Dict[str, str]:
    cfg = TIERS.get(tier or "", {})
    info = {
        "label": cfg.get("label", tier or "—"),
        "color": cfg.get("color", "#9e9e9e"),
        "help": cfg.get("help", ""),
    }
    if cfg.get("text_color"):
        info["textColor"] = cfg["text_color"]
    return info


def transmission_info(code: Optional[str]) -> Dict[str, str]:
    cfg = TRANSMISSIONS.get(code or "", {})
    return {
        "label": cfg.get("label", (code or "").replace("_", " ")),
        "color": cfg.get("color", "#9e9e9e"),
        "help": cfg.get("help", ""),
    }


def maternal_check_info(code: Optional[str], curator: bool) -> Dict[str, str]:
    """The maternal check worded for the role: a mismatch reads neutral to readers."""
    cfg = MATERNAL_CHECKS.get(code or "")
    if cfg is None:
        return {"label": code or "—", "color": "#9e9e9e"}
    return {
        "label": cfg["label"] if curator else cfg.get("reader_label", cfg["label"]),
        "color": cfg.get("color", "#9e9e9e"),
    }


def split_flags(value: Optional[str]) -> List[str]:
    """``artefact_site,homopolymer`` (or ``;``-joined) as a list; ``.`` is none."""
    text = (value or "").replace(";", ",")
    return [f.strip() for f in text.split(",") if f.strip() and f.strip() != "."]


def flag_badges(*values: Optional[str]) -> List[Dict[str, str]]:
    """Badges of the flags of one or more columns; an unknown flag raw, grey."""
    badges = []
    for value in values:
        for code in split_flags(value):
            cfg = FLAGS.get(code, {})
            badges.append(
                {
                    "label": cfg.get("label", code),
                    "color": "#9e9e9e" if cfg.get("greyed") else "#607d8b",
                    "tooltip": cfg.get("help", ""),
                }
            )
    return badges


def variant_name(row: Dict[str, Any]) -> str:
    """``m.3243A>G``; indels as their VCF alleles (``m.302A>AC``)."""
    return f"m.{row.get('pos')}{row.get('ref') or ''}>{row.get('alt') or ''}"


def percent(level: Any) -> str:
    """``45.0%``, ``0.40%`` under 1%; ``""`` when missing."""
    value = _float(level)
    if value is None:
        return ""
    pct = value * 100
    return f"{pct:.2f}%" if pct < 1 else f"{pct:.1f}%"


def _float(value: Any) -> Optional[float]:
    try:
        if value is None or value == "":
            return None
        out = float(value)
        return None if out != out else out
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------------------
# Display rules
# ---------------------------------------------------------------------------


def is_hidden_tier(tier: Optional[str], show_low: bool) -> bool:
    """Whether a row of this tier is left out (``LOW`` while the toggle is off)."""
    return not show_low and (tier or "") in HIDDEN_TIERS


#: The tier tooltip of a ``LOW`` row shown with the toggle off.
LISTED_LOW_HELP = (
    "Shown though LOW: listed by MITOMAP (Cfrm) or ClinVar (P/LP, 2 stars or more)."
    " A low level in blood can hide a higher one in other tissues."
)


def _hidden(row: Dict[str, Any], show_low: bool) -> bool:
    """A hidden tier's row, unless the allele is listed (MITOMAP/ClinVar)."""
    return is_hidden_tier(row.get("tier"), show_low) and not is_listed(row)


def muted_reasons(
    row: Dict[str, Any], status: Optional[str] = None, *flag_columns: str
) -> List[str]:
    """Why a row is greyed; empty when it is not.

    - a call Mutect2 filtered (``gatk_filter`` not PASS; a level read from the
      counts, ``called`` no, has no filter of its own);
    - a greyed flag (``artefact_site``, ``numt_like``) in ``flags`` or in any of
      ``flag_columns``;
    - a heteroplasmy (any tier but ``HOM``) of a sample whose ``status`` is a
      greyed one (``CELL_LINE``, ``CONTAMINATED``, ``HYPERMUTATED``).
    """
    reasons: List[str] = []
    gatk = row.get("gatk_filter")
    if row.get("called") != "no" and gatk not in (None, "", "PASS"):
        reasons.append(f"filtered: {gatk}")
    for column in ("flags", *flag_columns):
        for code in split_flags(row.get(column)):
            if code in GREYED_FLAGS:
                reasons.append(FLAGS[code].get("label", code))
    status = status if status is not None else row.get("sample_status")
    if status in GREYED_STATUSES and row.get("tier") != "HOM":
        reasons.append(status_info(status)["meaning"] or status_info(status)["label"])
    return list(dict.fromkeys(reasons))


# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------


def family_mito_dir(data_dir: Path, family_id: str) -> Path:
    return get_family_path(data_dir, family_id) / MITO_SUBDIR


def sample_mito_dir(data_dir: Path, sample_id: str) -> Path:
    return get_sample_path(data_dir, sample_id) / MITO_SUBDIR


def cohort_mito_dir(cohort: Any) -> Path:
    return cohort.path / MITO_SUBDIR


def mito_path(directory: Path, prefix: str, label: str, kind: Optional[str]) -> Path:
    """``<prefix>.<label>.<kind>.tsv``; ``kind`` ``None`` is the sample's row."""
    middle = f"{label}.{kind}" if kind else label
    return directory / f"{prefix}.{middle}.tsv"


def find_family_labels(data_dir: Path, family_id: str) -> List[str]:
    """Labels with a transmission table, the newest written first."""
    return find_labels(family_mito_dir(data_dir, family_id), family_id, "transmission")


def find_cohort_labels(cohort: Any) -> List[str]:
    """Labels with a cohort samples table, the newest written first."""
    return find_labels(cohort_mito_dir(cohort), cohort.name, "samples")


def params_label(cohort: Any) -> Optional[str]:
    """The cohort params' ``mito_label``, if set."""
    params_file = getattr(cohort, "params_file", None) if cohort else None
    params = load_params(params_file) if params_file else {}
    label = params.get("mito_label")
    return str(label) if label else None


def pick_label(labels: Sequence[str], wanted: Optional[str]) -> Optional[str]:
    """``wanted`` when written, else the newest label."""
    if wanted and wanted in labels:
        return wanted
    return labels[0] if labels else None


def probe_family_mito(data_dir: Path, family_id: str) -> bool:
    return bool(find_family_labels(data_dir, family_id))


def probe_cohort_mito(cohort: Any) -> bool:
    return bool(find_cohort_labels(cohort))


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def read_mito_table(path: Optional[Path], kind: str) -> Optional[pl.DataFrame]:
    """Read one mito TSV, ``.`` as null and identifiers as strings.

    Columns the file lacks are added as nulls. ``None`` when the path is
    ``None``, missing or empty.
    """
    if path is None or not path.exists():
        return None
    df = read_tsv_or_none(
        path,
        null_values=NULL_VALUES,
        infer_schema_length=10000,
        string_columns=_STRING_COLUMNS,
    )
    if df is None:
        return None
    missing = [c for c in _COLUMNS.get(kind, []) if c not in df.columns]
    if missing:
        df = df.with_columns([pl.lit(None).alias(c) for c in missing])
    return df


def _rows(df: Optional[pl.DataFrame]) -> List[Dict[str, Any]]:
    if df is None or len(df) == 0:
        return []
    rows = df.to_dicts()
    for row in rows:
        for column in _INT_COLUMNS:
            value = row.get(column)
            if isinstance(value, float) and value == value:
                row[column] = int(value)
    return rows


#: ``(path, mtime, size)`` -> rows; a rewrite by the next run is picked up.
_table_cache: Dict[Tuple[str, float, int], List[Dict[str, Any]]] = {}


def _stat_key(path: Path) -> Optional[Tuple[str, float, int]]:
    try:
        stat = path.stat()
    except OSError:
        return None
    return (str(path), stat.st_mtime, stat.st_size)


def read_rows(path: Path, kind: str) -> List[Dict[str, Any]]:
    """A table's rows, cached on the file's stat; ``[]`` when missing or unreadable."""
    key = _stat_key(path)
    if key is None:
        return []
    if key not in _table_cache:
        for old in [k for k in _table_cache if k[0] == key[0]]:
            del _table_cache[old]
        try:
            _table_cache[key] = _rows(read_mito_table(path, kind))
        except Exception:
            logger.warning("Failed to read %s", path, exc_info=True)
            _table_cache[key] = []
    return _table_cache[key]


def clear_mito_cache() -> None:
    """Drop every cached table (tests, and after a data directory switch)."""
    _table_cache.clear()


@dataclass
class MitoFamily:
    """A family's mito tables for one label, and its members' sample rows."""

    label: str
    labels: List[str]
    lineage: List[Dict[str, Any]]
    transmission: List[Dict[str, Any]]
    #: Sample ID -> the sample's one-row metrics table.
    samples: Dict[str, Dict[str, Any]] = field(default_factory=dict)

    def status_of(self, sample: str) -> Optional[str]:
        row = self.samples.get(sample) or self.lineage_of(sample) or {}
        return row.get("status")

    def lineage_of(self, sample: str) -> Optional[Dict[str, Any]]:
        return next((r for r in self.lineage if r.get("sample") == sample), None)


def load_family_mito(
    data_dir: Path,
    family_id: str,
    cohort: Any = None,
    label: Optional[str] = None,
) -> Optional[MitoFamily]:
    """The family's tables (the params' ``mito_label``, else the newest). Blocking."""
    labels = find_family_labels(data_dir, family_id)
    chosen = pick_label(labels, label or params_label(cohort))
    if chosen is None:
        return None
    directory = family_mito_dir(data_dir, family_id)
    lineage = read_rows(mito_path(directory, family_id, chosen, "lineage"), "lineage")
    transmission = read_rows(
        mito_path(directory, family_id, chosen, "transmission"), "transmission"
    )
    members = {r.get("sample") for r in lineage} | {
        r.get("sample") for r in transmission
    }
    samples: Dict[str, Dict[str, Any]] = {}
    for sample in sorted(m for m in members if m):
        rows = read_rows(
            mito_path(sample_mito_dir(data_dir, sample), sample, chosen, None),
            "sample",
        )
        if rows:
            samples[sample] = rows[0]
    return MitoFamily(chosen, labels, lineage, transmission, samples)


@dataclass
class MitoCohort:
    """A cohort's mito tables for one label."""

    label: str
    labels: List[str]
    samples: List[Dict[str, Any]]
    sites: List[Dict[str, Any]]
    artefacts: List[Dict[str, Any]]


def load_cohort_mito(cohort: Any, label: Optional[str] = None) -> Optional[MitoCohort]:
    """The cohort's tables (the params' ``mito_label``, else the newest). Blocking."""
    labels = find_cohort_labels(cohort)
    chosen = pick_label(labels, label or params_label(cohort))
    if chosen is None:
        return None
    directory = cohort_mito_dir(cohort)
    return MitoCohort(
        chosen,
        labels,
        read_rows(mito_path(directory, cohort.name, chosen, "samples"), "samples"),
        read_rows(mito_path(directory, cohort.name, chosen, "sites"), "sites"),
        read_rows(mito_path(directory, cohort.name, chosen, "artefacts"), "artefacts"),
    )


# ---------------------------------------------------------------------------
# Table rows
# ---------------------------------------------------------------------------


def _badge(info: Dict[str, str], tooltip: str = "") -> List[Dict[str, str]]:
    if not info.get("label"):
        return []
    badge = {"label": info["label"], "color": info["color"]}
    if info.get("textColor"):
        badge["textColor"] = info["textColor"]
    if tooltip or info.get("help"):
        badge["tooltip"] = tooltip or info.get("help", "")
    return [badge]


#: The Filter cell of a member with no call (its level read from the counts).
NOT_CALLED = "not called"
#: The value a header filter matches for an empty cell.
NONE_VALUE = "(none)"


def filter_category(row: Dict[str, Any]) -> str:
    """``PASS``, Mutect2's filter, or ``not called`` (no call of its own)."""
    if row.get("called") == "no" or not row.get("gatk_filter"):
        return NOT_CALLED
    return str(row["gatk_filter"])


def transmission_rows(
    rows: Iterable[Dict[str, Any]],
    members: Optional[Iterable[str]] = None,
    show_low: bool = False,
    validations: Optional[Dict[Tuple[str, str], Dict[str, str]]] = None,
    diagnostics: Optional[Dict[Tuple[str, str], str]] = None,
) -> List[Dict[str, Any]]:
    """The family transmission table's rows, one per allele and member.

    ``members`` keeps those samples only (the page's selection). With
    ``show_low`` off, rows of the ``LOW`` tier are left out, and so is an
    allele left with no ``HOM`` or ``HET`` row: one seen only at an
    uncalibrated level. ``validations`` (``(sample, key) -> standing row``)
    and ``diagnostics`` (``(sample, key) -> verdict``) add the curation, keyed
    ``chrM:<pos>:<ref>:<alt>``.
    """
    from .mito_curation import diagnostic_badge, mt_key, validation_badge

    validations = validations or {}
    diagnostics = diagnostics or {}
    wanted = set(members) if members is not None else None
    rows = [r for r in rows if wanted is None or r.get("sample") in wanted]
    if not show_low:
        kept = {
            _allele(r) for r in rows if r.get("tier") in ("HOM", "HET") or is_listed(r)
        }
        rows = [r for r in rows if not _hidden(r, show_low) and _allele(r) in kept]
    out = []
    for r in rows:
        reasons = muted_reasons(r, None, "transmission_flags")
        shift = _float(r.get("shift"))
        tier = tier_info(r.get("tier"))
        trans = transmission_info(r.get("transmission"))
        key = mt_key(r.get("pos"), r.get("ref"), r.get("alt"))
        validation = validations.get((r.get("sample") or "", key))
        verdict = diagnostics.get((r.get("sample") or "", key), "")
        badges = flag_badges(r.get("flags"), r.get("transmission_flags"))
        tier_help = (
            LISTED_LOW_HELP
            if not show_low and is_hidden_tier(r.get("tier"), False)
            else ""
        )
        out.append(
            {
                "key": f"{r.get('sample')}|{_allele(r)}",
                "variant": variant_name(r),
                "_pos": r.get("pos") or 0,
                "_ref": r.get("ref") or "",
                "_alt": r.get("alt") or "",
                "_mt_key": key,
                "region": r.get("region") or "",
                "gene": r.get("gene") or "",
                "locus_class": r.get("locus_class") or "",
                "sample": r.get("sample") or "",
                "tier": tier["label"],
                "tier_badges": _badge(tier, tier_help),
                "_tier": r.get("tier") or "",
                "level": percent(r.get("level")),
                "_level": _float(r.get("level")) or 0.0,
                "reads": _reads(r.get("alt_reads"), r.get("depth")),
                "mother_level": percent(r.get("mother_level")),
                "_mother_level": _float(r.get("mother_level")),
                "shift": _shift_text(shift),
                "_shift": shift,
                "transmission": trans["label"] if r.get("transmission") else "",
                "transmission_badges": _badge(trans) if r.get("transmission") else [],
                "_transmission": r.get("transmission") or "",
                "father_level": percent(r.get("father_level")),
                "floor": percent(r.get("numt_floor")),
                "flags": "",
                "flags_badges": badges,
                "_flag_labels": [b["label"] for b in badges],
                "gatk_filter": filter_category(r),
                "status": status_info(r.get("sample_status"))["label"]
                if r.get("sample_status") not in (None, "OK")
                else "",
                "_status_code": r.get("sample_status") or "",
                "validation": (validation or {}).get("Validation", ""),
                "validation_badges": validation_badge(validation),
                "diagnostic": verdict,
                "diagnostic_badges": diagnostic_badge(verdict),
                "note": "; ".join(reasons),
                "_muted": bool(reasons),
                **evidence_fields(r),
            }
        )
    out.sort(key=lambda r: (r["_pos"], r["variant"], r["sample"]))
    return out


def _allele(r: Dict[str, Any]) -> Tuple[Any, Any, Any]:
    return (r.get("pos"), r.get("ref"), r.get("alt"))


def _reads(alt: Any, depth: Any) -> str:
    if alt is None and depth is None:
        return ""
    return f"{alt if alt is not None else '?'}/{depth if depth is not None else '?'}"


def _shift_text(shift: Optional[float]) -> str:
    if shift is None:
        return ""
    arrow = "↑" if shift > 0 else "↓" if shift < 0 else ""
    return f"{arrow}{abs(shift) * 100:.1f} pts".strip()


def member_cards(
    family: MitoFamily, members: Iterable[str], curator: bool
) -> List[Dict[str, Any]]:
    """One QC card per member: status, mtCN, haplogroup, the maternal check."""
    cards = []
    for sample in members:
        metrics = family.samples.get(sample, {})
        lineage = family.lineage_of(sample) or {}
        if not metrics and not lineage:
            continue
        status = metrics.get("status") or lineage.get("status")
        check = lineage.get("maternal_check")
        cards.append(
            {
                "sample": sample,
                "status": status_info(status),
                "status_code": status or "",
                "mtcn": _float(metrics.get("mtcn")),
                "depth": _float(metrics.get("chrm_mean_depth")),
                "haplogroup": metrics.get("haplogroup") or lineage.get("haplogroup"),
                "haplogroup_quality": _float(
                    metrics.get("haplogroup_quality")
                    or lineage.get("haplogroup_quality")
                ),
                "contamination": _float(metrics.get("contamination_level")),
                "floor": _float(metrics.get("numt_floor")),
                "n_het": metrics.get("n_het"),
                "n_low": metrics.get("n_low"),
                "maternal": maternal_check_info(check, curator) if check else None,
                "maternal_code": check or "",
                "mismatches": lineage.get("maternal_mismatches"),
                "sibling_mismatch": lineage.get("sibling_mismatch"),
            }
        )
    return cards


def lineage_summary(
    family: MitoFamily, members: Iterable[str], curator: bool
) -> Tuple[str, str]:
    """One line over the cards, and its colour: consistent, or the worst check."""
    wanted = set(members)
    rows = [r for r in family.lineage if r.get("sample") in wanted]
    tested = [
        r
        for r in rows
        if r.get("maternal_check") not in (None, "NO_MOTHER", "NOT_TESTED")
    ]
    if not tested:
        return ("No mother-child pair to compare", "#9e9e9e")
    order = ["MISMATCH", "ONE_DIFFERENCE", "PASS"]
    worst = min(
        tested,
        key=lambda r: (
            order.index(r["maternal_check"]) if r["maternal_check"] in order else 99
        ),
    )
    code = worst["maternal_check"]
    info = maternal_check_info(code, curator)
    if code == "PASS":
        haplogroups = sorted(
            {r.get("haplogroup") for r in tested if r.get("haplogroup")}
        )
        tail = f" ({', '.join(haplogroups)})" if haplogroups else ""
        return (f"{info['label']}{tail}", info["color"])
    return (f"{worst.get('sample')}: {info['label']}", info["color"])


def cohort_sample_rows(
    samples: Iterable[Dict[str, Any]],
    keys: Optional[Set[Tuple[str, str]]],
    cohort_name: str,
    curator: bool,
    family_url: Any = None,
) -> List[Dict[str, Any]]:
    """The cohort samples table, restricted to ``keys`` ``(family_id, sample)``."""
    out = []
    for r in samples:
        fid, sample = r.get("family_id") or "", r.get("sample") or ""
        if keys is not None and (fid, sample) not in keys:
            continue
        status = status_info(r.get("status"))
        check = r.get("maternal_check")
        maternal = maternal_check_info(check, curator) if check else None
        quality = _float(r.get("haplogroup_quality"))
        out.append(
            {
                "key": f"{fid}|{sample}",
                "sample": sample,
                "FID": fid,
                "_href": f"/cohort/{cohort_name}/family/{fid}?tab=mt",
                "founder": r.get("founder") or "",
                "status": status["label"],
                "status_badges": _badge(status, status["meaning"]),
                "mtcn": _round(r.get("mtcn"), 1),
                "depth": _round(r.get("chrm_mean_depth"), 0),
                "haplogroup": r.get("haplogroup") or "",
                "haplogroup_quality": _round(quality, 2),
                "contamination": percent(r.get("contamination_level")),
                "floor": percent(r.get("numt_floor")),
                "n_hom": r.get("n_hom"),
                "n_het": r.get("n_het"),
                "n_low": r.get("n_low"),
                "maternal": maternal["label"] if maternal else "",
                "maternal_badges": _badge(maternal) if maternal else [],
                "sibling_mismatch": r.get("sibling_mismatch") or "",
                "_muted": r.get("status") in GREYED_STATUSES,
            }
        )
    out.sort(key=lambda r: (r["FID"], r["sample"]))
    return out


def _round(value: Any, digits: int) -> Optional[float]:
    number = _float(value)
    if number is None:
        return None
    return round(number) if digits == 0 else round(number, digits)


def site_rows(
    sites: Iterable[Dict[str, Any]],
    show_low: bool = False,
    gene: str = "",
    region: str = "",
    locus_class: str = "",
    heteroplasmic_only: bool = False,
    hide_greyed: bool = False,
) -> List[Dict[str, Any]]:
    """The cohort sites table, filtered.

    With ``show_low`` off, a site seen only at the ``LOW`` tier (no homoplasmy
    nor heteroplasmy above it) is left out, unless it is listed (MITOMAP
    ``Cfrm``, ClinVar P/LP with 2 stars or more). ``gene`` matches the gene or the
    position (``MT-ND1``, ``3243``), ``region`` and ``locus_class`` exactly
    (``tRNA`` also matches ``tRNA,tRNA``-style pairs).
    """
    query = gene.strip().lower()
    out = []
    for r in sites:
        hom, het = r.get("hom_ac") or 0, r.get("het_ac") or 0
        listed = is_listed(r)
        if not show_low and not hom and not het and not listed:
            continue
        low_shown = show_low or listed
        if heteroplasmic_only and not het and not (low_shown and r.get("low_ac")):
            continue
        if (
            query
            and query not in (r.get("gene") or "").lower()
            and query != str(r.get("pos"))
        ):
            continue
        if region and r.get("region") != region:
            continue
        if locus_class and locus_class not in split_flags(r.get("locus_class")):
            continue
        reasons = muted_reasons(r)
        if hide_greyed and reasons:
            continue
        out.append(
            {
                "key": "|".join(map(str, _allele(r))),
                "variant": variant_name(r),
                "_pos": r.get("pos") or 0,
                "variant_type": r.get("variant_type") or "",
                "region": r.get("region") or "",
                "gene": r.get("gene") or "",
                "locus_class": r.get("locus_class") or "",
                "n_samples": r.get("n_samples"),
                "hom": _ac(r.get("hom_ac"), r.get("hom_an")),
                "_hom_ac": hom,
                "het": _ac(r.get("het_ac"), r.get("het_an")),
                "_het_ac": het,
                "low_ac": r.get("low_ac"),
                "max_het_level": percent(r.get("max_het_level")),
                "_max_het": _float(r.get("max_het_level")) or 0.0,
                "founders_hom": _ac(r.get("founders_hom_ac"), r.get("founders_hom_an")),
                "founders_het": _ac(r.get("founders_het_ac"), r.get("founders_het_an")),
                "flags": "",
                "flags_badges": flag_badges(r.get("flags")),
                "note": "; ".join(reasons),
                "_muted": bool(reasons),
                **evidence_fields(r),
            }
        )
    out.sort(key=lambda r: (r["_pos"], r["variant"]))
    return out


def _ac(ac: Any, an: Any) -> str:
    if ac is None and an is None:
        return ""
    return f"{ac if ac is not None else 0}/{an if an is not None else '?'}"


def artefact_rows(artefacts: Iterable[Dict[str, Any]]) -> List[Dict[str, Any]]:
    out = []
    for r in artefacts:
        out.append(
            {
                "key": "|".join(map(str, _allele(r))),
                "variant": variant_name(r),
                "_pos": r.get("pos") or 0,
                "low_carriers": r.get("low_carriers"),
                "usable_samples": r.get("usable_samples"),
                "share": percent(r.get("share")),
                "_share": _float(r.get("share")) or 0.0,
                "numt_rho": _round(r.get("numt_rho"), 2),
                "reason": (r.get("reason") or "").replace("_", " "),
            }
        )
    out.sort(key=lambda r: r["_pos"])
    return out


def status_counts(samples: Iterable[Dict[str, Any]]) -> Dict[str, int]:
    """Samples per status, in the config's order, unknown ones last."""
    counts: Dict[str, int] = {}
    for r in samples:
        status = r.get("status") or ""
        counts[status] = counts.get(status, 0) + 1
    order = list(STATUSES)
    return dict(
        sorted(
            counts.items(),
            key=lambda kv: (order.index(kv[0]) if kv[0] in order else 99, kv[0]),
        )
    )


# ---------------------------------------------------------------------------
# Header filters of the family table
# ---------------------------------------------------------------------------

#: Columns with a multiselect in the family table's header, and the row field
#: each matches (a list field matches when any of its values is chosen).
FAMILY_FILTER_FIELDS: Dict[str, str] = {
    "sample": "sample",
    "locus_class": "locus_class",
    "region": "region",
    "tier": "tier",
    "transmission": "transmission",
    "flags": "_flag_labels",
    "gatk_filter": "gatk_filter",
    "validation": "validation",
}
#: Text filters: a case-insensitive substring of the cell.
FAMILY_TEXT_FILTERS = ("variant", "gene")
#: The family table opens on the coding region and the calls Mutect2 passed
#: (and members with no call, whose levels give the mother's side).
DEFAULT_FAMILY_FILTERS: Dict[str, List[str]] = {
    "region": ["coding"],
    "gatk_filter": ["PASS", NOT_CALLED],
}


def _cell_values(row: Dict[str, Any], field: str) -> List[str]:
    value = row.get(field)
    if isinstance(value, list):
        return [str(v) for v in value] or [NONE_VALUE]
    return [str(value)] if value not in (None, "") else [NONE_VALUE]


def filter_options(rows: Iterable[Dict[str, Any]], column: str) -> List[str]:
    """The values a multiselect offers: those in ``rows``, sorted, none last."""
    field = FAMILY_FILTER_FIELDS[column]
    values = {v for r in rows for v in _cell_values(r, field)}
    return sorted(values - {NONE_VALUE}) + (
        [NONE_VALUE] if NONE_VALUE in values else []
    )


def apply_filters(
    rows: Iterable[Dict[str, Any]], filters: Dict[str, Any]
) -> List[Dict[str, Any]]:
    """The rows the header filters keep; an empty filter keeps everything."""
    out = list(rows)
    for column, value in (filters or {}).items():
        if value in (None, "", []):
            continue
        if column in FAMILY_FILTER_FIELDS and isinstance(value, list):
            wanted = set(value)
            field = FAMILY_FILTER_FIELDS[column]
            out = [r for r in out if wanted & set(_cell_values(r, field))]
        elif column in FAMILY_TEXT_FILTERS:
            text = str(value).strip().lower()
            out = [r for r in out if text in str(r.get(column) or "").lower()]
    return out


# ---------------------------------------------------------------------------
# The cohort's de novo heteroplasmies
# ---------------------------------------------------------------------------


def load_cohort_transmission(
    data_dir: Path, cohort: Any, label: Optional[str] = None
) -> List[Dict[str, Any]]:
    """Every family's transmission rows of the cohort (one label). Blocking.

    There is no cohort transmission table: each family's is read, and cached
    on its stat as the others.
    """
    wanted = label or params_label(cohort)
    out: List[Dict[str, Any]] = []
    for fid in sorted(getattr(cohort, "families", {}) or {}):
        labels = find_family_labels(data_dir, fid)
        chosen = pick_label(labels, wanted)
        if chosen is None:
            continue
        path = mito_path(family_mito_dir(data_dir, fid), fid, chosen, "transmission")
        out.extend(read_rows(path, "transmission"))
    return out


#: Classes the cohort table lists; ``uncertain`` behind its switch.
DENOVO_CLASSES = ("de_novo",)
UNCERTAIN_CLASS = "uncertain"


def cohort_denovo_rows(
    rows: Iterable[Dict[str, Any]],
    keys: Optional[Set[Tuple[str, str]]],
    cohort_name: str,
    show_low: bool = False,
    include_uncertain: bool = False,
    validations: Optional[Dict[Tuple[str, str, str], Dict[str, str]]] = None,
    diagnostics: Optional[Dict[Tuple[str, str, str], str]] = None,
) -> List[Dict[str, Any]]:
    """The children's ``de_novo`` rows across the cohort (``uncertain`` too).

    ``keys`` keeps ``(family_id, sample)`` of the individuals filter.
    ``validations`` and ``diagnostics`` are keyed ``(family, sample, key)``.
    """
    from .mito_curation import review_link

    classes = set(DENOVO_CLASSES) | ({UNCERTAIN_CLASS} if include_uncertain else set())
    by_fid_v: Dict[str, Dict[Tuple[str, str], Dict[str, str]]] = {}
    for (f, s, k), v in (validations or {}).items():
        by_fid_v.setdefault(f, {})[(s, k)] = v
    by_fid_d: Dict[str, Dict[Tuple[str, str], str]] = {}
    for (f, s, k), d in (diagnostics or {}).items():
        by_fid_d.setdefault(f, {})[(s, k)] = d
    out = []
    for r in rows:
        if r.get("transmission") not in classes:
            continue
        fid, sample = r.get("family_id") or "", r.get("sample") or ""
        if keys is not None and (fid, sample) not in keys:
            continue
        if _hidden(r, show_low):
            continue
        (row,) = transmission_rows(
            [r], show_low=True, validations=by_fid_v.get(fid),
            diagnostics=by_fid_d.get(fid),
        )  # fmt: skip
        row["key"] = f"{fid}|{row['key']}"
        row["FID"] = fid
        link = review_link(sample, r.get("pos"), r.get("ref"), r.get("alt"))
        row["_href"] = f"/cohort/{cohort_name}/family/{fid}?tab=mt&mtv={link}"
        out.append(row)
    out.sort(key=lambda r: (r["_pos"], r["variant"], r["FID"], r["sample"]))
    return out
