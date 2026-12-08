"""Curation of mtDNA variants: validations and diagnostics of kind ``MT``.

A variant is keyed ``chrM:<pos>:<ref>:<alt>`` (rCRS positions, the step's
alleles), per family and sample, in ``validations/mito.tsv`` and
``diagnostics/mito.tsv``. The validation file has the SNV/SV header, so
:func:`genetics_viz.components.validation_loader.load_validation_map` reads it
unchanged, plus what an mtDNA call needs:

- ``Inheritance`` is the origin, adapted to a maternally inherited genome:
  ``maternal`` (the mother carries it), ``de novo`` (the mother does not: a new
  germline or somatic heteroplasmy), ``unknown``. There is no paternal origin;
- ``Heteroplasmy`` is the state the curator saw: ``homoplasmic`` or
  ``heteroplasmic``;
- ``Level`` the level shown when validated, and ``MitoLabel`` the step's label.

Writes check :func:`genetics_viz.utils.auth.can_write` themselves.
"""

import csv
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

from .auth import can_write
from .diagnostic_files import diagnostic_path
from .tsv import append_tsv_row
from .validation_files import validation_path

#: The validation and diagnostic type label (``VALIDATION_KINDS``).
KIND = "MT"

HEADER = [
    "FID", "Variant", "Sample", "User", "Inheritance", "Validation",
    "Comment", "Ignore", "Timestamp",
    "Heteroplasmy", "Level", "MitoLabel",
]  # fmt: skip

VALIDATIONS = ["present", "absent", "uncertain"]
#: mtDNA is inherited from the mother only: no paternal origin.
ORIGINS = ["unknown", "maternal", "de novo"]
#: ``""`` is not recorded.
HETEROPLASMY = ["", "homoplasmic", "heteroplasmic"]

#: Colour of a validation status chip and badge.
VALIDATION_COLORS: Dict[str, str] = {
    "present": "#2e7d32",
    "absent": "#c62828",
    "uncertain": "#ef6c00",
}


def mt_key(pos: Any, ref: Any, alt: Any) -> str:
    """``chrM:3243:A:G``."""
    return f"chrM:{pos}:{ref}:{alt}"


def parse_mt_key(key: str) -> Optional[Tuple[int, str, str]]:
    """``(3243, "A", "G")`` for ``chrM:3243:A:G``; ``None`` when malformed."""
    parts = (key or "").split(":")
    if len(parts) != 4 or parts[0] not in ("chrM", "MT", "M"):
        return None
    try:
        return int(parts[1]), parts[2], parts[3]
    except ValueError:
        return None


def mt_name(key: str) -> str:
    """``m.3243A>G`` for a key; the key itself when it does not parse."""
    parsed = parse_mt_key(key)
    if parsed is None:
        return key
    pos, ref, alt = parsed
    return f"m.{pos}{ref}>{alt}"


def parse_review_link(value: Optional[str]) -> Optional[Tuple[str, int, str, str]]:
    """``("S3", 4216, "T", "C")`` for a link's ``mtv=S3:4216:T:C``."""
    parts = (value or "").split(":")
    if len(parts) < 4:
        return None
    sample = ":".join(parts[:-3])
    try:
        pos = int(parts[-3])
    except ValueError:
        return None
    if not sample or not parts[-2] or not parts[-1]:
        return None
    return sample, pos, parts[-2], parts[-1]


def review_link(sample: str, pos: Any, ref: Any, alt: Any) -> str:
    return f"{sample}:{pos}:{ref}:{alt}"


def review_link_for_key(sample: str, key: str) -> str:
    """The link value of a validation row's review (``S3:4216:T:C``)."""
    parsed = parse_mt_key(key)
    if parsed is None:
        return sample
    return review_link(sample, *parsed)


def validation_file(data_dir: Path) -> Path:
    return validation_path(data_dir, KIND)


def diagnostic_file(data_dir: Path) -> Path:
    return diagnostic_path(data_dir, KIND)


def save_mt_validation(
    data_dir: Path,
    *,
    family_id: str,
    sample: str,
    pos: Any,
    ref: str,
    alt: str,
    user: str,
    validation: str,
    origin: str = "unknown",
    heteroplasmy: str = "",
    level: str = "",
    label: str = "",
    comment: str = "",
    timestamp: Optional[str] = None,
) -> None:
    """Append one validation. Refused for viewers and for unknown values."""
    if not can_write():
        raise PermissionError("Only curators and administrators can save validations")
    if validation not in VALIDATIONS:
        raise ValueError(f"Unknown validation: {validation!r}")
    if origin not in ORIGINS:
        raise ValueError(f"Unknown origin: {origin!r}")
    if heteroplasmy not in HETEROPLASMY:
        raise ValueError(f"Unknown heteroplasmy state: {heteroplasmy!r}")
    if not ref or not alt or parse_mt_key(mt_key(pos, ref, alt)) is None:
        raise ValueError("No mtDNA variant to validate")
    if not user:
        raise ValueError("No user to record the validation under")
    fields = [
        family_id, mt_key(pos, ref, alt), sample, user, origin, validation,
        " ".join(comment.split()), "0",
        timestamp or datetime.now().isoformat(),
        heteroplasmy, level, label,
    ]  # fmt: skip
    append_tsv_row(validation_file(data_dir), HEADER, fields)


def _read(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with open(path, "r", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def read_mt_validations(
    data_dir: Path, family_id: Optional[str] = None, key: Optional[str] = None
) -> List[Dict[str, str]]:
    """MT validations, oldest first, optionally of one family and one key."""
    return [
        row
        for row in _read(validation_file(data_dir))
        if (family_id is None or row.get("FID") == family_id)
        and (key is None or row.get("Variant") == key)
    ]


def standing(rows: Iterable[Dict[str, str]]) -> Dict[Tuple[str, str], Dict[str, str]]:
    """``(sample, key) -> the last row that is not ignored``."""
    out: Dict[Tuple[str, str], Dict[str, str]] = {}
    for row in rows:
        if row.get("Ignore", "0") == "1":
            continue
        if row.get("Sample") and row.get("Variant"):
            out[(row["Sample"], row["Variant"])] = row
    return out


def standing_by_family(
    rows: Iterable[Dict[str, str]],
) -> Dict[Tuple[str, str, str], Dict[str, str]]:
    """``(family, sample, key) -> the last row that is not ignored``."""
    out: Dict[Tuple[str, str, str], Dict[str, str]] = {}
    for row in rows:
        if row.get("Ignore", "0") == "1":
            continue
        if row.get("Sample") and row.get("Variant"):
            out[(row.get("FID") or "", row["Sample"], row["Variant"])] = row
    return out


def family_curation(
    data_dir: Path, family_id: str
) -> Tuple[Dict[Tuple[str, str], Dict[str, str]], Dict[Tuple[str, str], str]]:
    """One family's standing validations and verdicts, keyed ``(sample, key)``."""
    validations = standing(read_mt_validations(data_dir, family_id))
    verdicts = {
        (s, k): v for (_, s, k), v in standing_diagnostics(data_dir, family_id).items()
    }
    return validations, verdicts


def standing_diagnostics(
    data_dir: Path, family_id: Optional[str] = None
) -> Dict[Tuple[str, str, str], str]:
    """``(family, sample, key) -> verdict``, the last diagnostic not ignored.

    Several curators' differing verdicts read ``conflicting``, as everywhere.
    """
    from .diagnostic_badges import CONFLICTING

    per: Dict[Tuple[str, str, str], Dict[str, str]] = {}
    for row in _read(diagnostic_file(data_dir)):
        if family_id is not None and row.get("FID") != family_id:
            continue
        if row.get("Ignore", "0") == "1":
            continue
        key = (row.get("FID") or "", row.get("Sample") or "", row.get("Variant") or "")
        per.setdefault(key, {})[row.get("User") or ""] = row.get("Diagnostic") or ""
    out: Dict[Tuple[str, str, str], str] = {}
    for key, by_user in per.items():
        verdicts = {v for v in by_user.values() if v}
        if verdicts:
            out[key] = verdicts.pop() if len(verdicts) == 1 else CONFLICTING
    return out


def validation_badge(row: Optional[Dict[str, str]]) -> List[Dict[str, str]]:
    """The standing validation as one badge (``present · de novo``)."""
    if not row:
        return []
    status = row.get("Validation") or ""
    origin = row.get("Inheritance") or ""
    label = status + (f" · {origin}" if origin and origin != "unknown" else "")
    tooltip = (
        f"Validated by {row.get('User', '')} on {(row.get('Timestamp') or '')[:10]}"
    )
    if row.get("Comment"):
        tooltip += f": {row['Comment']}"
    return [
        {
            "label": label,
            "color": VALIDATION_COLORS.get(status, "#757575"),
            "tooltip": tooltip,
        }
    ]


def diagnostic_badge(verdict: str) -> List[Dict[str, str]]:
    if not verdict:
        return []
    from .diagnostic_badges import verdict_color, verdict_label, verdict_symbol

    return [
        {
            "label": verdict_symbol(verdict) or verdict,
            "color": verdict_color(verdict),
            "tooltip": verdict_label(verdict),
        }
    ]


def describe(entry: Dict[str, Any]) -> str:
    """A diagnostic row as ``m.3243A>G · MT-TL1``."""
    name = mt_name(entry.get("Variant") or "")
    gene = (entry.get("Gene") or "").strip()
    return f"{name} · {gene}" if gene and gene not in ("-", ".") else name
