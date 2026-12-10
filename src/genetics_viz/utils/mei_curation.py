"""Curation of mobile element insertions: validations and diagnostics of kind ``MEI``.

An insertion is keyed ``<chrom>:<pos>:INS:<class>`` (MEGAnE's position, the
base before the insertion), per family and sample, in ``validations/meis.tsv``
and ``diagnostics/meis.tsv``. The validation file has the SNV/SV columns, so
:func:`genetics_viz.components.validation_loader.load_validation_map` and the
Validation pages read it unchanged, then what an MEI needs: ``MeiClass``,
``Subfamily`` and ``MeiLabel`` (the step's label) as the curator saw them.

Writes check :func:`genetics_viz.utils.auth.can_write` themselves.
"""

from __future__ import annotations

import csv
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

from .auth import can_write
from .diagnostic_files import diagnostic_path
from .mei import class_info, consequence_info, parse_mei_key
from .tsv import append_tsv_row
from .validation_files import validation_path

#: The validation and diagnostic type label (``VALIDATION_KINDS``).
KIND = "MEI"

HEADER = [
    "FID", "Variant", "Sample", "User", "Inheritance", "Validation",
    "Comment", "Ignore", "Timestamp",
    "MeiClass", "Subfamily", "MeiLabel",
]  # fmt: skip

VALIDATIONS = ["present", "absent", "uncertain"]
INHERITANCES = [
    "unknown", "de novo", "paternal", "maternal", "not paternal",
    "not maternal", "either", "homozygous",
]  # fmt: skip

#: The form's inheritance from the step's transmission.
_SUGGESTED = {
    "absent_in_parents": "de novo",
    "inherited_father": "paternal",
    "inherited_mother": "maternal",
    "inherited_both": "either",
}


def suggested_inheritance(transmission: Optional[str], gt: Optional[str]) -> str:
    if gt == "1/1":
        return "homozygous"
    return _SUGGESTED.get(transmission or "", "unknown")


def validation_file(data_dir: Path) -> Path:
    return validation_path(data_dir, KIND)


def diagnostic_file(data_dir: Path) -> Path:
    return diagnostic_path(data_dir, KIND)


def save_mei_validation(
    data_dir: Path,
    *,
    family_id: str,
    sample: str,
    key: str,
    user: str,
    validation: str,
    inheritance: str = "unknown",
    mei_class: str = "",
    subfamily: str = "",
    label: str = "",
    comment: str = "",
    timestamp: Optional[str] = None,
) -> None:
    """Append one validation. Refused for viewers and for unknown values."""
    if not can_write():
        raise PermissionError("Only curators and administrators can save validations")
    if validation not in VALIDATIONS:
        raise ValueError(f"Unknown validation: {validation!r}")
    if inheritance not in INHERITANCES:
        raise ValueError(f"Unknown inheritance: {inheritance!r}")
    if parse_mei_key(key) is None:
        raise ValueError(f"Not an insertion key: {key!r}")
    if not family_id or not sample:
        raise ValueError("No family or sample to record the validation under")
    if not user:
        raise ValueError("No user to record the validation under")
    fields = [
        family_id, key, sample, user, inheritance, validation,
        " ".join(comment.split()), "0",
        timestamp or datetime.now().isoformat(),
        mei_class, subfamily, label,
    ]  # fmt: skip
    append_tsv_row(validation_file(data_dir), HEADER, fields)


def read_mei_validations(
    data_dir: Path,
    family_id: Optional[str] = None,
    key: Optional[str] = None,
    sample: Optional[str] = None,
) -> List[Dict[str, str]]:
    """MEI validations, oldest first, optionally of one family, key and sample."""
    path = validation_file(data_dir)
    if not path.exists():
        return []
    with open(path, "r", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    return [
        r
        for r in rows
        if (family_id is None or r.get("FID") == family_id)
        and (key is None or r.get("Variant") == key)
        and (sample is None or r.get("Sample") == sample)
    ]


def mei_name(key: str) -> str:
    """``Alu insertion at chr1:1000`` for a key; the key when it does not parse."""
    parsed = parse_mei_key(key)
    if parsed is None:
        return key
    chrom, pos, cls = parsed
    return f"{class_info(cls)['label']} insertion at {chrom}:{pos}"


def describe(entry: Dict[str, Any]) -> str:
    """A diagnostic row as ``Alu insertion at chr1:1000 · NRXN1``."""
    name = mei_name(entry.get("Variant") or "")
    gene = (entry.get("Gene") or "").strip()
    return f"{name} · {gene}" if gene and gene not in ("-", ".") else name


def impact_text(row: Dict[str, Any]) -> str:
    """The diagnostic's impact: the consequence's label."""
    cons = row.get("consequence")
    return consequence_info(cons)["label"] if cons else ""
