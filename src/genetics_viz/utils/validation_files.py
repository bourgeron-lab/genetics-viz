"""The curation files under ``<data_dir>/validations/``, one per variant kind.

The validation pages read every kind; listing them here keeps a new kind a
one-line change instead of a hunt through hand-copied ``snvs.tsv``/``svs.tsv``
branches.
"""

from pathlib import Path
from typing import Dict, List, Tuple

#: (type label shown in the pages, file name), in display order.
VALIDATION_KINDS: List[Tuple[str, str]] = [
    ("SNV", "snvs.tsv"),
    ("SV", "svs.tsv"),
    ("STR", "strs.tsv"),
    ("UPD", "upds.tsv"),
    # Whole-chromosome events (WisecondorX, the Sample QC karyotype).
    ("Aneuploidy", "aneuploidies.tsv"),
    # mtDNA variants (ghfc-ngs mito step), keyed chrM:<pos>:<ref>:<alt>.
    ("MT", "mito.tsv"),
    # Mobile element insertions (ghfc-ngs mei step), keyed
    # <chrom>:<pos>:INS:<class>.
    ("MEI", "meis.tsv"),
    # Vedette SV calls (svs/vedette/): keyed as SVs, kept apart for the
    # caller's development, with its version.
    ("Vedette", "vedette.tsv"),
]

VALIDATION_TYPES: List[str] = [label for label, _ in VALIDATION_KINDS]

#: Chart colour per type.
TYPE_COLORS: Dict[str, str] = {
    "SNV": "#3b82f6",
    "SV": "#8b5cf6",
    "STR": "#0d9488",
    "UPD": "#5d4037",
    "Aneuploidy": "#be185d",
    "MT": "#00897b",
    "MEI": "#6d4c41",
    "Vedette": "#c2410c",
}


def validation_path(data_dir: Path, vtype: str) -> Path:
    """``<data_dir>/validations/<file>`` for a type label (``SNV``, ``SV``, ``STR``, ``UPD``, ``Aneuploidy``, ``MT``, ``MEI``, ``Vedette``)."""
    name = dict(VALIDATION_KINDS)[vtype]
    return data_dir / "validations" / name


def validation_paths(data_dir: Path) -> List[Tuple[str, Path]]:
    """Every kind's file, existing or not, in display order."""
    return [(vtype, validation_path(data_dir, vtype)) for vtype in VALIDATION_TYPES]
