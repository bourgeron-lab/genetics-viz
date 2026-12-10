"""Data availability checking for samples and families.

Provides functions to check which data files and directories exist
for a given sample or family, used by the home page search and
standalone family page.
"""

from pathlib import Path
from typing import Any, Dict, Optional

from genetics_viz.utils.cnv_coverage import (
    CN_CONFIG,
    CORRECTED,
    find_sample_coverage,
)
from genetics_viz.utils.sharding import get_family_path, get_sample_path


def cram_urls(data_dir: Path, sample: str) -> Optional[Dict[str, str]]:
    """The sample's CRAM and index URLs for igv.js, when the CRAM is there."""
    from genetics_viz.models import is_dummy_id
    from genetics_viz.utils.data import get_static_prefix
    from genetics_viz.utils.sharding import get_sample_url

    if not sample or is_dummy_id(sample):
        return None
    name = f"{sample}.GRCh38_GIABv3.cram"
    if not (get_sample_path(data_dir, sample) / "sequences" / name).exists():
        return None
    base = f"{get_static_prefix()}/{get_sample_url(data_dir, sample)}/sequences"
    return {"url": f"{base}/{name}", "indexURL": f"{base}/{name}.crai"}


def check_sample_availability(data_dir: Path, sample_id: str) -> dict[str, Any]:
    """Check which data files exist for a sample.

    Returns a dict with boolean flags for each data type.
    Blocking I/O — callers should wrap in asyncio.to_thread().
    """
    sample_path = get_sample_path(data_dir, sample_id)
    seq_dir = sample_path / "sequences"
    coverages = find_sample_coverage(data_dir, sample_id)
    # The corrected coverage (GC and coverage wave divided out) when there is one.
    if CN_CONFIG.get("prefer_corrected", True):
        coverages = sorted(coverages, key=lambda c: not c.tag.endswith(CORRECTED))

    return {
        "exists": sample_path.is_dir(),
        "cram": (seq_dir / f"{sample_id}.GRCh38_GIABv3.cram").exists(),
        "cram_index": (seq_dir / f"{sample_id}.GRCh38_GIABv3.cram.crai").exists(),
        "bedgraph": (seq_dir / f"{sample_id}.by1000.bedgraph.gz").exists(),
        "bedgraph_index": (seq_dir / f"{sample_id}.by1000.bedgraph.gz.tbi").exists(),
        "vaf_bedgraph": (seq_dir / f"{sample_id}.vaf.bedgraph.gz").exists(),
        # File name of the normalised coverage bigWig (in ``coverage/``), or "".
        "coverage_bigwig": coverages[0].bigwig.name if coverages else "",
        "coverage_corrected": bool(coverages) and coverages[0].tag.endswith(CORRECTED),
        "deepvariant": (sample_path / "deepvariant").is_dir(),
        "svs": (sample_path / "svs").is_dir(),
        "str_expansionhunter": (sample_path / "str" / "expansionhunter").is_dir(),
    }


def check_family_availability(
    data_dir: Path, family_id: str, sample_ids: list[str] | None = None
) -> dict[str, Any]:
    """Check which data files/directories exist for a family.

    Returns a dict with family-level and per-sample availability.
    Blocking I/O — callers should wrap in asyncio.to_thread().
    """
    family_path = get_family_path(data_dir, family_id)

    result: dict[str, Any] = {
        "exists": family_path.is_dir(),
        "pedigree": (family_path / f"{family_id}.pedigree.tsv").exists(),
        "vcfs": (family_path / "vcfs").is_dir(),
        "wombat": (family_path / "wombat").is_dir(),
        "wisecondorx": (family_path / "svs" / "wisecondorx").is_dir(),
        "str_expansionhunter": (family_path / "str" / "expansionhunter").is_dir(),
        "extractor": (family_path / "extractor").is_dir(),
    }

    if sample_ids:
        result["samples"] = {
            sid: check_sample_availability(data_dir, sid) for sid in sample_ids
        }

    return result
