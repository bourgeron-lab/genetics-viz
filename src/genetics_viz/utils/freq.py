"""The ghfc-ngs ``freq`` step: cohort allele frequencies with true denominators.

The step keeps, per cohort and ``freq_label``, versions of two accumulators
(format 2, ghfc-ngs ``documentation/freq_step_plan.md``):

- ``cohorts/<C>/freq/<label>/current``: one line, ``v<N>``, the version to read;
- ``v<N>/sites.parquet``: every variant with an ALT in the cohort, sorted by
  chromosome and position in row groups of 20,000. AC, AN, AF, n_het, n_hom,
  n_hemi, n_families for all counted members and (``f_``) founders, the
  ancestry group maximum (``grpmax``, ``grpmax_af``, ``f_grpmax``,
  ``f_grpmax_af``), and per stratum ``<s>_ac <s>_an <s>_af <s>_n_hom
  <s>_n_hemi <s>_n_families`` and ``<s>_f_*``;
- ``v<N>/an/<chrom>.<set>.u16.zst`` and ``an/index.json``: AN per base, as
  zstd frames of 1 Mb of uint16. The sets are ``all``, ``founders``,
  ``<s>.all``, ``<s>.founders``; the index gives each frame's ``[offset,
  size]`` and each chromosome's ``length``. A set nobody is in has no frame
  and a zero-byte file: zeros;
- ``v<N>/manifest.tsv`` (the counted members of every family) and
  ``v<N>/freq.json`` (format, version, families, samples, counts per stratum).

A variant with an ALT anywhere in the cohort is read from the sites; any other
gets AC 0 and its AN from the arrays (an indel at its anchor base, ``POS``, as
the step counts it), so a variant private to an uncounted family still has a
denominator. Unlabelled members count in the total only. chrY, chrM and other
contigs are not counted: every value is null there.

Versions are immutable, and a run keeps the current one and the one before,
so a version read when a page is built stays readable while it is shown.
"""

from __future__ import annotations

import csv
import functools
import hashlib
import json
import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import polars as pl
import yaml
import zstandard

from .pipeline_params import load_params
from .sharding import get_family_path, get_sample_path

logger = logging.getLogger(__name__)

_CONFIG_PATH = Path(__file__).parent.parent / "config" / "freq.yaml"

#: The accumulator format this reader knows.
FORMAT = 2
FRAME = 1_000_000
KEYS = ["chrom", "pos", "ref", "alt"]
#: The named ancestry groups of the group maximum (``anc_other`` is not one).
GRPMAX_STRATA = ["anc_eur", "anc_afr", "anc_amr", "anc_maghreb"]
_VERSION_DIR = re.compile(r"v(\d+)")

#: Wombat row column -> sites column: the totals, the founders', the group max.
SITE_FIELDS: Dict[str, str] = {
    f"freq_{c}": c
    for c in (
        "ac", "an", "af", "n_families",
        "f_ac", "f_an", "f_af", "f_n_families",
        "grpmax", "grpmax_af", "f_grpmax", "f_grpmax_af",
    )
}  # fmt: skip
#: The columns :func:`lookup_variants` sets on a Wombat row.
FREQ_COLUMNS: List[str] = [*SITE_FIELDS, "freq_plat_skew"]


def _load_config() -> Dict[str, Any]:
    try:
        with open(_CONFIG_PATH) as fh:
            return yaml.safe_load(fh) or {}
    except Exception:
        logger.warning("Cannot read %s", _CONFIG_PATH, exc_info=True)
        return {}


_CONFIG = _load_config()
STRATUM_LABELS: Dict[str, str] = _CONFIG.get("strata") or {}
SKEW: Dict[str, float] = _CONFIG.get("platform_skew") or {}
PRESET_REPLACES: Dict[str, List[str]] = _CONFIG.get("preset_replaces") or {}
COLORS: Dict[str, str] = _CONFIG.get("colors") or {}


def stratum_label(stratum: str) -> str:
    return STRATUM_LABELS.get(stratum, stratum)


# ---------------------------------------------------------------------------
# Which version
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FreqVersion:
    """One version of a cohort's accumulators, as ``freq.json`` describes it."""

    path: Path
    label: str
    version: int
    info: Dict[str, Any] = field(hash=False, compare=False)
    #: The families of ``manifest.tsv``: counted in this version.
    families: frozenset = field(default=frozenset(), hash=False, compare=False)

    @property
    def format(self) -> Any:
        return self.info.get("format")

    @property
    def supported(self) -> bool:
        return self.format == FORMAT

    @property
    def strata(self) -> List[str]:
        """Every stratum, in the step's order (ancestry, then platform)."""
        return list(self.info.get("strata") or {})

    @property
    def ancestry_strata(self) -> List[str]:
        return [s for s in self.strata if s.startswith("anc_")]

    @property
    def platform_strata(self) -> List[str]:
        return [s for s in self.strata if s.startswith("plat_")]

    @property
    def chroms(self) -> List[str]:
        return list(self.info.get("chroms") or [])

    @property
    def frame(self) -> int:
        return int(self.info.get("frame") or FRAME)

    def summary(self) -> str:
        """``freq_v1 v2: 7 families, 18 genomes (12 founders)``."""
        return (
            f"{self.label} v{self.version}: {self.info.get('families', 0):,} families,"
            f" {self.info.get('samples', 0):,} genomes"
            f" ({self.info.get('founders', 0):,} founders)"
        )


def find_freq_labels(cohort_dir: Path) -> List[str]:
    """The labels under ``cohort_dir/freq`` with a version, newest-written first."""
    freq_dir = Path(cohort_dir) / "freq"
    found: List[Tuple[float, str]] = []
    try:
        children = list(freq_dir.iterdir())
    except OSError:
        return []
    for d in children:
        if d.name.startswith(".") or not d.is_dir():
            continue
        stamps = [
            p.stat().st_mtime
            for p in [d / "current", *d.glob("v*/freq.json")]
            if p.is_file()
        ]
        if stamps:
            found.append((max(stamps), d.name))
    return [name for _, name in sorted(found, key=lambda t: (-t[0], t[1]))]


def _complete(label_dir: Path, name: str) -> Optional[Path]:
    d = label_dir / name
    return d if _VERSION_DIR.fullmatch(name) and (d / "freq.json").is_file() else None


def _version_dir(label_dir: Path) -> Optional[Path]:
    """The version ``current`` names; without it (or when it names an
    incomplete one), the highest ``v<N>`` with a ``freq.json``."""
    try:
        named = (label_dir / "current").read_text().strip()
    except OSError:
        named = ""
    if named and (d := _complete(label_dir, named)) is not None:
        return d
    if named:
        logger.warning("%s/current names %r, not a complete version", label_dir, named)
    best: Optional[Tuple[int, Path]] = None
    for d in label_dir.glob("v*"):
        m = _VERSION_DIR.fullmatch(d.name)
        if m and (d / "freq.json").is_file():
            if best is None or int(m.group(1)) > best[0]:
                best = (int(m.group(1)), d)
    return best[1] if best else None


def _read_families(path: Path) -> frozenset:
    try:
        with open(path, newline="") as fh:
            return frozenset(
                row["family"]
                for row in csv.DictReader(fh, delimiter="\t")
                if row.get("family")
            )
    except (OSError, KeyError):
        return frozenset()


_StatKey = Tuple[Any, ...]
_version_cache: Dict[_StatKey, Optional[FreqVersion]] = {}


def _stat_key(label_dir: Path) -> _StatKey:
    """What a version choice depends on: ``current``, and the directory's
    listing for a tree without it."""
    key: List[Any] = [str(label_dir)]
    for p in (label_dir / "current", label_dir):
        try:
            st = p.stat()
            key += [st.st_mtime, st.st_size]
        except OSError:
            key += [None, None]
    return tuple(key)


def find_freq_version(
    cohort_dir: Path, label: Optional[str] = None
) -> Optional[FreqVersion]:
    """The version to read for a cohort: ``label`` when it has one, else the
    newest-written label's; ``None`` without any. Cached on ``current``."""
    labels = find_freq_labels(cohort_dir)
    if not labels:
        return None
    chosen = label if label in labels else labels[0]
    label_dir = Path(cohort_dir) / "freq" / chosen
    key = _stat_key(label_dir)
    if key in _version_cache:
        return _version_cache[key]
    for old in [k for k in _version_cache if k[0] == key[0]]:
        del _version_cache[old]
    version: Optional[FreqVersion] = None
    d = _version_dir(label_dir)
    if d is not None:
        try:
            info = json.loads((d / "freq.json").read_text())
            version = FreqVersion(
                path=d,
                label=chosen,
                version=int(info.get("version") or d.name[1:]),
                info=info,
                families=_read_families(d / "manifest.tsv"),
            )
        except (OSError, ValueError):
            logger.warning("Cannot read %s/freq.json", d, exc_info=True)
    _version_cache[key] = version
    return version


def cohort_freq_version(cohort: Any) -> Optional[FreqVersion]:
    """A cohort's version: its params' ``freq_label``, else the newest label."""
    if cohort is None:
        return None
    params_file = getattr(cohort, "params_file", None)
    params = load_params(params_file) if params_file else {}
    label = params.get("freq_label")
    return find_freq_version(cohort.path, str(label) if label else None)


# ---------------------------------------------------------------------------
# AN arrays
# ---------------------------------------------------------------------------

_index_cache: Dict[str, Dict[str, Any]] = {}


def _index(version: FreqVersion) -> Dict[str, Any]:
    key = str(version.path)
    if key not in _index_cache:
        _index_cache[key] = json.loads((version.path / "an" / "index.json").read_text())
    return _index_cache[key]


@functools.lru_cache(maxsize=48)
def _frame(path: str, offset: int, size: int) -> np.ndarray:
    """One decompressed frame (2 MB): files of a version never change."""
    with open(path, "rb") as fh:
        fh.seek(offset)
        blob = fh.read(size)
    return np.frombuffer(zstandard.ZstdDecompressor().decompress(blob), dtype=np.uint16)


def an_at(
    version: FreqVersion,
    chrom: str,
    positions: Sequence[int],
    founders: bool = False,
    stratum: Optional[str] = None,
) -> Optional[np.ndarray]:
    """AN at 1-based positions of one chromosome (int64), in the total or one
    stratum, of all members or founders. ``None`` where the chromosome is not
    counted or the set is unknown; an empty set, or a position past the
    chromosome's frames, reads as 0. Only the frames touched are read."""
    entry = _index(version).get(chrom)
    if not isinstance(entry, dict):
        return None
    set_name = "founders" if founders else "all"
    name = set_name if stratum is None else f"{stratum}.{set_name}"
    frames = entry.get(name)
    if frames is None:
        return None
    pos0 = np.asarray(positions, dtype=np.int64) - 1
    out = np.zeros(len(pos0), dtype=np.int64)
    if not len(frames):
        return out
    path = str(version.path / "an" / f"{chrom}.{name}.u16.zst")
    frame = version.frame
    by_frame = pos0 // frame
    for f in np.unique(by_frame):
        if f < 0 or f >= len(frames):
            continue
        offset, size = frames[int(f)]
        part = _frame(path, int(offset), int(size))
        sel = np.nonzero(by_frame == f)[0]
        within = pos0[sel] - f * frame
        ok = within < len(part)
        out[sel[ok]] = part[within[ok]]
    return out


# ---------------------------------------------------------------------------
# Sites
# ---------------------------------------------------------------------------

Key = Tuple[str, int, str, str]


def parse_variant(variant: str) -> Optional[Key]:
    """``chr1:1000:A:C`` -> ``("chr1", 1000, "A", "C")``."""
    parts = str(variant).split(":")
    if len(parts) != 4:
        return None
    try:
        return parts[0], int(parts[1]), parts[2], parts[3]
    except ValueError:
        return None


def site_rows(
    version: FreqVersion, keys: Iterable[Key], columns: Optional[Sequence[str]] = None
) -> Dict[Key, Dict[str, Any]]:
    """The sites rows of these variants, those the cohort has an ALT at.

    Filtered per chromosome on its positions' range and the positions, so a
    scan reads only the row groups whose statistics hold them.
    """
    return _rows_at(version.path / "sites.parquet", keys, columns)


def _rows_at(
    path: Path, keys: Iterable[Key], columns: Optional[Sequence[str]] = None
) -> Dict[Key, Dict[str, Any]]:
    """The rows of a parquet sorted on :data:`KEYS` at these variants."""
    by_chrom: Dict[str, set] = {}
    for chrom, pos, _, _ in keys:
        by_chrom.setdefault(chrom, set()).add(pos)
    if not by_chrom:
        return {}
    lf = pl.scan_parquet(path)
    if columns is not None:
        lf = lf.select(list(dict.fromkeys([*KEYS, *columns])))
    parts = [
        lf.filter(
            (pl.col("chrom") == chrom)
            & pl.col("pos").is_between(min(ps), max(ps))
            & pl.col("pos").is_in(sorted(ps))
        )
        for chrom, ps in by_chrom.items()
    ]
    df = pl.concat(parts).collect()
    return {
        (r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in df.iter_rows(named=True)
    }


def _upper(value: Any) -> Any:
    return value.upper() if isinstance(value, str) else value


def _round(value: Any) -> Any:
    return round(value, 6) if isinstance(value, float) else value


def _platform_counts(
    row: Mapping[str, Any], strata: Iterable[str], prefix: str = ""
) -> Dict[str, Tuple[int, int]]:
    return {
        s: (row.get(f"{s}_{prefix}ac") or 0, row.get(f"{s}_{prefix}an") or 0)
        for s in strata
    }


def lookup_variants(
    version: FreqVersion, variants: Iterable[str]
) -> Dict[str, Dict[str, Any]]:
    """:data:`FREQ_COLUMNS` for each ``chrom:pos:ref:alt``.

    From the sites where the cohort has an ALT; elsewhere AC 0 and AN from the
    arrays, the group maximum's AF 0 where a named ancestry group has an AN.
    ``freq_plat_skew`` names the platform group of a skew (:func:`platform_skew`).
    """
    parsed = {
        v: k for v in dict.fromkeys(variants) if (k := parse_variant(v)) is not None
    }
    counted = set(version.chroms)
    plat = version.platform_strata
    columns = [*SITE_FIELDS.values(), *(f"{s}_{c}" for s in plat for c in ("ac", "an"))]
    sites = site_rows(version, [k for k in parsed.values() if k[0] in counted], columns)
    out: Dict[str, Dict[str, Any]] = {}
    missing: Dict[str, List[Tuple[str, int]]] = {}
    for v, key in parsed.items():
        if key[0] not in counted:
            out[v] = dict.fromkeys(FREQ_COLUMNS)
            continue
        site = sites.get(key)
        if site is None:
            missing.setdefault(key[0], []).append((v, key[1]))
            continue
        values = {col: _round(site.get(src)) for col, src in SITE_FIELDS.items()}
        values["freq_grpmax"] = _upper(values["freq_grpmax"])
        values["freq_f_grpmax"] = _upper(values["freq_f_grpmax"])
        skew = platform_skew(_platform_counts(site, plat))
        values["freq_plat_skew"] = stratum_label(skew.stratum) if skew else None
        out[v] = values
    for chrom, items in missing.items():
        positions = [p for _, p in items]
        an = {f: an_at(version, chrom, positions, founders=f) for f in (False, True)}
        groups = {
            f: [
                a
                for s in GRPMAX_STRATA
                if (a := an_at(version, chrom, positions, f, s)) is not None
            ]
            for f in (False, True)
        }
        for i, (v, _) in enumerate(items):
            values: Dict[str, Any] = dict.fromkeys(FREQ_COLUMNS)
            for f, prefix in ((False, "freq_"), (True, "freq_f_")):
                a = an[f]
                n = int(a[i]) if a is not None else None
                values[f"{prefix}ac"] = 0
                values[f"{prefix}an"] = n
                values[f"{prefix}af"] = 0.0 if n else None
                values[f"{prefix}n_families"] = 0
                values[f"{prefix}grpmax_af"] = (
                    0.0 if any(g[i] > 0 for g in groups[f]) else None
                )
            out[v] = values
    return out


def add_freq_columns(
    version: Optional[FreqVersion],
    rows: Iterable[Dict[str, Any]],
    key: str = "Variant",
) -> bool:
    """Set :data:`FREQ_COLUMNS` on each row from its ``chrom:pos:ref:alt``
    ``key`` (:func:`lookup_variants`); nulls on a row without one. Returns
    whether the columns were set: not without a version this app reads."""
    if version is None or not version.supported:
        return False
    rows = list(rows)
    values = lookup_variants(version, (r.get(key) or "" for r in rows))
    empty = dict.fromkeys(FREQ_COLUMNS)
    for row in rows:
        row.update(values.get(row.get(key) or "", empty))
    return True


# ---------------------------------------------------------------------------
# Platform skew (batch artefacts)
# ---------------------------------------------------------------------------


def _log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_greater(x: int, n: int, k: int, total: int) -> float:
    """One-sided Fisher exact p: at least ``x`` ALT alleles among the group's
    ``n``, with ``k`` ALT alleles among ``total`` (the hypergeometric tail)."""
    if total <= 0 or n <= 0:
        return 1.0
    lo, hi = max(x, k - (total - n), 0), min(k, n)
    if lo > hi:
        return 0.0 if x > hi else 1.0
    denom = _log_comb(total, n)
    p = sum(
        math.exp(_log_comb(k, i) + _log_comb(total - k, n - i) - denom)
        for i in range(lo, hi + 1)
    )
    return min(p, 1.0)


@dataclass(frozen=True)
class PlatformSkew:
    """A platform group whose AF stands far above the other platforms'."""

    stratum: str
    ac: int
    an: int
    other_ac: int
    other_an: int
    p: float

    @property
    def af(self) -> float:
        return self.ac / self.an

    @property
    def other_af(self) -> float:
        return self.other_ac / self.other_an if self.other_an else 0.0

    def describe(self) -> str:
        return (
            f"{stratum_label(self.stratum)}: AF {self.af:.4g} ({self.ac}/{self.an})"
            f" against {self.other_af:.4g} ({self.other_ac}/{self.other_an}) on the"
            f" other platforms, Fisher p = {self.p:.2g}"
        )


def platform_skew(
    counts: Mapping[str, Tuple[int, int]], config: Optional[Mapping[str, float]] = None
) -> Optional[PlatformSkew]:
    """The platform group flagged by the batch-artefact check, if any.

    ``counts``: stratum -> (AC, AN). A group is flagged when its AC is at least
    ``min_ac``, its AF at least ``min_ratio`` times the other labelled
    platforms' pooled AF, and the one-sided Fisher p under ``max_p``
    (``config/freq.yaml``). The smallest p wins.
    """
    cfg = {**SKEW, **(config or {})}
    min_ac = int(cfg.get("min_ac", 3))
    min_ratio = float(cfg.get("min_ratio", 10))
    max_p = float(cfg.get("max_p", 0.001))
    total_ac = sum(ac for ac, _ in counts.values())
    total_an = sum(an for _, an in counts.values())
    best: Optional[PlatformSkew] = None
    for stratum, (ac, an) in counts.items():
        other_ac, other_an = total_ac - ac, total_an - an
        if ac < min_ac or an <= 0 or other_an <= 0:
            continue
        if other_ac and ac / an < min_ratio * other_ac / other_an:
            continue
        p = fisher_greater(ac, an, total_ac, total_an)
        if p < max_p and (best is None or p < best.p):
            best = PlatformSkew(stratum, ac, an, other_ac, other_an, p)
    return best


# ---------------------------------------------------------------------------
# One variant's breakdown (variant dialog)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Counts:
    ac: Optional[int]
    an: Optional[int]
    af: Optional[float]
    n_hom: Optional[int]
    n_hemi: Optional[int]
    n_families: Optional[int]


@dataclass(frozen=True)
class StratumRow:
    """The total or one stratum: its genomes, and its counts of all members
    and of founders."""

    key: str
    label: str
    partition: str  # "total", "ancestry" or "platform"
    samples: int
    founders: int
    all: Counts
    fnd: Counts


@dataclass(frozen=True)
class Breakdown:
    version: FreqVersion
    #: Whether the cohort has an ALT at the variant (a sites row).
    found: bool
    rows: List[StratumRow]
    skew: Optional[PlatformSkew]
    #: The ALT-carrying founders' skew, for the same check on founders only.
    founder_skew: Optional[PlatformSkew] = None


def _counts(row: Mapping[str, Any], prefix: str) -> Counts:
    return Counts(
        row.get(f"{prefix}ac"),
        row.get(f"{prefix}an"),
        row.get(f"{prefix}af"),
        row.get(f"{prefix}n_hom"),
        row.get(f"{prefix}n_hemi"),
        row.get(f"{prefix}n_families"),
    )


def variant_breakdown(
    version: FreqVersion, chrom: str, pos: int, ref: str, alt: str
) -> Optional[Breakdown]:
    """The total and every stratum at one variant; ``None`` where the
    chromosome is not counted. Without a sites row, the counts are 0 and the
    ANs come from the arrays."""
    if chrom not in version.chroms:
        return None
    key = (chrom, int(pos), ref, alt)
    site = site_rows(version, [key]).get(key)
    if site is None:
        site = {}
        sets = [("", None)] + [(f"{s}_", s) for s in version.strata]
        for prefix, stratum in sets:
            for f, sub in ((False, ""), (True, "f_")):
                a = an_at(version, chrom, [int(pos)], founders=f, stratum=stratum)
                n = int(a[0]) if a is not None else None
                site.update(
                    {
                        f"{prefix}{sub}ac": 0,
                        f"{prefix}{sub}an": n,
                        f"{prefix}{sub}af": 0.0 if n else None,
                        f"{prefix}{sub}n_hom": 0,
                        f"{prefix}{sub}n_hemi": 0,
                        f"{prefix}{sub}n_families": 0,
                    }
                )
        found = False
    else:
        found = True
    strata_info = version.info.get("strata") or {}
    rows = [
        StratumRow(
            "total",
            "All genomes",
            "total",
            int(version.info.get("samples") or 0),
            int(version.info.get("founders") or 0),
            _counts(site, ""),
            _counts(site, "f_"),
        )
    ]
    for s in version.strata:
        n = strata_info.get(s) or {}
        rows.append(
            StratumRow(
                s,
                stratum_label(s),
                "ancestry" if s.startswith("anc_") else "platform",
                int(n.get("samples") or 0),
                int(n.get("founders") or 0),
                _counts(site, f"{s}_"),
                _counts(site, f"{s}_f_"),
            )
        )
    plat = version.platform_strata
    return Breakdown(
        version,
        found,
        rows,
        platform_skew(_platform_counts(site, plat)) if found else None,
        platform_skew(_platform_counts(site, plat, "f_")) if found else None,
    )


# ---------------------------------------------------------------------------
# Outside one family
# ---------------------------------------------------------------------------

#: chrX's PARs, 0-based half-open, as the step counts them (freq_tables).
PARS = [(10000, 2781479), (155701382, 156030895)]
#: The columns :func:`add_outside_columns` sets: the cohort less one family.
OUT_FIELDS = ("ac", "an", "af", "n_families", "f_ac", "f_an", "f_af", "f_n_families")
OUT_COLUMNS: List[str] = [f"freq_out_{c}" for c in OUT_FIELDS]
#: A share's columns read, in :class:`FamilyPart`'s order.
_PART_COLUMNS = ("ac", "n_hom", "n_hemi", "carrier", "an_fix")


@dataclass(frozen=True)
class Member:
    """A counted member, as ``manifest.tsv`` gives it."""

    sample: str
    mask: str
    mask_sha256: str
    px: int
    ppar: int
    founder: bool

    def ploidy(self, chrom: str, pos: int) -> int:
        """2 on the autosomes; on chrX ``px``, or ``ppar`` in the PARs (0 for
        a member of unknown sex: counted on the autosomes only)."""
        if chrom != "chrX":
            return 2
        return self.ppar if any(a <= pos - 1 < b for a, b in PARS) else self.px


@dataclass(frozen=True)
class FamilyEntry:
    family: str
    share: str
    share_sha256: str
    members: Tuple[Member, ...]


_manifest_cache: Dict[str, Dict[str, FamilyEntry]] = {}


def manifest(version: FreqVersion) -> Dict[str, FamilyEntry]:
    """``manifest.tsv`` by family: its share and its counted members."""
    key = str(version.path)
    if key not in _manifest_cache:
        rows: Dict[str, List[Dict[str, str]]] = {}
        with open(version.path / "manifest.tsv", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rows.setdefault(row["family"], []).append(row)
        _manifest_cache[key] = {
            fid: FamilyEntry(
                fid,
                rs[0]["share"],
                rs[0]["share_sha256"],
                tuple(
                    Member(
                        r["sample"],
                        r["mask"],
                        r["mask_sha256"],
                        int(r["px"]),
                        int(r["ppar"]),
                        r["founder"] == "1",
                    )
                    for r in rs
                ),
            )
            for fid, rs in rows.items()
        }
    return _manifest_cache[key]


_sha_cache: Dict[Tuple[str, float, int], str] = {}


def _sha256(path: Path) -> Optional[str]:
    """The file's SHA-256, cached on its stat; ``None`` when unreadable."""
    try:
        st = path.stat()
        key = (str(path), st.st_mtime, st.st_size)
        if key not in _sha_cache:
            digest = hashlib.sha256()
            with open(path, "rb") as fh:
                for block in iter(lambda: fh.read(1 << 20), b""):
                    digest.update(block)
            _sha_cache[key] = digest.hexdigest()
        return _sha_cache[key]
    except OSError:
        return None


@dataclass(frozen=True)
class FamilyPart:
    """A family's own part at one variant, of all members or of founders."""

    ac: int
    n_hom: int
    n_hemi: int
    carrier: int
    an_fix: int
    #: The alleles its members' masks give; ``None`` when a mask is unreadable.
    mask: Optional[int]

    def an(self, site_found: bool) -> Optional[int]:
        """Its part of the AN shown: the masks, less ``an_fix`` where AN comes
        from the sites (which subtract it), not from the arrays."""
        if self.mask is None:
            return None
        return self.mask - (self.an_fix if site_found else 0)


_NO_PART = FamilyPart(0, 0, 0, 0, 0, 0)


@dataclass(frozen=True)
class FamilyShare:
    """One family's part in a version, at the variants asked for.

    ``status``: ``ok``; ``not_counted`` (not in the manifest: nothing to
    subtract); ``no_share`` (its share is gone or changed: nothing outside
    it can be told); ``no_masks`` (a member's mask is gone or changed since
    the version: AC outside the family, but no AN).
    """

    family: str
    status: str
    samples: int = 0
    founders: int = 0
    #: (all members, founders) by variant
    parts: Dict[Key, Tuple[FamilyPart, FamilyPart]] = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status in ("ok", "not_counted", "no_masks")


def _covered(path: Path, chrom: str, positions: Sequence[int]) -> Optional[np.ndarray]:
    """Whether each 1-based position is in the bgzipped BED's intervals."""
    import pysam

    out = np.zeros(len(positions), dtype=bool)
    try:
        with pysam.TabixFile(str(path)) as tbx:
            if chrom not in tbx.contigs:
                return out
            for i, pos in enumerate(positions):
                out[i] = next(iter(tbx.fetch(chrom, pos - 1, pos)), None) is not None
    except (OSError, ValueError):
        return None
    return out


def _is_versions(version: FreqVersion, path: Path, sha256: str) -> bool:
    """Whether the file is the one the version counted: a file older than
    the version's ``freq.json`` is (masks and shares are rewritten, never
    edited in place); a newer one only if its checksum is the manifest's."""
    try:
        made = path.stat().st_mtime
        if made <= (version.path / "freq.json").stat().st_mtime:
            return True
    except OSError:
        return False
    return _sha256(path) == sha256


def _mask_alleles(
    version: FreqVersion,
    data_dir: Path,
    entry: FamilyEntry,
    chrom: str,
    positions: Sequence[int],
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """The alleles the members' masks give at the positions, of all members
    and of founders; ``None`` when a mask is gone or not the version's."""
    total = np.zeros(len(positions), dtype=np.int64)
    founders = np.zeros(len(positions), dtype=np.int64)
    for m in entry.members:
        path = get_sample_path(data_dir, m.sample) / "deepvariant" / m.mask
        if not _is_versions(version, path, m.mask_sha256):
            return None
        covered = _covered(path, chrom, positions)
        if covered is None:
            return None
        ploidy = np.array([m.ploidy(chrom, p) for p in positions], dtype=np.int64)
        alleles = covered * ploidy
        total += alleles
        if m.founder:
            founders += alleles
    return total, founders


def family_share(
    version: FreqVersion, data_dir: Path, family_id: str, keys: Iterable[Key]
) -> FamilyShare:
    """A family's part at these variants: from its share (AC, carriers,
    ``an_fix``) and its members' callable masks (AN). Both files are named by
    the version's manifest; one written after the version must have its
    checksum (:func:`_is_versions`)."""
    entry = manifest(version).get(family_id)
    if entry is None:
        return FamilyShare(family_id, "not_counted")
    samples = len(entry.members)
    founders = sum(m.founder for m in entry.members)
    share_path = get_family_path(data_dir, family_id) / "freq" / entry.share
    if not _is_versions(version, share_path, entry.share_sha256):
        logger.warning("The freq share %s is gone or changed", share_path)
        return FamilyShare(family_id, "no_share", samples, founders)
    counted = set(version.chroms)
    keys = [k for k in dict.fromkeys(keys) if k[0] in counted]
    columns = [f"{p}{c}" for p in ("", "f_") for c in _PART_COLUMNS]
    rows = _rows_at(share_path, keys, columns)
    status = "ok"
    by_chrom: Dict[str, List[Key]] = {}
    for k in keys:
        by_chrom.setdefault(k[0], []).append(k)
    parts: Dict[Key, Tuple[FamilyPart, FamilyPart]] = {}
    for chrom, ks in by_chrom.items():
        positions = sorted({k[1] for k in ks})
        masks = _mask_alleles(version, data_dir, entry, chrom, positions)
        if masks is None:
            status = "no_masks"
        at = {p: i for i, p in enumerate(positions)}
        for k in ks:
            row = rows.get(k) or {}
            parts[k] = tuple(  # type: ignore[assignment]
                FamilyPart(
                    *(int(row.get(f"{prefix}{c}") or 0) for c in _PART_COLUMNS),
                    mask=None if masks is None else int(masks[j][at[k[1]]]),
                )
                for j, prefix in enumerate(("", "f_"))
            )
    return FamilyShare(family_id, status, samples, founders, parts)


def _minus(total: Any, part: Any) -> Optional[int]:
    return None if total is None or part is None else int(total) - int(part)


def _af(ac: Optional[int], an: Optional[int]) -> Optional[float]:
    return round(ac / an, 6) if ac is not None and an else None


def outside_values(
    cohort: Mapping[str, Any], share: FamilyShare, key: Key
) -> Dict[str, Any]:
    """:data:`OUT_COLUMNS` from a row's :data:`FREQ_COLUMNS`: the cohort's
    numbers less the family's part."""
    out: Dict[str, Any] = dict.fromkeys(OUT_COLUMNS)
    if not share.usable:
        return out
    pair = share.parts.get(key, (_NO_PART, _NO_PART))
    if share.status == "not_counted":
        pair = (_NO_PART, _NO_PART)
    for prefix, part in zip(("", "f_"), pair):
        ac = cohort.get(f"freq_{prefix}ac")
        if ac is None:  # a chromosome the version does not count
            continue
        an = _minus(cohort.get(f"freq_{prefix}an"), part.an(site_found=ac > 0))
        out_ac = _minus(ac, part.ac)
        out[f"freq_out_{prefix}ac"] = out_ac
        out[f"freq_out_{prefix}an"] = an
        out[f"freq_out_{prefix}af"] = _af(out_ac, an)
        out[f"freq_out_{prefix}n_families"] = _minus(
            cohort.get(f"freq_{prefix}n_families"), part.carrier
        )
    return out


def add_outside_columns(
    version: Optional[FreqVersion],
    data_dir: Path,
    family_id: str,
    rows: Iterable[Dict[str, Any]],
    key: str = "Variant",
) -> Optional[FamilyShare]:
    """Set :data:`OUT_COLUMNS` on rows that have :data:`FREQ_COLUMNS`. Returns
    the family's share (its ``status`` tells what could be subtracted), or
    ``None`` without a version this app reads."""
    if version is None or not version.supported:
        return None
    rows = list(rows)
    keys = {r.get(key) or "": parse_variant(r.get(key) or "") for r in rows}
    share = family_share(
        version, data_dir, family_id, [k for k in keys.values() if k is not None]
    )
    for row in rows:
        k = keys[row.get(key) or ""]
        row.update(outside_values(row, share, k) if k else dict.fromkeys(OUT_COLUMNS))
    return share


def outside_row(
    breakdown: Breakdown, share: FamilyShare, key: Key
) -> Optional[StratumRow]:
    """The variant dialog's row of the cohort less the family, under its total."""
    if share.status not in ("ok", "no_masks"):
        return None
    total = breakdown.rows[0]
    pair = share.parts.get(key, (_NO_PART, _NO_PART))

    def counts(c: Counts, part: FamilyPart) -> Counts:
        ac = _minus(c.ac, part.ac)
        an = _minus(c.an, part.an(site_found=breakdown.found))
        return Counts(
            ac,
            an,
            _af(ac, an),
            _minus(c.n_hom, part.n_hom),
            _minus(c.n_hemi, part.n_hemi),
            _minus(c.n_families, part.carrier),
        )

    return StratumRow(
        "outside",
        f"Outside family {share.family}",
        "outside",
        total.samples - share.samples,
        total.founders - share.founders,
        counts(total.all, pair[0]),
        counts(total.fnd, pair[1]),
    )


def presets_with_freq(presets: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """The view presets with ``preset_replaces`` applied (a cohort with a version)."""
    out = []
    for p in presets:
        cols: List[str] = []
        for c in p.get("columns", []):
            for r in PRESET_REPLACES.get(c, [c]):
                if r not in cols:
                    cols.append(r)
        out.append({**p, "columns": cols})
    return out


def clear_freq_cache() -> None:
    """Forget the versions, indexes and frames read (tests)."""
    _version_cache.clear()
    _index_cache.clear()
    _manifest_cache.clear()
    _sha_cache.clear()
    _frame.cache_clear()
