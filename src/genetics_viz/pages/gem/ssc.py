"""SSC microarray data for the GEM page: families, CNV calls, genes, signal.

The Simons Simplex Collection arrays sit in one folder (``ssc_arrays_dir`` in
the app config), two tabix-indexed bedgraphs per individual:
``<FID><member>.{BAF,LRR}.bedgraph.gz``. The member is ``FA`` (father), ``MO``
(mother), ``P<n>`` (proband), ``S<n>`` (sibling), sometimes something else.
Each line is one probe, ``chrom pos pos value`` (start = end), chromosomes
without ``chr``. Coordinates are GRCh37: so are the CNV calls in
``0c_SSC_CNVs_byVariant.txt`` beside them, and the bundled gene table
(Ensembl 75 genes, ``genes_grch37.tsv.gz``).

Temporary: the whole GEM page lives in ``pages/gem/`` plus the config key, so
removing it is deleting this package and those few lines.
"""

from __future__ import annotations

import gzip
import math
import re
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import polars as pl

CNV_FILE = "0c_SSC_CNVs_byVariant.txt"
GENES_FILE = Path(__file__).with_name("genes_grch37.tsv.gz")


#: GRCh37 chromosome lengths (the arrays' and the calls' build).
CHROM_LENGTHS: Dict[str, int] = {
    "1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276,
    "5": 180915260, "6": 171115067, "7": 159138663, "8": 146364022,
    "9": 141213431, "10": 135534747, "11": 135006516, "12": 133851895,
    "13": 115169878, "14": 107349540, "15": 102531392, "16": 90354753,
    "17": 81195210, "18": 78077248, "19": 59128983, "20": 63025520,
    "21": 48129895, "22": 51304566, "X": 155270560, "Y": 59373566,
    "MT": 16569,
}  # fmt: skip

#: Narrowest window shown, and the context added around a gene or a call.
MIN_SPAN = 2_000
MIN_PAD = 100_000
#: Points drawn per track; more are thinned (every k-th probe).
MAX_POINTS = 6_000
#: LRR median line: about this many bins across the window.
MEDIAN_BINS = 500

_ROLE_PREFIX = {"P": "Proband", "S": "Sibling"}


def norm_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    return "MT" if c == "M" else c


# ---------------------------------------------------------------------------
# Families
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Member:
    fid: str
    code: str  # FA, MO, P1, S1, ...
    tracks: Tuple[str, ...]  # "LRR", "BAF" when present

    @property
    def iid(self) -> str:
        return f"{self.fid}{self.code}"

    @property
    def role(self) -> str:
        if self.code == "FA":
            return "Father"
        if self.code == "MO":
            return "Mother"
        m = re.fullmatch(r"([PS])(\d+)", self.code)
        if m:
            return f"{_ROLE_PREFIX[m.group(1)]} {m.group(2)}"
        return self.code

    @property
    def order(self) -> Tuple[int, int, str]:
        if self.code == "FA":
            return (0, 0, "")
        if self.code == "MO":
            return (1, 0, "")
        m = re.fullmatch(r"([PS])(\d+)", self.code)
        if m:
            return (2 if m.group(1) == "P" else 3, int(m.group(2)), "")
        return (4, 0, self.code)


#: Member codes looked for. Listing the folder (41,000 files) takes about a
#: minute over the share; checking these names takes about a second. The real
#: folder holds FA, MO, P1-P2 and S1-S5 only.
MEMBER_CODES = (
    "FA",
    "MO",
    *(f"P{i}" for i in range(1, 10)),
    *(f"S{i}" for i in range(1, 10)),
)

_FID_RE = re.compile(r"^\d{1,12}$")


def valid_fid(fid: str) -> bool:
    """An SSC family ID: digits only (it goes into a file name)."""
    return bool(_FID_RE.match(str(fid).strip()))


def family_members(root: Path, fid: str) -> List[Member]:
    """The family's members that have a bedgraph, father and mother first."""
    fid = str(fid).strip()
    if not valid_fid(fid):
        return []
    members = []
    for code in MEMBER_CODES:
        kinds = tuple(
            kind
            for kind in ("LRR", "BAF")
            if (root / f"{fid}{code}.{kind}.bedgraph.gz").is_file()
        )
        if kinds:
            members.append(Member(fid, code, kinds))
    return sorted(members, key=lambda m: m.order)


def track_path(root: Path, member: Member, track: str) -> Path:
    return root / f"{member.iid}.{track}.bedgraph.gz"


# ---------------------------------------------------------------------------
# CNV calls
# ---------------------------------------------------------------------------

_cnv_cache: Dict[Tuple[str, float, int], pl.DataFrame] = {}


def load_cnvs(root: Path) -> Optional[pl.DataFrame]:
    """The CNV calls beside the bedgraphs, or ``None`` when absent."""
    path = root / CNV_FILE
    try:
        st = path.stat()
    except OSError:
        return None
    key = (str(path), st.st_mtime, st.st_size)
    if key in _cnv_cache:
        return _cnv_cache[key]
    df = pl.read_csv(
        path,
        separator="\t",
        infer_schema_length=0,
        null_values=["NA", ""],
        quote_char=None,
    )
    for col in ("start", "stop", "size"):
        if col in df.columns:
            df = df.with_columns(pl.col(col).cast(pl.Int64, strict=False))
    if "freqCohort" in df.columns:
        df = df.with_columns(pl.col("freqCohort").cast(pl.Float64, strict=False))
    if "chromosome" in df.columns:
        df = df.with_columns(
            pl.col("chromosome").map_elements(norm_chrom, return_dtype=pl.Utf8)
        )
    _cnv_cache.clear()
    _cnv_cache[key] = df
    return df


_SEX = {"1": "M", "2": "F"}


def cnv_rows(df: pl.DataFrame) -> List[Dict[str, Any]]:
    """Table rows, one per call, with a stable ``id``."""
    rows = []
    for i, r in enumerate(df.iter_rows(named=True)):
        rows.append(
            {
                "id": i,
                "chrom": r.get("chromosome"),
                "start": r.get("start"),
                "stop": r.get("stop"),
                "size_kb": round(r["size"] / 1000, 1) if r.get("size") else None,
                "type": r.get("type"),
                "FID": r.get("FID"),
                "IID": r.get("IID"),
                "member": r.get("indiv_type"),
                "sex": _SEX.get(str(r.get("sex")), r.get("sex")),
                "inherited": r.get("inherited"),
                "gene": r.get("gene"),
                "SPARK": r.get("SPARK"),
                "pLI": r.get("pLI"),
                "freq": r.get("freqCohort"),
                "array": r.get("Microarray"),
            }
        )
    return rows


def family_calls(df: Optional[pl.DataFrame], fid: str) -> List[Dict[str, Any]]:
    if df is None or "FID" not in df.columns:
        return []
    return cnv_rows(df.filter(pl.col("FID") == str(fid)))


# ---------------------------------------------------------------------------
# Genes (GRCh37)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Gene:
    name: str
    gene_id: str
    chrom: str
    start: int
    end: int
    biotype: str


_genes: Optional[List[Gene]] = None
_by_name: Dict[str, List[Gene]] = {}
_genes_lock = threading.Lock()


def genes() -> List[Gene]:
    global _genes
    with _genes_lock:
        if _genes is None:
            loaded: List[Gene] = []
            with gzip.open(GENES_FILE, "rt") as fh:
                next(fh)
                for line in fh:
                    name, gid, chrom, start, end, biotype = line.rstrip("\n").split(
                        "\t"
                    )
                    g = Gene(name, gid, chrom, int(start), int(end), biotype)
                    loaded.append(g)
                    _by_name.setdefault(name.upper(), []).append(g)
                    _by_name.setdefault(gid.upper(), []).append(g)
            _genes = loaded
    return _genes


def find_gene(query: str) -> Optional[Gene]:
    """A gene by symbol or Ensembl ID; a protein-coding locus first."""
    genes()
    hits = _by_name.get(query.strip().upper(), [])
    if not hits:
        return None
    return sorted(hits, key=lambda g: (g.biotype != "protein_coding", g.start))[0]


def genes_in(chrom: str, start: int, end: int, coding_only: bool) -> List[Gene]:
    return [
        g
        for g in genes()
        if g.chrom == chrom
        and g.end >= start
        and g.start <= end
        and (not coding_only or g.biotype == "protein_coding")
    ]


# ---------------------------------------------------------------------------
# Regions
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Region:
    chrom: str
    start: int
    end: int

    @property
    def span(self) -> int:
        return self.end - self.start

    def text(self) -> str:
        return f"chr{self.chrom}:{self.start:,}-{self.end:,}"

    def query(self) -> str:
        """Compact form for the link."""
        return f"{self.chrom}:{self.start}-{self.end}"


def clamp(chrom: str, start: float, end: float) -> Region:
    """A window on ``chrom``, ``MIN_SPAN`` wide at least, moved inside it."""
    length = CHROM_LENGTHS.get(chrom, int(end))
    span = min(max(int(round(end - start)), MIN_SPAN), length - 1)
    s = max(1, min(int(round(start)), length - span))
    return Region(chrom, s, s + span)


def padded(chrom: str, start: int, end: int) -> Region:
    """A feature with context: half its size on each side, 100 kb at least."""
    pad = max((end - start) // 2, MIN_PAD)
    return clamp(chrom, start - pad, end + pad)


_RANGE_RE = re.compile(r"^(?:chr)?(\w+):([\d,]+)\s*[-–]\s*([\d,]+)$", re.IGNORECASE)
_POS_RE = re.compile(r"^(?:chr)?(\w+):([\d,]+)$", re.IGNORECASE)
_CHROM_RE = re.compile(r"^(?:chr)?(\w{1,2})$", re.IGNORECASE)


def parse_region(text: str) -> Tuple[Optional[Region], str]:
    """A region from a chromosome, ``chr:start-end``, ``chr:pos`` or a gene.

    Returns the region (or ``None``) and a note: the gene found, or why not.
    """
    q = (text or "").strip().replace(" ", "")
    if not q:
        return None, "Enter a chromosome, a region or a gene."
    m = _RANGE_RE.match(q)
    if m:
        chrom = norm_chrom(m[1])
        if chrom not in CHROM_LENGTHS:
            return None, f"Unknown chromosome: {m[1]}"
        a, b = int(m[2].replace(",", "")), int(m[3].replace(",", ""))
        a, b = min(a, b), max(a, b)
        return clamp(chrom, a, b), ""
    m = _POS_RE.match(q)
    if m:
        chrom = norm_chrom(m[1])
        if chrom not in CHROM_LENGTHS:
            return None, f"Unknown chromosome: {m[1]}"
        pos = int(m[2].replace(",", ""))
        return clamp(chrom, pos - MIN_PAD, pos + MIN_PAD), ""
    m = _CHROM_RE.match(q)
    if m and norm_chrom(m[1]) in CHROM_LENGTHS:
        chrom = norm_chrom(m[1])
        return Region(chrom, 1, CHROM_LENGTHS[chrom]), ""
    gene = find_gene(q)
    if gene:
        note = (
            f"{gene.name} ({gene.gene_id}): chr{gene.chrom}:{gene.start:,}-{gene.end:,}"
        )
        return padded(gene.chrom, gene.start, gene.end), note
    return None, f"No chromosome, region or GRCh37 gene matches “{text.strip()}”."


def zoom(region: Region, factor: float) -> Region:
    """Zoom about the centre: factor < 1 zooms in."""
    centre = (region.start + region.end) / 2
    half = region.span * factor / 2
    return clamp(region.chrom, centre - half, centre + half)


def shift(region: Region, fraction: float) -> Region:
    step = region.span * fraction
    return clamp(region.chrom, region.start + step, region.end + step)


def sub_region(region: Region, start_pct: float, end_pct: float) -> Region:
    """The part of ``region`` between two percentages (an ECharts zoom)."""
    a = region.start + region.span * max(0.0, start_pct) / 100
    b = region.start + region.span * min(100.0, end_pct) / 100
    return clamp(region.chrom, a, b)


# ---------------------------------------------------------------------------
# Signal
# ---------------------------------------------------------------------------


@dataclass
class Track:
    member: Member
    kind: str  # LRR or BAF
    positions: List[int]
    values: List[float]
    n_probes: int  # in the window, before thinning
    median: List[List[float]] = field(default_factory=list)  # LRR only
    error: str = ""


def read_probes(path: Path, region: Region) -> Tuple[List[int], List[float]]:
    import pysam

    positions: List[int] = []
    values: List[float] = []
    with pysam.TabixFile(str(path)) as tb:
        contigs = set(tb.contigs)
        chrom = region.chrom
        if chrom not in contigs:
            alt = f"chr{chrom}" if f"chr{chrom}" in contigs else None
            if chrom == "MT" and "M" in contigs:
                alt = "M"
            if alt is None:
                return positions, values
            chrom = alt
        # A probe line is ``pos pos`` (zero length): tabix reads it as half
        # open, so the window's last probe needs one more base.
        for line in tb.fetch(chrom, max(0, region.start - 1), region.end + 1):
            parts = line.split("\t")
            try:
                pos, v = int(parts[1]), float(parts[3])
            except (IndexError, ValueError):
                continue
            if math.isnan(v) or not region.start <= pos <= region.end:
                continue
            positions.append(pos)
            values.append(v)
    return positions, values


def thin(positions: List[int], values: List[float], limit: Optional[int] = None):
    limit = limit or MAX_POINTS
    if len(positions) <= limit:
        return positions, values
    k = math.ceil(len(positions) / limit)
    return positions[::k], values[::k]


def median_line(positions: List[int], values: List[float]) -> List[List[float]]:
    """Running median of consecutive probes: a deletion reads as a step."""
    n = len(positions)
    if n < 10:
        return []
    k = max(5, math.ceil(n / MEDIAN_BINS))
    out = []
    for i in range(0, n, k):
        chunk = sorted(values[i : i + k])
        pos = positions[i : i + k]
        if len(chunk) < 3:
            continue
        out.append([pos[len(pos) // 2], round(chunk[len(chunk) // 2], 4)])
    return out


def _load_track(root: Path, member: Member, kind: str, region: Region) -> Track:
    if kind not in member.tracks:
        return Track(member, kind, [], [], 0, error="no file")
    try:
        pos, val = read_probes(track_path(root, member, kind), region)
    except (OSError, ValueError) as exc:
        return Track(member, kind, [], [], 0, error=str(exc))
    median = median_line(pos, val) if kind == "LRR" else []
    tpos, tval = thin(pos, val)
    return Track(member, kind, tpos, tval, len(pos), median)


def load_tracks(root: Path, members: Sequence[Member], region: Region) -> List[Track]:
    """Each member's LRR and BAF in the window (blocking: run off-thread).

    The files are read in parallel: over the share, opening each index is
    most of the time.
    """
    jobs = [(m, kind) for m in members for kind in ("LRR", "BAF")]
    with ThreadPoolExecutor(max_workers=min(8, len(jobs) or 1)) as pool:
        return list(pool.map(lambda j: _load_track(root, j[0], j[1], region), jobs))


def clear_cache() -> None:
    _cnv_cache.clear()
