"""Mobile element insertions from the ghfc-ngs ``mei`` step: discovery, reading, filters.

The step calls Alu, L1 and SVA insertions with MEGAnE in every sample, then
writes one cohort table, ``cohorts/<NAME>/mei/megane/<NAME>.<label>.candidates.tsv.gz``
(``mei_label``): every PASS insertion of every sample, with what the pipeline
knows of the insertion itself (ghfc-ngs #122 to #127):

- frequencies: ``gnomad_af`` (gnomAD-SV), ``longread_af`` (HGSVC3 and the 1000
  Genomes ONT panel), ``internal_af`` (the cohort);
- the gene: ``gene`` (an Ensembl ID), ``transcript``, ``consequence`` (coding
  to intergenic), ``location``, ``splice_distance``; since ghfc-ngs #139 these
  follow the gene's MANE Select transcript, and ``worst_consequence`` is the
  most severe over every transcript;
- the element: ``subfamily``, ``subfamily_age``, ``me_strand``,
  ``orientation`` (to the transcript), ``element_span``, ``element_length``,
  ``full_length`` (an L1 reaching its 5' end), ``tsd_length`` (the target-site
  duplication) and ``polya`` (the poly-A tail), ghfc-ngs #137 and after;
- the call: ``gt``, ``cn_conf``, ``rescue``, ``filter``;
- ``transmission`` (a child's row of its family's table), ``masked``
  (centromeres, acrocentric arms) and ``known_pathogenic`` (ClinVar VCV IDs
  within 50 bp);
- ``sample_flag``: ``private_excess`` on every row of a sample whose library
  the cohort scoring found noisy (#133), with its counts in
  ``<NAME>.<label>.samples.tsv``;
- ``composite_score``, the pipeline's ranking without genes.

Every column writes ``.`` for a missing value. The gene tiers (GeneTrek) are
the app's: the pipeline keeps no gene list. An insertion is keyed
``<chrom>:<pos>:INS:<class>`` for validations and diagnostics
(:mod:`genetics_viz.utils.mei_curation`).
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

import polars as pl
import yaml

from .pipeline_params import load_params

logger = logging.getLogger(__name__)

_CONFIG_PATH = Path(__file__).parent.parent / "config" / "mei.yaml"

MEI_SUBDIR = Path("mei") / "megane"

COLUMNS = [
    "sample", "chrom", "pos", "mei_class", "subfamily", "subfamily_age", "gene",
    "transcript", "consequence", "location", "splice_distance",
    "worst_consequence", "me_strand", "orientation", "element_span", "element_length", "full_length", "tsd_length",
    "polya", "impact", "gnomad_af", "longread_af", "internal_af", "filter",
    "cn_conf", "rescue", "gt", "transmission", "masked", "known_pathogenic",
    "sample_flag", "composite_score",
]  # fmt: skip
INT_COLUMNS = {"pos", "splice_distance", "element_length", "tsd_length", "masked"}
FLOAT_COLUMNS = {"gnomad_af", "longread_af", "internal_af", "composite_score"}
#: Columns a table written before a ghfc-ngs release lacks are read as missing.
REQUIRED = ("sample", "chrom", "pos", "mei_class")


def _load_config() -> Dict[str, Any]:
    with open(_CONFIG_PATH) as fh:
        return yaml.safe_load(fh) or {}


MEI_CONFIG: Dict[str, Any] = _load_config()
CONSEQUENCES: List[str] = list(MEI_CONFIG.get("consequences", {}))
EXONIC: Set[str] = set(MEI_CONFIG.get("exonic", []))


def _info(section: str, code: Optional[str]) -> Dict[str, str]:
    cfg = (MEI_CONFIG.get(section) or {}).get(code or "", {})
    return {
        "label": cfg.get("label", (code or "").replace("_", " ") or "—"),
        "color": cfg.get("color", "#9e9e9e"),
        "meaning": cfg.get("meaning", ""),
    }


def class_info(code: Optional[str]) -> Dict[str, str]:
    return _info("classes", code)


def consequence_info(code: Optional[str]) -> Dict[str, str]:
    return _info("consequences", code)


def age_info(code: Optional[str]) -> Dict[str, str]:
    return _info("subfamily_ages", code)


def transmission_info(code: Optional[str]) -> Dict[str, str]:
    return _info("transmissions", code)


def sample_flag_info(code: Optional[str]) -> Dict[str, str]:
    return _info("sample_flags", code)


def codes(section: str) -> List[str]:
    return list(MEI_CONFIG.get(section) or {})


# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------


def cohort_mei_dir(cohort: Any) -> Path:
    return cohort.path / MEI_SUBDIR


def candidates_path(cohort: Any, label: str) -> Path:
    return cohort_mei_dir(cohort) / f"{cohort.name}.{label}.candidates.tsv.gz"


def samples_path(cohort: Any, label: str) -> Path:
    return cohort_mei_dir(cohort) / f"{cohort.name}.{label}.samples.tsv"


def read_noisy(path: Path) -> Dict[str, Dict[str, int]]:
    """The samples the cohort scoring flagged, with their call counts.

    ``{sample: {"pass_calls": n, "private_calls": n}}`` from the samples
    table; empty when it is missing (a table scored before ghfc-ngs #133) or
    unreadable.
    """
    out: Dict[str, Dict[str, int]] = {}
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return out
    if not lines:
        return out
    header = lines[0].split("\t")
    for line in lines[1:]:
        rec = dict(zip(header, line.split("\t")))
        if rec.get("private_excess") != "1" or not rec.get("sample"):
            continue
        try:
            out[rec["sample"]] = {
                "pass_calls": int(rec.get("pass_calls", "0")),
                "private_calls": int(rec.get("private_calls", "0")),
            }
        except ValueError:
            continue
    return out


def noisy_text(sample: str, counts: Optional[Dict[str, int]]) -> str:
    """One sentence on a flagged sample, for a banner."""
    if counts:
        return (
            f"{sample}: noisy library, {counts['private_calls']:,} of its"
            f" {counts['pass_calls']:,} insertions are found in no other genome"
            " of the cohort. Its rare and de novo insertions are not to be trusted."
        )
    return (
        f"{sample}: noisy library, far more private insertions than the cohort's"
        " others. Its rare and de novo insertions are not to be trusted."
    )


def find_labels(cohort: Any) -> List[str]:
    """Labels with a candidates table, the newest written first."""
    directory = cohort_mei_dir(cohort)
    if not directory.is_dir():
        return []
    pattern = re.compile(rf"^{re.escape(cohort.name)}\.(.+)\.candidates\.tsv\.gz$")
    found: List[Tuple[float, str]] = []
    try:
        for entry in directory.iterdir():
            m = pattern.match(entry.name)
            if m:
                found.append((entry.stat().st_mtime, m.group(1)))
    except OSError:
        return []
    found.sort(key=lambda t: (-t[0], t[1]))
    return [label for _, label in found]


def params_label(cohort: Any) -> Optional[str]:
    """The cohort params' ``mei_label``, if set."""
    params_file = getattr(cohort, "params_file", None) if cohort else None
    params = load_params(params_file) if params_file else {}
    label = params.get("mei_label")
    return str(label) if label else None


def pick_label(cohort: Any) -> Optional[str]:
    """The params' label when written, else the newest."""
    labels = find_labels(cohort)
    wanted = params_label(cohort)
    if wanted and wanted in labels:
        return wanted
    return labels[0] if labels else None


def probe_cohort_mei(cohort: Any) -> bool:
    return cohort is not None and bool(find_labels(cohort))


def family_cohorts(store: Any, family_id: str, cohort_name: str = "") -> List[Any]:
    """The cohorts whose MEI table can hold the family: the page's, else every
    cohort listing the family (the standalone family page)."""
    if cohort_name:
        cohort = store.get_cohort(cohort_name)
        return [cohort] if cohort is not None else []
    return [
        c
        for c in store.cohorts.values()
        if family_id in (getattr(c, "families", None) or {})
    ]


def family_cohort(store: Any, family_id: str, cohort_name: str = "") -> Optional[Any]:
    """The first of :func:`family_cohorts` with an MEI table."""
    for cohort in family_cohorts(store, family_id, cohort_name):
        if probe_cohort_mei(cohort):
            return cohort
    return None


def probe_family_mei(store: Any, family_id: str, cohort_name: str = "") -> bool:
    return family_cohort(store, family_id, cohort_name) is not None


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

#: Frames by path, the newest read last. A cohort of 729 genomes holds 1.1
#: million insertions, about 200 MB as a frame (1.9 GB as Python dicts).
_cache: Dict[str, Tuple[Tuple[str, float, int], pl.DataFrame]] = {}
#: Frames kept at most: one per cohort recently opened.
CACHE_SIZE = 3


def clear_mei_cache() -> None:
    _cache.clear()


def _stat_key(path: Path) -> Optional[Tuple[str, float, int]]:
    try:
        st = path.stat()
    except OSError:
        return None
    return (str(path), st.st_mtime, st.st_size)


def _empty_frame() -> pl.DataFrame:
    return pl.DataFrame(schema=_SCHEMA)


_SCHEMA: Dict[str, Any] = {
    c: pl.Int64 if c in INT_COLUMNS else pl.Float64 if c in FLOAT_COLUMNS else pl.String
    for c in COLUMNS
}


def read_frame(path: Path) -> pl.DataFrame:
    """The table as a typed frame: every column of :data:`COLUMNS` in order
    (missing ones null), integers and floats typed, ``.`` and empty cells null.
    Cached on the file's stat; blocking.

    Raises ``ValueError`` when a required column is missing.
    """
    key = _stat_key(path)
    if key is None:
        return _empty_frame()
    cached = _cache.get(key[0])
    if cached is not None and cached[0] == key:
        _cache[key[0]] = _cache.pop(key[0])  # the newest read last
        return cached[1]
    df = pl.read_csv(
        path,
        separator="\t",
        infer_schema=False,
        quote_char=None,
        null_values=[".", ""],
    )
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"{path.name} lacks {', '.join(missing)}")
    df = df.select(
        [
            pl.col(c).cast(_SCHEMA[c], strict=False)
            if c in df.columns
            else pl.lit(None, dtype=_SCHEMA[c]).alias(c)
            for c in COLUMNS
        ]
    )
    _cache.pop(key[0], None)
    _cache[key[0]] = (key, df)
    while len(_cache) > CACHE_SIZE:
        del _cache[next(iter(_cache))]
    return df


def read_candidates(path: Path) -> List[Dict[str, Any]]:
    """The table's rows as dicts, ``None`` for ``.``. For small tables and
    tests: a cohort's table goes through :func:`read_frame` and
    :func:`filter_frame`, and only the rows shown become dicts."""
    return read_frame(path).to_dicts()


def sample_rows(path: Path, samples: Iterable[str]) -> List[Dict[str, Any]]:
    """The rows of ``samples`` (a family's members), as dicts."""
    wanted = list(set(samples))
    return read_frame(path).filter(pl.col("sample").is_in(wanted)).to_dicts()


# ---------------------------------------------------------------------------
# Keys and links
# ---------------------------------------------------------------------------


def mei_key(chrom: Any, pos: Any, mei_class: Any) -> str:
    """``chr1:1000:INS:ALU``: the validation and diagnostic key."""
    return f"{chrom}:{pos}:INS:{mei_class}"


def parse_mei_key(key: str) -> Optional[Tuple[str, int, str]]:
    parts = (key or "").split(":")
    if len(parts) != 4 or parts[2] != "INS":
        return None
    try:
        return parts[0], int(parts[1]), parts[3]
    except ValueError:
        return None


def review_link(sample: str, chrom: str, pos: Any, mei_class: str) -> str:
    """A link's ``meiv`` value: ``S3:chr1:1000:ALU``."""
    return f"{sample}:{chrom}:{pos}:{mei_class}"


def review_link_for_key(sample: str, key: str) -> str:
    parsed = parse_mei_key(key)
    return review_link(sample, *parsed) if parsed else sample


def parse_review_link(value: Optional[str]) -> Optional[Tuple[str, str, int, str]]:
    """``("S3", "chr1", 1000, "ALU")`` for ``S3:chr1:1000:ALU``."""
    parts = (value or "").split(":")
    if len(parts) < 4:
        return None
    sample = ":".join(parts[:-3])
    try:
        pos = int(parts[-2])
    except ValueError:
        return None
    if not sample or not parts[-3] or not parts[-1]:
        return None
    return sample, parts[-3], pos, parts[-1]


# ---------------------------------------------------------------------------
# Display
# ---------------------------------------------------------------------------


def af_text(value: Optional[float]) -> str:
    if value is None:
        return ""
    if value == 0:
        return "0"
    return f"{value:.2%}" if value >= 0.001 else f"{value:.1e}"


def max_af(row: Dict[str, Any]) -> float:
    """The higher of the population frequencies, gnomAD-SV and the long-read
    catalogs (0 when none). The cohort's is apart: a singleton's is 1/n, above
    1% in any cohort under a hundred genomes."""
    return max(row.get("gnomad_af") or 0.0, row.get("longread_af") or 0.0)


def worse_elsewhere(row: Dict[str, Any]) -> List[Dict[str, str]]:
    """A badge of ``worst_consequence`` when another transcript has a more
    severe consequence than the one reported (ghfc-ngs #139), else none."""
    worst = row.get("worst_consequence")
    if not worst or worst == row.get("consequence"):
        return []
    info = consequence_info(worst)
    return [
        {
            "label": info["label"],
            "color": info["color"],
            "tooltip": f"{info['label']} on another transcript than the one"
            " reported (MANE Select when the insertion is on it)",
        }
    ]


def _badge(info: Dict[str, str]) -> List[Dict[str, str]]:
    return [
        {"label": info["label"], "color": info["color"], "tooltip": info["meaning"]}
    ]


def table_rows(
    rows: Iterable[Dict[str, Any]],
    family_of: Dict[str, str],
    relation_of: Optional[Dict[str, str]] = None,
) -> List[Dict[str, Any]]:
    """Rows for a table: the step's values plus keys, badges and texts.

    ``family_of`` maps a sample to its family (rows of samples in none keep
    ``FID`` empty); ``relation_of`` a sample to ``father``, ``mother`` or
    ``child``. Gene badges are the caller's (they need the user's scorer).
    """
    relation_of = relation_of or {}
    out = []
    for i, r in enumerate(rows):
        row = dict(r)
        key = mei_key(r["chrom"], r["pos"], r["mei_class"])
        row["id"] = i
        row["FID"] = family_of.get(r["sample"], "")
        row["relation"] = relation_of.get(r["sample"], "")
        row["_variant_key"] = key
        row["_key"] = f"{r['sample']}|{key}"
        row["locus"] = f"{r['chrom']}:{r['pos']}"
        row["_class_color"] = class_info(r["mei_class"])["color"]
        row["class"] = class_info(r["mei_class"])["label"]
        row["consequence_badges"] = (
            _badge(consequence_info(r["consequence"])) if r.get("consequence") else []
        )
        # Its own field: the table prints a cell's value when it has no badge
        row["other_transcript_badges"] = worse_elsewhere(r)
        row["other_transcript"] = (
            row["other_transcript_badges"][0]["label"]
            if row["other_transcript_badges"]
            else ""
        )
        row["subfamily_age_badges"] = (
            _badge(age_info(r["subfamily_age"])) if r.get("subfamily_age") else []
        )
        row["transmission_badges"] = (
            _badge(transmission_info(r["transmission"]))
            if r.get("transmission")
            else []
        )
        row["known_pathogenic_badges"] = [
            {
                "label": vcv,
                "color": "#b71c1c",
                "tooltip": "ClinVar pathogenic or likely pathogenic insertion within"
                " 50 bp: check the frequency, a common insertion nearby matches too",
                "href": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vcv.removeprefix('VCV').lstrip('0')}/",
            }
            for vcv in (r.get("known_pathogenic") or "").split(",")
            if vcv
        ]
        row["sample_flag_badges"] = (
            _badge(sample_flag_info(r["sample_flag"])) if r.get("sample_flag") else []
        )
        row["masked_text"] = "masked" if r.get("masked") == 1 else ""
        for col in ("gnomad_af", "longread_af", "internal_af"):
            row[f"{col}_text"] = af_text(r.get(col))
        row["max_af"] = max_af(r)
        row["_exonic"] = r.get("consequence") in EXONIC
        out.append(row)
    return out


def add_gene_badges(rows: Iterable[Dict[str, Any]], scorer: Any) -> None:
    """``gene_badges``, ``gene_symbol`` and ``gene_rank`` (higher is better)."""
    from .gene_scoring import gene_badge

    for row in rows:
        gene = row.get("gene")
        if not gene:
            row["gene_badges"] = []
            row["gene_symbol"] = ""
            row["gene_rank"] = 0
            continue
        symbol = scorer.resolve(gene) or gene
        badge = gene_badge(gene, scorer, label=symbol)
        if row.get("_exonic"):
            badge["borderColor"] = "black"
        row["gene_badges"] = [badge]
        row["gene_symbol"] = symbol
        row["gene_rank"] = badge["score"]


# ---------------------------------------------------------------------------
# Filters
# ---------------------------------------------------------------------------


@dataclass
class MeiFilters:
    """The table filters. An empty list keeps every value."""

    classes: List[str] = field(default_factory=list)
    consequences: List[str] = field(default_factory=list)
    ages: List[str] = field(default_factory=list)
    transmissions: List[str] = field(default_factory=list)
    #: Caps gnomAD-SV and the long-read catalogs alike.
    max_af: Optional[float] = None
    #: Caps the cohort's frequency.
    max_internal_af: Optional[float] = None
    #: Keeps intronic insertions at most this many bp from an exon; other
    #: consequences pass.
    max_splice_distance: Optional[int] = None
    #: Keeps insertions in genes with a gnomAD LOEUF at most this (GeneTrek's).
    max_loeuf: Optional[float] = None
    hide_masked: bool = False
    #: Leaves out the rows of samples the pipeline flagged (``sample_flag``).
    hide_noisy: bool = False
    #: Leaves out L1 insertions the pipeline found 5' truncated (``full_length``
    #: ``no``); other classes, and L1s it could not tell, pass.
    hide_truncated_l1: bool = False
    known_only: bool = False
    genesets: List[str] = field(default_factory=list)
    validations: List[str] = field(default_factory=list)

    _PRESET_FIELDS = (
        "classes", "consequences", "ages", "transmissions", "max_af",
        "max_internal_af", "max_splice_distance", "max_loeuf",
        "hide_masked", "hide_noisy", "hide_truncated_l1", "known_only",
    )  # fmt: skip

    @classmethod
    def preset(cls, name: str) -> "MeiFilters":
        cfg = (MEI_CONFIG.get("presets") or {}).get(name) or {}
        return cls(
            classes=list(cfg.get("classes") or []),
            consequences=list(cfg.get("consequences") or []),
            ages=list(cfg.get("ages") or []),
            transmissions=list(cfg.get("transmissions") or []),
            max_af=cfg.get("max_af"),
            max_internal_af=cfg.get("max_internal_af"),
            max_splice_distance=cfg.get("max_splice_distance"),
            max_loeuf=cfg.get("max_loeuf"),
            hide_masked=bool(cfg.get("hide_masked", False)),
            hide_noisy=bool(cfg.get("hide_noisy", False)),
            hide_truncated_l1=bool(cfg.get("hide_truncated_l1", False)),
            known_only=bool(cfg.get("known_only", False)),
        )

    def matches_preset(self, name: str) -> bool:
        other = MeiFilters.preset(name)
        return all(
            _same(getattr(self, a), getattr(other, a)) for a in self._PRESET_FIELDS
        )

    def apply_preset(self, name: str) -> None:
        other = MeiFilters.preset(name)
        for attr in self._PRESET_FIELDS:
            setattr(self, attr, getattr(other, attr))


def _same(a: Any, b: Any) -> bool:
    if isinstance(a, list) and isinstance(b, list):
        return sorted(a) == sorted(b)
    return a == b


def preset_names() -> List[str]:
    return list(MEI_CONFIG.get("presets") or {})


def default_preset() -> str:
    return str(MEI_CONFIG.get("default_preset") or "all")


#: Page-link keys, ``m`` for MEI.
_LINK_LISTS = {
    "mcls": "classes",
    "mcons": "consequences",
    "mage": "ages",
    "mtr": "transmissions",
    "mgs": "genesets",
    "mval": "validations",
}
LINK_KEYS = (
    "mpre",
    "maf",
    "miaf",
    "msd",
    "mloeuf",
    "mmask",
    "mnoisy",
    "mtrunc",
    "mknown",
    *_LINK_LISTS,
)


def filters_to_params(f: MeiFilters) -> Dict[str, Any]:
    """The link's values. A preset as it stands is written by its name."""
    for name in preset_names():
        if f.matches_preset(name):
            params: Dict[str, Any] = {"mpre": name}
            break
    else:
        params = {
            "mpre": "custom",
            "maf": "" if f.max_af is None else str(f.max_af),
            "miaf": "" if f.max_internal_af is None else str(f.max_internal_af),
            "msd": "" if f.max_splice_distance is None else str(f.max_splice_distance),
            "mloeuf": "" if f.max_loeuf is None else str(f.max_loeuf),
            "mmask": "1" if f.hide_masked else "0",
            "mnoisy": "1" if f.hide_noisy else "0",
            "mtrunc": "1" if f.hide_truncated_l1 else "0",
            "mknown": "1" if f.known_only else "0",
            "mcls": list(f.classes),
            "mcons": list(f.consequences),
            "mage": list(f.ages),
            "mtr": list(f.transmissions),
        }
    params["mgs"] = list(f.genesets)
    params["mval"] = list(f.validations)
    return params


def filters_from_params(
    get: Callable[[str], Optional[str]], get_list: Callable[[str], Optional[List[str]]]
) -> MeiFilters:
    name = get("mpre") or default_preset()
    if name != "custom":
        f = MeiFilters.preset(name if name in preset_names() else default_preset())
    else:
        f = MeiFilters()
        for key, attr, kind in (
            ("maf", "max_af", float),
            ("miaf", "max_internal_af", float),
            ("msd", "max_splice_distance", int),
            ("mloeuf", "max_loeuf", float),
        ):
            try:
                setattr(f, attr, kind(get(key)) if get(key) else None)
            except ValueError:
                setattr(f, attr, None)
        f.hide_masked = get("mmask") == "1"
        f.hide_noisy = get("mnoisy") == "1"
        f.hide_truncated_l1 = get("mtrunc") == "1"
        f.known_only = get("mknown") == "1"
        for key, attr in _LINK_LISTS.items():
            if attr not in ("genesets", "validations"):
                setattr(f, attr, list(get_list(key) or []))
    f.genesets = list(get_list("mgs") or [])
    f.validations = list(get_list("mval") or [])
    return f


def apply_filters(
    rows: Iterable[Dict[str, Any]],
    f: MeiFilters,
    samples: Optional[Set[str]] = None,
    gene_symbols: Optional[Set[str]] = None,
    resolve: Optional[Callable[[str], Optional[str]]] = None,
    loeuf_of: Optional[Callable[[str], Optional[float]]] = None,
) -> List[Dict[str, Any]]:
    """The rows the filters keep. ``samples`` limits to those members;
    ``gene_symbols`` to insertions in those genes, by their GeneTrek symbol:
    the row's ``gene_symbol``, else ``resolve`` of its Ensembl ID.
    ``loeuf_of`` gives a gene's LOEUF for ``max_loeuf``; without it, or for
    a gene GeneTrek has no LOEUF for, the row is left out."""
    out = []
    for r in rows:
        if samples is not None and r.get("sample") not in samples:
            continue
        if f.classes and r.get("mei_class") not in f.classes:
            continue
        if f.consequences and r.get("consequence") not in f.consequences:
            continue
        if f.ages and r.get("subfamily_age") not in f.ages:
            continue
        if f.transmissions and r.get("transmission") not in f.transmissions:
            continue
        if f.max_af is not None and max_af(r) >= f.max_af:
            continue
        if (
            f.max_internal_af is not None
            and (r.get("internal_af") or 0.0) > f.max_internal_af
        ):
            continue
        if f.max_splice_distance is not None and r.get("consequence") == "intron":
            distance = r.get("splice_distance")
            if distance is None or distance > f.max_splice_distance:
                continue
        if f.max_loeuf is not None:
            gene = r.get("gene")
            value = loeuf_of(gene) if loeuf_of and gene else None
            if value is None or value > f.max_loeuf:
                continue
        if f.hide_masked and r.get("masked") == 1:
            continue
        if f.hide_noisy and r.get("sample_flag"):
            continue
        if (
            f.hide_truncated_l1
            and r.get("mei_class") == "LINE1"
            and r.get("full_length") == "no"
        ):
            continue
        if f.known_only and not r.get("known_pathogenic"):
            continue
        if gene_symbols is not None and _symbol(r, resolve) not in gene_symbols:
            continue
        out.append(r)
    return out


def _symbol(
    row: Dict[str, Any], resolve: Optional[Callable[[str], Optional[str]]]
) -> str:
    if row.get("gene_symbol"):
        return row["gene_symbol"]
    gene = row.get("gene") or ""
    return (resolve(gene) if resolve and gene else None) or gene


def sort_key(row: Dict[str, Any]) -> Tuple:
    """Known pathogenic site first, then the gene's tier, the consequence,
    rarity and the pipeline's score."""
    return _priority(row, row.get("gene_rank") or 0)


def _priority(row: Dict[str, Any], gene_rank: int) -> Tuple:
    cons = row.get("consequence")
    return (
        0 if row.get("known_pathogenic") else 1,
        -gene_rank,
        CONSEQUENCES.index(cons) if cons in CONSEQUENCES else len(CONSEQUENCES),
        max_af(row),
        -(row.get("composite_score") or 0.0),
    )


def top_rows(
    rows: List[Dict[str, Any]],
    limit: int,
    gene_rank: Callable[[str], int],
    resolve: Optional[Callable[[str], Optional[str]]] = None,
) -> List[Dict[str, Any]]:
    """The first ``limit`` rows in the table's own order (:func:`sort_key`),
    ``gene_rank`` taking a GeneTrek symbol. A cap by the pipeline's score
    alone drops insertions in tier-1 genes it scores low, intronic ones most."""
    if len(rows) <= limit:
        return list(rows)
    ranks: Dict[str, int] = {}

    def rank(row: Dict[str, Any]) -> int:
        symbol = _symbol(row, resolve)
        if not symbol:
            return 0
        if symbol not in ranks:
            ranks[symbol] = gene_rank(symbol)
        return ranks[symbol]

    return sorted(rows, key=lambda r: _priority(r, rank(r)))[:limit]


def recurrent_genes(
    rows: Iterable[Dict[str, Any]], family_of: Dict[str, str]
) -> List[Dict[str, Any]]:
    """Genes hit in two or more families, most families first. Gene badges
    are the caller's."""
    by_gene: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        gene = r.get("gene")
        fid = family_of.get(r.get("sample") or "")
        if not gene or not fid:
            continue
        g = by_gene.setdefault(
            gene,
            {"families": set(), "samples": set(), "consequences": set(), "n": 0},
        )
        g["families"].add(fid)
        g["samples"].add(r["sample"])
        if r.get("consequence"):
            g["consequences"].add(r["consequence"])
        g["n"] += 1
    out = []
    for gene, g in by_gene.items():
        if len(g["families"]) < 2:
            continue
        cons = sorted(
            g["consequences"],
            key=lambda c: CONSEQUENCES.index(c) if c in CONSEQUENCES else 99,
        )
        out.append(
            {
                "gene": gene,
                "n_families": len(g["families"]),
                "n_samples": len(g["samples"]),
                "n_insertions": g["n"],
                "families": ", ".join(sorted(g["families"])),
                "consequences": ", ".join(consequence_info(c)["label"] for c in cons),
            }
        )
    out.sort(key=lambda g: (-g["n_families"], -g["n_samples"], g["gene"]))
    return out


# ---------------------------------------------------------------------------
# A cohort's table: the same filters, order and genes on the frame
# ---------------------------------------------------------------------------

_MAX_AF = pl.max_horizontal(
    pl.col("gnomad_af").fill_null(0.0), pl.col("longread_af").fill_null(0.0)
)


def _row_filters(f: MeiFilters, samples: Optional[Set[str]]) -> List[pl.Expr]:
    """:func:`apply_filters`' tests that need no gene lookup, as expressions.
    A null fails an ``is_in`` or a comparison, as ``None`` does there."""
    exprs: List[pl.Expr] = []
    if samples is not None:
        exprs.append(pl.col("sample").is_in(list(samples)))
    for attr, column in (
        ("classes", "mei_class"),
        ("consequences", "consequence"),
        ("ages", "subfamily_age"),
        ("transmissions", "transmission"),
    ):
        values = getattr(f, attr)
        if values:
            exprs.append(pl.col(column).is_in(list(values)))
    if f.max_af is not None:
        exprs.append(_MAX_AF < f.max_af)
    if f.max_internal_af is not None:
        exprs.append(pl.col("internal_af").fill_null(0.0) <= f.max_internal_af)
    if f.max_splice_distance is not None:
        exprs.append(
            (pl.col("consequence").fill_null("") != "intron")
            | (pl.col("splice_distance") <= f.max_splice_distance).fill_null(False)
        )
    if f.hide_masked:
        exprs.append(pl.col("masked").fill_null(0) != 1)
    if f.hide_noisy:
        exprs.append(pl.col("sample_flag").is_null())
    if f.hide_truncated_l1:
        exprs.append(
            ~(
                (pl.col("mei_class").fill_null("") == "LINE1")
                & (pl.col("full_length").fill_null("") == "no")
            )
        )
    if f.known_only:
        exprs.append(pl.col("known_pathogenic").is_not_null())
    return exprs


def filter_frame(
    df: pl.DataFrame,
    f: MeiFilters,
    samples: Optional[Set[str]] = None,
    gene_symbols: Optional[Set[str]] = None,
    resolve: Optional[Callable[[str], Optional[str]]] = None,
    loeuf_of: Optional[Callable[[str], Optional[float]]] = None,
) -> pl.DataFrame:
    """:func:`apply_filters` on a frame (:func:`read_frame`), same rules.

    The gene tests (``max_loeuf``, ``gene_symbols``) look each distinct gene
    up once, after the other filters, instead of once per row."""
    exprs = _row_filters(f, samples)
    if exprs:
        df = df.filter(pl.all_horizontal(exprs))
    if f.max_loeuf is not None or gene_symbols is not None:
        genes = [g for g in df.get_column("gene").unique().to_list() if g]
        if f.max_loeuf is not None:
            values = {g: loeuf_of(g) if loeuf_of else None for g in genes}
            genes = [
                g for g in genes if values[g] is not None and values[g] <= f.max_loeuf
            ]
        if gene_symbols is not None:
            genes = [
                g
                for g in genes
                if ((resolve(g) if resolve else None) or g) in gene_symbols
            ]
        df = df.filter(pl.col("gene").is_in(genes))
    return df


def top_frame(
    df: pl.DataFrame,
    limit: int,
    gene_rank: Callable[[str], int],
    resolve: Optional[Callable[[str], Optional[str]]] = None,
) -> List[Dict[str, Any]]:
    """:func:`top_rows` on a frame: the first ``limit`` rows in the table's
    order, as dicts. Each gene is ranked once."""
    if df.height <= limit:
        return df.to_dicts()
    genes = [g for g in df.get_column("gene").unique().to_list() if g]
    ranks = {}
    for g in genes:
        symbol = (resolve(g) if resolve else None) or g
        ranks[g] = gene_rank(symbol) if symbol else 0
    order = {c: i for i, c in enumerate(CONSEQUENCES)}
    keyed = df.with_columns(
        pl.col("known_pathogenic").is_null().cast(pl.Int8).alias("_known"),
        (-pl.col("gene").replace_strict(ranks, default=0, return_dtype=pl.Int64)).alias(
            "_rank"
        ),
        pl.col("consequence")
        .replace_strict(order, default=len(CONSEQUENCES), return_dtype=pl.Int64)
        .alias("_cons"),
        _MAX_AF.alias("_af"),
        (-pl.col("composite_score").fill_null(0.0)).alias("_score"),
    )
    keys = ["_known", "_rank", "_cons", "_af", "_score"]
    return keyed.sort(keys, maintain_order=True).head(limit).drop(keys).to_dicts()


def recurrent_genes_frame(
    df: pl.DataFrame, family_of: Dict[str, str]
) -> List[Dict[str, Any]]:
    """:func:`recurrent_genes` on a frame."""
    if df.height == 0:
        return []
    grouped = (
        df.filter(pl.col("gene").is_not_null())
        .with_columns(
            pl.col("sample")
            .replace_strict(family_of, default=None, return_dtype=pl.String)
            .alias("_fid")
        )
        .filter(pl.col("_fid").is_not_null() & (pl.col("_fid") != ""))
        .group_by("gene")
        .agg(
            pl.col("_fid").unique().alias("families"),
            pl.col("sample").n_unique().alias("n_samples"),
            pl.col("consequence").drop_nulls().unique().alias("consequences"),
            pl.len().alias("n"),
        )
        .filter(pl.col("families").list.len() >= 2)
    )
    out = []
    for g in grouped.to_dicts():
        cons = sorted(
            g["consequences"],
            key=lambda c: CONSEQUENCES.index(c) if c in CONSEQUENCES else 99,
        )
        out.append(
            {
                "gene": g["gene"],
                "n_families": len(g["families"]),
                "n_samples": g["n_samples"],
                "n_insertions": g["n"],
                "families": ", ".join(sorted(g["families"])),
                "consequences": ", ".join(consequence_info(c)["label"] for c in cons),
            }
        )
    out.sort(key=lambda g: (-g["n_families"], -g["n_samples"], g["gene"]))
    return out


def export_columns() -> List[str]:
    """The step's columns, then the app's, for a download."""
    return [
        "FID", "relation", *COLUMNS[:7], "gene_symbol", *COLUMNS[7:],
        "Validation", "Diagnostic",
    ]  # fmt: skip
