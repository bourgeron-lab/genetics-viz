"""Evidence columns of the ghfc-ngs ``mito`` step's annotation bundle.

With the project parameter ``mito_annotation`` set (ghfc-ngs#117), the step
appends the bundle's columns after its own to the family ``transmission.tsv``
and the cohort ``sites.tsv``: the coding consequence, gnomAD v3.1 and HelixMTdb
frequencies, MITOMAP and ClinVar records, and the APOGEE 2, MitoTIP,
PON-mt-tRNA and MLC scores. They are read by name (:data:`ANNOTATION_COLUMNS`)
and are absent when no bundle is set; a later bundle may add columns
(``hmtvar_score``), which are kept as read.

The step writes evidence only, no derived flag (decided 2026-12-09). The
"listed" test (MITOMAP ``Cfrm``, or ClinVar P/LP with 2 stars or more, the
GREGoR list) and the predictor cut-offs (GREGoR's: APOGEE 2 > 0.5 or HmtVar
≥ 0.35 for a missense, MitoTIP > 12.66, MLC ≥ 0.75) are computed here, as
filters a curator sees and can change. Nothing is worded as a classification:
no ACMG class, no pathogenic or reportable verdict (no return-of-findings
policy), and none of it goes into the family report.
"""

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple
from urllib.parse import quote

import yaml

_CONFIG_PATH = Path(__file__).parent.parent / "config" / "mito.yaml"

#: The bundle's columns, as ghfc-ngs#117 appends them.
ANNOTATION_COLUMNS = [
    "consequence", "codon_change", "aa_change", "gnomad_an", "gnomad_ac_hom",
    "gnomad_af_hom", "gnomad_ac_het", "gnomad_af_het", "gnomad_max_hl",
    "gnomad_filters", "helix_ac_hom", "helix_af_hom", "helix_ac_het",
    "helix_af_het", "helix_max_arf", "mitomap_genbank_af", "mitomap_status",
    "mitomap_disease", "mitomap_homoplasmy", "mitomap_heteroplasmy",
    "clinvar_id", "clinvar_sig", "clinvar_stars", "clinvar_disease",
    "apogee2_score", "apogee2_class", "mitotip_score", "mitotip_quartile",
    "pon_mt_trna_prediction", "pon_mt_trna_probability", "mlc_score",
    "mlc_mod", "phylotree_marker",
]  # fmt: skip
#: A later bundle's HmtVar score; its cut-off applies only when present.
HMTVAR_COLUMN = "hmtvar_score"
#: Read as strings and parsed here: MITOMAP fields join several records with
#: `` ; ``, and a numeric column typed from its first rows could fail later.
STRING_COLUMNS = set(ANNOTATION_COLUMNS) | {HMTVAR_COLUMN}

#: The column whose presence says the table is annotated.
_MARKER = "consequence"
#: ClinVar significances the "listed" test counts.
_CLINVAR_LISTED = {"pathogenic", "likely_pathogenic"}


def _load_cutoffs() -> Dict[str, float]:
    with open(_CONFIG_PATH, "r") as f:
        cfg = yaml.safe_load(f) or {}
    return {k: float(v) for k, v in (cfg.get("evidence_cutoffs") or {}).items()}


#: The default cut-offs, from ``config/mito.yaml``.
DEFAULT_CUTOFFS: Dict[str, float] = _load_cutoffs()


def has_annotation(rows: Iterable[Dict[str, Any]]) -> bool:
    """Whether the table carries the bundle's columns (a row has ``consequence``)."""
    return any(_MARKER in r for r in rows)


def has_hmtvar(rows: Iterable[Dict[str, Any]]) -> bool:
    return any(HMTVAR_COLUMN in r for r in rows)


def _text(value: Any) -> str:
    """A cell as text; ``.`` and null are empty."""
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text == "." else text


def _numbers(value: Any) -> List[float]:
    """Every number of a cell (several records may be joined)."""
    out = []
    for part in re.split(r"\s*[;,|]\s*", _text(value)):
        try:
            number = float(part)
        except ValueError:
            continue
        if number == number:
            out.append(number)
    return out


def _max(value: Any) -> Optional[float]:
    numbers = _numbers(value)
    return max(numbers) if numbers else None


def is_listed(row: Dict[str, Any]) -> bool:
    """MITOMAP ``Cfrm``, or ClinVar P/LP with 2 stars or more (GREGoR's list)."""
    if "Cfrm" in _text(row.get("mitomap_status")):
        return True
    terms = {
        t.strip().lower()
        for t in re.split(r"[/|;,]", _text(row.get("clinvar_sig")))
        if t.strip()
    }
    return bool(terms & _CLINVAR_LISTED) and (_max(row.get("clinvar_stars")) or 0) >= 2


def is_missense(row: Dict[str, Any]) -> bool:
    return "missense" in _text(row.get("consequence"))


def gnomad_af(row: Dict[str, Any]) -> Optional[float]:
    """The larger of gnomAD's homoplasmic and heteroplasmic AF; ``None`` if absent."""
    values = [
        v
        for v in (_max(row.get("gnomad_af_hom")), _max(row.get("gnomad_af_het")))
        if v is not None
    ]
    return max(values) if values else None


def predictors_above(
    row: Dict[str, Any], cutoffs: Optional[Dict[str, float]] = None
) -> List[str]:
    """The predictors past their cut-off, worded (``APOGEE 2 0.62 > 0.5``)."""
    c = {**DEFAULT_CUTOFFS, **(cutoffs or {})}
    out = []
    if is_missense(row):
        apogee = _max(row.get("apogee2_score"))
        if apogee is not None and apogee > c["apogee2"]:
            out.append(f"APOGEE 2 {apogee:g} > {c['apogee2']:g}")
        hmtvar = _max(row.get(HMTVAR_COLUMN))
        if hmtvar is not None and hmtvar >= c["hmtvar"]:
            out.append(f"HmtVar {hmtvar:g} ≥ {c['hmtvar']:g}")
    mitotip = _max(row.get("mitotip_score"))
    if mitotip is not None and mitotip > c["mitotip"]:
        out.append(f"MitoTIP {mitotip:g} > {c['mitotip']:g}")
    mlc = _max(row.get("mlc_score"))
    if mlc is not None and mlc >= c["mlc"]:
        out.append(f"MLC {mlc:g} ≥ {c['mlc']:g}")
    return out


# ---------------------------------------------------------------------------
# Links
# ---------------------------------------------------------------------------


def clinvar_ids(row: Dict[str, Any]) -> List[str]:
    return [p for p in re.split(r"[^0-9]+", _text(row.get("clinvar_id"))) if p]


def links(pos: Any, ref: Any, alt: Any, row: Dict[str, Any]) -> List[Dict[str, str]]:
    """MITOMAP (the position), ClinVar (each ``clinvar_id``) and gnomAD (the variant)."""
    out = [
        {
            "label": "MITOMAP",
            "href": f"https://www.mitomap.org/cgi-bin/search_allele?starting={pos}"
            f"&ending={pos}",
        }
    ]
    for cid in clinvar_ids(row):
        out.append(
            {
                "label": "ClinVar" if len(clinvar_ids(row)) == 1 else f"ClinVar {cid}",
                "href": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{cid}/",
            }
        )
    variant = quote(f"M-{pos}-{ref}-{alt}", safe="-")
    out.append(
        {
            "label": "gnomAD",
            "href": f"https://gnomad.broadinstitute.org/variant/{variant}"
            "?dataset=gnomad_r3",
        }
    )
    return out


def link_badges(links_: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """The links as ``gene_badge`` badges (open in a new tab)."""
    return [
        {**link, "color": "#eceff1", "textColor": "#1565c0", "tooltip": link["href"]}
        for link in links_
    ]


# ---------------------------------------------------------------------------
# Table fields
# ---------------------------------------------------------------------------


def _af(value: Any) -> str:
    number = _max(value)
    if number is None:
        return ""
    if number == 0:
        return "0"
    return f"{number:.2e}" if number < 0.001 else f"{number:.4f}".rstrip("0")


def _score(value: Any) -> str:
    numbers = _numbers(value)
    return " ; ".join(f"{n:g}" for n in numbers) if numbers else _text(value)


def _consequence(value: Any) -> str:
    """``missense_variant,synonymous_variant`` -> ``missense, synonymous``."""
    parts = [p.strip() for p in _text(value).split(",") if p.strip()]
    return ", ".join(
        p.replace("_variant", "").replace("_", " ") for p in dict.fromkeys(parts)
    )


def _stars(value: Any) -> str:
    stars = _max(value)
    return "★" * int(stars) if stars else ""


def evidence_fields(row: Dict[str, Any]) -> Dict[str, Any]:
    """The table fields of a raw row's evidence; ``{}`` when it has none.

    ``_listed``, ``_gnomad_af``, ``_raw`` keep what the filters need, so a
    change of cut-off filters the built rows again without reading anything.
    """
    if _MARKER not in row:
        return {}
    clinvar = _text(row.get("clinvar_sig")).replace("_", " ")
    stars = _stars(row.get("clinvar_stars"))
    apogee = _score(row.get("apogee2_score"))
    apogee_class = _text(row.get("apogee2_class"))
    mitotip = _score(row.get("mitotip_score"))
    quartile = _text(row.get("mitotip_quartile"))
    pos, ref, alt = row.get("pos"), row.get("ref"), row.get("alt")
    found = links(pos, ref, alt, row)
    fields: Dict[str, Any] = {
        "consequence": _consequence(row.get("consequence")),
        "aa_change": _text(row.get("aa_change")),
        "gnomad_hom": _af(row.get("gnomad_af_hom")),
        "_gnomad_hom": _max(row.get("gnomad_af_hom")),
        "gnomad_het": _af(row.get("gnomad_af_het")),
        "_gnomad_het": _max(row.get("gnomad_af_het")),
        "helix_hom": _af(row.get("helix_af_hom")),
        "_helix_hom": _max(row.get("helix_af_hom")),
        "helix_het": _af(row.get("helix_af_het")),
        "_helix_het": _max(row.get("helix_af_het")),
        "mitomap_status": _text(row.get("mitomap_status")),
        "mitomap_disease": _text(row.get("mitomap_disease")),
        "clinvar": f"{clinvar} {stars}".strip(),
        "clinvar_disease": _text(row.get("clinvar_disease")),
        "apogee2": f"{apogee} ({apogee_class})" if apogee and apogee_class else apogee,
        "_apogee2": _max(row.get("apogee2_score")),
        "mitotip": f"{mitotip} ({quartile})" if mitotip and quartile else mitotip,
        "_mitotip": _max(row.get("mitotip_score")),
        "mlc": _score(row.get("mlc_score")),
        "_mlc": _max(row.get("mlc_score")),
        "phylotree_marker": _text(row.get("phylotree_marker")),
        "links": " ".join(link["label"] for link in found),
        "links_badges": link_badges(found),
        "_links": found,
        "_listed": is_listed(row),
        "_gnomad_af": gnomad_af(row),
        # The raw values the predictor filter reads.
        "_evidence": {
            k: row.get(k)
            for k in (
                "consequence",
                "apogee2_score",
                HMTVAR_COLUMN,
                "mitotip_score",
                "mlc_score",
            )
            if k in row
        },  # fmt: skip
    }
    if HMTVAR_COLUMN in row:
        fields["hmtvar"] = _score(row.get(HMTVAR_COLUMN))
        fields["_hmtvar"] = _max(row.get(HMTVAR_COLUMN))
    return fields


#: The evidence columns of the MT tables (group "Evidence"); ``hmtvar`` only
#: when a bundle writes it.
def evidence_columns(hmtvar: bool = False) -> List[Dict[str, Any]]:
    group = "Evidence"
    columns: List[Dict[str, Any]] = [
        {"id": "consequence", "header": "Consequence", "group": group,
         "sortable": True},
        {"id": "aa_change", "header": "AA change", "group": group},
        {"id": "gnomad_hom", "header": "gnomAD hom", "group": group,
         "sortable": True, "sortField": "_gnomad_hom", "sorting": "numerical"},
        {"id": "gnomad_het", "header": "gnomAD het", "group": group,
         "sortable": True, "sortField": "_gnomad_het", "sorting": "numerical"},
        {"id": "helix_hom", "header": "Helix hom", "group": group,
         "sortable": True, "sortField": "_helix_hom", "sorting": "numerical"},
        {"id": "helix_het", "header": "Helix het", "group": group,
         "sortable": True, "sortField": "_helix_het", "sorting": "numerical"},
        {"id": "mitomap_status", "header": "MITOMAP", "group": group,
         "sortable": True},
        {"id": "mitomap_disease", "header": "MITOMAP disease", "group": group,
         "maxWidth": 200},
        {"id": "clinvar", "header": "ClinVar", "group": group, "sortable": True},
        {"id": "apogee2", "header": "APOGEE 2", "group": group, "sortable": True,
         "sortField": "_apogee2", "sorting": "numerical"},
    ]  # fmt: skip
    if hmtvar:
        columns.append(
            {
                "id": "hmtvar",
                "header": "HmtVar",
                "group": group,
                "sortable": True,
                "sortField": "_hmtvar",
                "sorting": "numerical",
            }  # fmt: skip
        )
    columns += [
        {"id": "mitotip", "header": "MitoTIP", "group": group, "sortable": True,
         "sortField": "_mitotip", "sorting": "numerical"},
        {"id": "mlc", "header": "MLC", "group": group, "sortable": True,
         "sortField": "_mlc", "sorting": "numerical"},
        {"id": "links", "header": "Links", "group": group,
         "cellType": "gene_badge", "sortable": False},
    ]  # fmt: skip
    return columns


#: Evidence fields worth exporting (the links are not).
def export_columns(hmtvar: bool = False) -> List[str]:
    return [c["id"] for c in evidence_columns(hmtvar) if c["id"] != "links"]


# ---------------------------------------------------------------------------
# Filters
# ---------------------------------------------------------------------------


@dataclass
class EvidenceFilter:
    """The MT tabs' evidence switches and cut-offs (a curator may change them).

    ``show`` shows the Evidence columns; the three filters combine with AND.
    """

    show: bool = False
    listed: bool = False
    rare: bool = False
    predicted: bool = False
    cutoffs: Dict[str, float] = field(default_factory=lambda: dict(DEFAULT_CUTOFFS))

    @property
    def active(self) -> bool:
        return self.listed or self.rare or self.predicted

    def passes(self, row: Dict[str, Any]) -> bool:
        """Whether a built row (with :func:`evidence_fields`) passes the filters.

        A row without evidence (an unannotated table) passes nothing once a
        filter is on. A variant absent from gnomAD is rare.
        """
        if not self.active:
            return True
        if "_listed" not in row:
            return False
        if self.listed and not row["_listed"]:
            return False
        if self.rare:
            af = row.get("_gnomad_af")
            if af is not None and af >= self.cutoffs["max_gnomad_af"]:
                return False
        if self.predicted and not predictors_above(
            row.get("_evidence") or {}, self.cutoffs
        ):
            return False
        return True

    def apply(self, rows: Iterable[Dict[str, Any]]) -> List[Dict[str, Any]]:
        return [r for r in rows if self.passes(r)]


def summary(
    row: Dict[str, Any], cutoffs: Optional[Dict[str, float]] = None
) -> List[Tuple[str, str]]:
    """``(label, value)`` pairs of a raw row's evidence, for the review dialog."""
    if _MARKER not in row:
        return []
    f = evidence_fields(row)
    gnomad = " · ".join(
        p
        for p in (
            f"hom {f['gnomad_hom']}" if f["gnomad_hom"] else "",
            f"het {f['gnomad_het']}" if f["gnomad_het"] else "",
            f"max level {_score(row.get('gnomad_max_hl'))}"
            if _text(row.get("gnomad_max_hl"))
            else "",
            _text(row.get("gnomad_filters")),
        )
        if p
    )
    helix = " · ".join(
        p
        for p in (
            f"hom {f['helix_hom']}" if f["helix_hom"] else "",
            f"het {f['helix_het']}" if f["helix_het"] else "",
            f"max level {_score(row.get('helix_max_arf'))}"
            if _text(row.get("helix_max_arf"))
            else "",
        )
        if p
    )
    mitomap = " · ".join(p for p in (f["mitomap_status"], f["mitomap_disease"]) if p)
    clinvar = " · ".join(p for p in (f["clinvar"], f["clinvar_disease"]) if p)
    pon = " ".join(
        p
        for p in (
            _text(row.get("pon_mt_trna_prediction")),
            f"({_score(row.get('pon_mt_trna_probability'))})"
            if _text(row.get("pon_mt_trna_probability"))
            else "",
        )
        if p
    )
    mlc = f["mlc"] + (
        f" (modified {_score(row.get('mlc_mod'))})" if _text(row.get("mlc_mod")) else ""
    )
    consequence = " ".join(
        p
        for p in (f["consequence"], f["aa_change"], _text(row.get("codon_change")))
        if p
    )
    pairs = [
        ("Consequence", consequence),
        ("gnomAD v3.1", gnomad),
        ("HelixMTdb", helix),
        ("MITOMAP GenBank AF", _af(row.get("mitomap_genbank_af"))),
        ("MITOMAP", mitomap),
        ("ClinVar", clinvar),
        ("APOGEE 2", f["apogee2"]),
        ("HmtVar", f.get("hmtvar", "")),
        ("MitoTIP", f["mitotip"]),
        ("PON-mt-tRNA", pon),
        ("MLC", mlc),
        ("Haplogroup marker", f["phylotree_marker"]),
        ("Listed (MITOMAP Cfrm or ClinVar P/LP ≥ 2★)", "yes" if f["_listed"] else "no"),
        ("Predictors past their cut-off", ", ".join(predictors_above(row, cutoffs))),
    ]
    return [(k, v) for k, v in pairs if v]
