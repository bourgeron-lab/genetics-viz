"""The ACMG evidence pywombat computes (the ``acmg_*`` columns of a Wombat table).

ghfc-ngs writes them when ``wombat_acmg_ruleset`` is set. pywombat scores what
needs only the variant: BA1, PP3 or BP4 (one predictor, at calibrated
strengths) and BP7. The rest it reports without points.

:func:`read` turns a row into the criteria applied without the curator, as
:class:`genetics_viz.utils.acmg.Applied` of origin ``computed``:

- those pywombat scored;
- PM2 at Supporting (ClinGen SVI 2020) when pywombat finds the variant
  ``absent`` from gnomAD: no allele counted, and enough alleles genotyped at
  the site when gnomAD has a record of it. A ``rare`` variant is left alone:
  whether its frequency is low enough depends on the disorder;
- PS2 when a curator validated the call as present and de novo
  (``Validation``, ``ValidationInheritance``), with or without the columns.

The others are :class:`Hint`: criteria to look at, never applied for the
curator. A loss-of-function candidate (PVS1 needs the gene's mechanism), a de
novo call nobody validated (PS2), a second variant of the gene with its phase
(PM3), a protein length change (PM4, BP3).
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional

from genetics_viz.utils import acmg
from genetics_viz.utils.validation_status import IN_PHASE_MNV
from genetics_viz.utils.wombat import ACMG_PREFIX

#: The columns read. ``acmg_criteria`` holds the scored criteria and the
#: candidates; the others say why.
RULESET_COLUMN = "acmg_ruleset"
CRITERIA_COLUMN = "acmg_criteria"

#: Badge colours: a scored criterion by direction, a hint outlined.
_COLORS = {"pathogenic": "#c62828", "benign": "#2e7d32"}
_HINT_COLOR = "#eceff1"
_HINT_TEXT = "#37474f"

#: Where the detail of a scored criterion is (``PP3_Moderate:REVEL=0.81``).
_DETAIL_COLUMNS = ("acmg_pp3_bp4", "acmg_splice", "acmg_bp7", "acmg_freq")

#: Phases of a second variant worth a PM3 look (``cis`` is not).
_PM3_PHASES = ("trans", "unknown")


@dataclass(frozen=True)
class Hint:
    """A criterion the pipeline points at without applying it."""

    code: str
    reason: str

    @property
    def label(self) -> str:
        return f"{self.code}?"


@dataclass(frozen=True)
class Partner:
    """Another variant of the gene in the same sample, with its phase."""

    variant: str
    phase: str


@dataclass(frozen=True)
class Computed:
    """What a Wombat row says of the variant's ACMG evidence."""

    criteria: List[acmg.Applied] = field(default_factory=list)
    hints: List[Hint] = field(default_factory=list)
    #: Why each scored criterion applies, by code (``REVEL=0.81``).
    details: Dict[str, str] = field(default_factory=dict)
    ruleset: str = ""
    freq: str = ""
    denovo: str = ""
    partners: List[Partner] = field(default_factory=list)
    #: Annotations the ruleset needed and the table lacked.
    missing: List[str] = field(default_factory=list)

    @property
    def available(self) -> bool:
        """There is something to show: a ruleset's evidence, or a criterion."""
        return bool(self.ruleset or self.criteria)

    @property
    def points(self) -> int:
        return acmg.total_points(self.criteria)

    def hint(self, code: str) -> Optional[Hint]:
        return next((h for h in self.hints if h.code == code), None)

    def summary(self) -> str:
        """``PP3_Moderate; PVS1?; PS2?`` (the table cell, the export)."""
        return "; ".join(
            [a.name for a in self.criteria] + [h.label for h in self.hints]
        )


def _text(row: Mapping[str, Any], column: str) -> str:
    value = row.get(column)
    return "" if value is None else str(value).strip()


def _detail(value: str) -> str:
    """``PP3_Moderate:REVEL=0.81`` → ``REVEL=0.81``."""
    return value.partition(":")[2].replace("=", " = ")


def parse_partners(text: str) -> List[Partner]:
    """``chr1:100:A:T(trans);chr1:200:G:C(unknown)`` → partners."""
    partners = []
    for part in text.split(";"):
        part = part.strip()
        if not part:
            continue
        variant, _, phase = part.partition("(")
        partners.append(Partner(variant.strip(), phase.rstrip(")").strip()))
    return partners


def validated_de_novo(row: Mapping[str, Any]) -> bool:
    """The curators' standing validation: present, and de novo."""
    return (
        row.get("Validation") in ("present", IN_PHASE_MNV)
        and row.get("ValidationInheritance") == "de novo"
    )


def read(row: Mapping[str, Any]) -> Computed:
    """The evidence of one aggregated Wombat row (empty without the columns).

    A token this version does not know is left out, never an error: the
    ruleset may add criteria before the app knows them.
    """
    ruleset = _text(row, RULESET_COLUMN)
    tokens = [t.strip() for t in _text(row, CRITERIA_COLUMN).split(";") if t.strip()]
    validated = validated_de_novo(row)
    if not ruleset and not tokens and not validated:
        return Computed()

    freq = _text(row, "acmg_freq")
    denovo = _text(row, "acmg_denovo")
    partners = parse_partners(_text(row, "acmg_partners"))

    criteria: List[acmg.Applied] = []
    hints: List[Hint] = []
    for token in tokens:
        if token == "de_novo":
            hints.append(
                Hint("PS2", "De novo call, not validated: PS2 once it is confirmed")
            )
        elif token.endswith("_candidate"):
            code = token[: -len("_candidate")]
            if code not in acmg.CRITERIA:
                continue
            reason = "Candidate"
            if code == "PVS1":
                reason = "Loss-of-function candidate (LOFTEE high confidence)"
                if detail := _detail(_text(row, "acmg_pvs1")):
                    reason += f", {detail}"
                reason += ": PVS1 if loss of function is the gene's mechanism"
            elif code == "PM4":
                reason = "Protein length change outside a repeat: PM4 to confirm"
            elif code == "BP3":
                reason = "In-frame change in a repeat: BP3 to confirm"
            hints.append(Hint(code, reason))
        else:
            try:
                criteria.append(acmg.parse_one(f"{token}:computed"))
            except ValueError:
                continue
    details: Dict[str, str] = {}
    if freq == "absent":
        criteria.append(acmg.apply("PM2", "Supporting", "computed"))
        details["PM2"] = "absent from gnomAD"
    if validated:
        criteria.append(acmg.apply("PS2", origin="computed"))
        details["PS2"] = "validated present and de novo by a curator"
        hints = [h for h in hints if h.code != "PS2"]
    looked_at = [p for p in partners if p.phase in _PM3_PHASES]
    if looked_at:
        hints.append(
            Hint(
                "PM3",
                "Other variant of the gene in this sample: "
                + ", ".join(f"{p.variant} ({p.phase})" for p in looked_at),
            )
        )

    for column in _DETAIL_COLUMNS:
        value = _text(row, column)
        code = value.partition(":")[0].partition("_")[0]
        if code in acmg.CRITERIA and code not in details and _detail(value):
            details[code] = _detail(value)

    by_code: Dict[str, Hint] = {}
    for hint in hints:
        by_code.setdefault(hint.code, hint)
    return Computed(
        criteria=acmg.ordered(criteria),
        hints=[by_code[c] for c in acmg.CRITERIA if c in by_code],
        details=details,
        ruleset=ruleset,
        freq=freq,
        denovo=denovo,
        partners=partners,
        missing=[m for m in _text(row, "acmg_missing").split(",") if m.strip()],
    )


def badges(computed: Computed) -> List[Dict[str, str]]:
    """The table cell: applied criteria filled, hints outlined with a ``?``."""
    out: List[Dict[str, str]] = []
    for applied in computed.criteria:
        tooltip = f"{applied.name}, computed ({applied.points:+d})"
        if detail := computed.details.get(applied.code):
            tooltip += f": {detail}"
        tooltip += f"\n{applied.criterion.text}"
        out.append(
            {
                "label": applied.name,
                "color": _COLORS[applied.criterion.direction],
                "tooltip": tooltip,
            }
        )
    for hint in computed.hints:
        out.append(
            {
                "label": hint.label,
                "color": _HINT_COLOR,
                "textColor": _HINT_TEXT,
                "tooltip": f"{hint.reason}\nNot applied: for the curator to decide",
            }
        )
    return out


def has_columns(columns: Any) -> bool:
    """The table carries pywombat's ACMG evidence."""
    return CRITERIA_COLUMN in columns or RULESET_COLUMN in columns


def add_acmg_badges(row: Dict[str, Any]) -> None:
    """Set ``ACMG``, ``AcmgBadges`` and ``_acmg_points`` on a Wombat row."""
    computed = read(row)
    row["AcmgBadges"] = badges(computed)
    row["ACMG"] = computed.summary()
    # Scored points first, then the number of hints: the rows to look at on top
    row["_acmg_points"] = (
        computed.points * 10 + len(computed.hints) if computed.available else None
    )


__all__ = [
    "ACMG_PREFIX",
    "Computed",
    "Hint",
    "Partner",
    "add_acmg_badges",
    "badges",
    "has_columns",
    "parse_partners",
    "read",
]
