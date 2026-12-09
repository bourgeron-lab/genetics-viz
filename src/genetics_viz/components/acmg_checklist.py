"""The diagnostic dialog's ACMG criteria checklist (:mod:`genetics_viz.utils.acmg`).

Each criterion is a toggle, grouped by direction and by its own strength. A
ticked one shows its strength, which the curator may change (PM2 is proposed
at Supporting). The points and the class they give are shown live and passed
to ``on_change``, which sets the dialog's verdict; the curator may still choose
another, recorded as an override.

On a Wombat row (:mod:`genetics_viz.utils.acmg_auto`) the criteria applied
without the curator come ticked: those pywombat scored, PM2 for a variant
absent from gnomAD, PS2 for a call validated as de novo. They are saved as
``:computed`` until the curator changes their strength; unticking one drops
it. The criteria only pointed at (PVS1, PM3, PS2 before validation...) are
outlined in amber with the reason, and left for the curator to tick.
"""

from typing import Callable, Dict, List, Optional

from nicegui import ui

from genetics_viz.utils import acmg, acmg_auto
from genetics_viz.utils.diagnostic_badges import verdict_color, verdict_label

#: Rows of the checklist: (direction, strength of the criteria in the row).
_ROWS = [
    ("pathogenic", "VeryStrong"),
    ("pathogenic", "Strong"),
    ("pathogenic", "Moderate"),
    ("pathogenic", "Supporting"),
    ("benign", acmg.STAND_ALONE_STRENGTH),
    ("benign", "Strong"),
    ("benign", "Supporting"),
]
_ON = {"pathogenic": "red-8", "benign": "green-8"}
_HINT = "amber-9"


class AcmgChecklist:
    """Criteria ticked by the curator, their points and class."""

    def __init__(
        self,
        on_change: Optional[Callable[[str], None]] = None,
        computed: Optional[acmg_auto.Computed] = None,
    ) -> None:
        self.on_change = on_change
        self.auto = computed if computed and computed.available else None
        #: code → strength, for the ticked criteria.
        self.state: Dict[str, str] = {}
        #: The ticked criteria still as the pipeline scored them.
        self.from_pipeline: set = set()
        if self.auto:
            for a in self.auto.criteria:
                self.state[a.code] = a.strength
                self.from_pipeline.add(a.code)
        self._refresh: Callable[[], None] = lambda: None

    @property
    def applied(self) -> List[acmg.Applied]:
        return acmg.ordered(
            acmg.apply(c, s, "computed" if c in self.from_pipeline else "curator")
            for c, s in self.state.items()
        )

    @property
    def computed(self) -> str:
        return acmg.classify(self.applied)

    def render(self) -> None:
        with (
            # Open when the pipeline has something to show
            ui.expansion(
                "ACMG criteria (optional)", icon="checklist", value=bool(self.auto)
            )
            .classes("w-full border rounded")
            .props("dense")
            .mark("acmg-criteria")
        ):
            ui.label(
                "Richards et al. 2015 criteria, added up as points (Tavtigian et "
                "al. 2020): pathogenic from 10, likely pathogenic 6 to 9, "
                "uncertain 0 to 5, likely benign -1 to -6, benign from -7. "
                "Hover a criterion for its definition."
            ).classes("text-xs text-gray-500")
            self._computed_note()
            grid = ui.refreshable(self._grid)
            grid()
            self._refresh = grid.refresh

    def _computed_note(self) -> None:
        """What the pipeline scored and what it only points at."""
        if not self.auto:
            return
        auto = self.auto
        with ui.column().classes("gap-0 mt-1").mark("acmg-computed"):
            scored = (
                ", ".join(
                    f"{a.name} ({auto.details[a.code]})"
                    if a.code in auto.details
                    else a.name
                    for a in auto.criteria
                )
                or "none"
            )
            source = f" Pipeline ruleset: {auto.ruleset}." if auto.ruleset else ""
            ui.label(f"Ticked for you: {scored}.{source}").classes(
                "text-xs text-gray-700"
            )
            if auto.hints:
                ui.label(
                    "For you to decide, outlined in amber: "
                    + ", ".join(h.code for h in auto.hints)
                    + ". Hover one for the reason."
                ).classes("text-xs text-amber-900")
            if auto.missing:
                ui.label(
                    "Not assessed, the table lacks: " + ", ".join(auto.missing)
                ).classes("text-xs text-gray-500")

    def _grid(self) -> None:
        applied = self.applied
        points = acmg.total_points(applied)
        computed = acmg.classify(applied)
        with ui.row().classes("items-center gap-2 mt-1").mark("acmg-points"):
            if applied:
                ui.label(f"{points} points").classes("text-sm font-semibold")
                ui.label("→").classes("text-gray-400")
                ui.label(verdict_label(computed)).classes(
                    "text-sm font-semibold"
                ).style(f"color: {verdict_color(computed)}")
                ui.label(acmg.format_criteria(applied).replace(";", ", ")).classes(
                    "text-xs text-gray-500"
                )
                ui.button("Clear", icon="backspace", on_click=self._clear).props(
                    "flat dense no-caps size=sm"
                ).mark("acmg-clear")
            else:
                ui.label("No criterion applied").classes("text-sm text-gray-500 italic")
        for direction, strength in _ROWS:
            codes = [
                c.code
                for c in acmg.CRITERIA.values()
                if c.direction == direction and c.strength == strength
            ]
            if not codes:
                continue
            with ui.row().classes("items-center gap-1 w-full flex-wrap"):
                ui.label(
                    f"{direction.capitalize()}, {acmg.STRENGTH_LABELS[strength].lower()}"
                ).classes("text-xs text-gray-500 w-36 shrink-0")
                for code in codes:
                    self._toggle(code)

    def _toggle(self, code: str) -> None:
        criterion = acmg.CRITERIA[code]
        on = code in self.state
        with ui.row().classes("items-center gap-0 no-wrap"):
            button = (
                ui.button(code, on_click=lambda c=code: self._flip(c))
                .props("dense no-caps size=sm")
                .mark(f"acmg-{code}")
            )
            hint = self.auto.hint(code) if self.auto else None
            tip = criterion.text
            if on:
                button.props(f"unelevated color={_ON[criterion.direction]}")
                if code in self.from_pipeline:
                    tip = f"Ticked for you. {tip}"
                    if detail := self.auto.details.get(code) if self.auto else "":
                        tip = f"{detail}. {tip}"
            elif hint:
                button.props(f"outline color={_HINT}")
                button.mark(f"acmg-{code}", "acmg-hint")
                tip = f"{hint.reason}. {tip}"
            else:
                button.props("outline color=grey-7")
            button.tooltip(tip)
            if on and len(criterion.strengths) > 1:
                # A menu, not a select: a dense select is taller than the
                # toggles and made the rows uneven.
                color = _ON[criterion.direction]
                with (
                    ui.button(acmg.STRENGTH_LABELS[self.state[code]])
                    .props(
                        f"flat dense no-caps size=sm color={color}"
                        " icon-right=arrow_drop_down"
                    )
                    .classes("ml-0.5 mr-2")
                    .mark(f"acmg-{code}-strength")
                ):
                    with ui.menu():
                        for strength in criterion.strengths:
                            ui.menu_item(
                                acmg.STRENGTH_LABELS[strength],
                                on_click=lambda c=code, st=strength: self._set_strength(
                                    c, st
                                ),
                            ).props("dense").mark(f"acmg-{code}-{strength}")

    def _flip(self, code: str) -> None:
        self.from_pipeline.discard(code)
        if code in self.state:
            del self.state[code]
        else:
            self.state[code] = acmg.CRITERIA[code].default
        self._changed()

    def _set_strength(self, code: str, strength: str) -> None:
        if strength and code in self.state and strength != self.state[code]:
            self.state[code] = strength
            self.from_pipeline.discard(code)
            self._changed()

    def _clear(self) -> None:
        self.state.clear()
        self.from_pipeline.clear()
        self._changed()

    def _changed(self) -> None:
        self._refresh()
        if self.on_change:
            self.on_change(self.computed)
