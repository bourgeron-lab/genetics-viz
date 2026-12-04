"""Wombat tab filters: one config's filter state, its panel, and applying it.

The menus are the shared ones of ``components/filters.py`` and the row tests
those of ``utils/variant_rows.py``, as on the Search page.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional

from nicegui import ui

from genetics_viz.components.page_link import (
    PageLink,
    decode_consequences,
    encode_consequences,
)
from genetics_viz.components.filters import (
    create_consequence_filter_menu,
    create_geneset_filter_menu,
    create_validation_filter_menu,
)
from genetics_viz.utils.genesets import cell_matches, selected_symbols
from genetics_viz.utils.validation_status import FILTER_STATUSES, filter_by_status
from genetics_viz.utils.variant_rows import (
    consequences_selected,
    freq_bound,
    freq_passes,
    gnomad_filtered,
    in_lcr,
    likely_mnv,
)
from genetics_viz.utils.vep import VEP_CONSEQUENCES


def _flag(value: bool) -> Dict[str, bool]:
    return {"value": value}


@dataclass
class WombatFilters:
    """One config's filters. ``{"value": ...}`` dicts, as the menus take them.

    The exclusions are on by default (``exclusions``), off on the De novo
    sub-tab with the denovo step's tables, whose masks replace them; every
    consequence and validation status is selected, and no geneset. The
    cohort-frequency maxima (founders' AF, carrier families) are unset: they
    apply to the ``freq_*`` columns of the ghfc-ngs freq step.
    """

    exclusions: bool = True

    exclude_lcr: Dict[str, bool] = field(default_factory=lambda: _flag(True))
    exclude_gnomad: Dict[str, bool] = field(default_factory=lambda: _flag(True))
    exclude_mnv: Dict[str, bool] = field(default_factory=lambda: _flag(True))
    genesets: Dict[str, List[str]] = field(default_factory=lambda: {"value": []})
    impacts: Dict[str, List[str]] = field(
        default_factory=lambda: {"value": list(VEP_CONSEQUENCES.keys())}
    )
    validations: Dict[str, List[str]] = field(
        default_factory=lambda: {"value": list(FILTER_STATUSES)}
    )
    max_f_af: Dict[str, Optional[float]] = field(
        default_factory=lambda: {"value": None}
    )
    max_families: Dict[str, Optional[int]] = field(
        default_factory=lambda: {"value": None}
    )

    def __post_init__(self) -> None:
        for state in (self.exclude_lcr, self.exclude_gnomad, self.exclude_mnv):
            state["value"] = self.exclusions


#: Link keys of the shown config's filters, prefixed ``w`` (Wombat tab).
LINK_KEYS = ("wlcr", "wgnomad", "wmnv", "wgs", "wimp", "wval", "wfaf", "wfam")


def filters_from_link(link: PageLink, exclusions: bool = True) -> WombatFilters:
    """The filters a shared link sets; defaults for what it leaves out."""
    filters = WombatFilters(exclusions=exclusions)
    filters.exclude_lcr["value"] = link.get_bool("wlcr", exclusions)
    filters.exclude_gnomad["value"] = link.get_bool("wgnomad", exclusions)
    filters.exclude_mnv["value"] = link.get_bool("wmnv", exclusions)
    if (genesets := link.get_list("wgs")) is not None:
        filters.genesets["value"] = genesets
    if (impacts := link.get_list("wimp")) is not None:
        filters.impacts["value"] = decode_consequences(impacts)
    if (statuses := link.get_list("wval")) is not None:
        filters.validations["value"] = [s for s in statuses if s in FILTER_STATUSES]
    filters.max_f_af["value"] = freq_bound(link.get("wfaf"))
    filters.max_families["value"] = freq_bound(link.get("wfam"), integer=True)
    return filters


def filters_to_link(filters: WombatFilters, link: PageLink) -> None:
    """Write the filters into the link, leaving defaults out."""
    default = filters.exclusions
    link.set("wlcr", filters.exclude_lcr["value"], default=default)
    link.set("wgnomad", filters.exclude_gnomad["value"], default=default)
    link.set("wmnv", filters.exclude_mnv["value"], default=default)
    link.set("wgs", filters.genesets["value"], default=[])
    impacts = filters.impacts["value"]
    link.set(
        "wimp",
        None if set(impacts) == set(VEP_CONSEQUENCES) else encode_consequences(impacts),
    )
    link.set("wval", filters.validations["value"], default=FILTER_STATUSES)
    link.set("wfaf", filters.max_f_af["value"])
    link.set("wfam", filters.max_families["value"])


def apply_filters(
    rows: List[Dict[str, Any]], filters: WombatFilters, available_genesets: List[Any]
) -> List[Dict[str, Any]]:
    """The rows that pass every filter."""
    if filters.exclude_lcr["value"]:
        rows = [r for r in rows if not in_lcr(r)]
    if filters.exclude_gnomad["value"]:
        rows = [r for r in rows if not gnomad_filtered(r)]
    if filters.exclude_mnv["value"]:
        rows = [r for r in rows if not likely_mnv(r)]
    if filters.genesets["value"]:
        wanted = selected_symbols(available_genesets, filters.genesets["value"])
        rows = [r for r in rows if cell_matches(r.get("VEP_SYMBOL"), wanted)]
    rows = [r for r in rows if consequences_selected(r, filters.impacts["value"])]
    max_af, max_families = filters.max_f_af["value"], filters.max_families["value"]
    if max_af is not None or max_families is not None:
        rows = [r for r in rows if freq_passes(r, max_af, max_families)]
    return filter_by_status(rows, filters.validations["value"])


def render_filter_panel(
    filters: WombatFilters,
    available_genesets: List[Any],
    on_change: Callable[[], Any],
    with_freq: bool = False,
) -> None:
    """The collapsible Filters card: exclusion checkboxes, then the menus.

    ``with_freq``: the rows have the cohort frequencies, whose maxima are
    offered after the menus.
    """

    def checkbox(label: str, state: Dict[str, bool]) -> None:
        def changed(e) -> None:
            state["value"] = e.value
            on_change()

        ui.checkbox(label, value=state["value"], on_change=changed)

    with ui.card().classes("w-full p-0 mt-2"):
        with (
            ui.expansion("Filters", icon="filter_list", value=False)
            .classes("w-full")
            .props("header-class='text-lg font-semibold text-blue-700'")
        ):
            with ui.row().classes("gap-6 items-start flex-wrap p-2"):
                # Checkbox exclude filters
                with ui.column().classes("gap-2"):
                    checkbox("Exclude LCR", filters.exclude_lcr)
                    checkbox("Exclude gnomAD filtered", filters.exclude_gnomad)
                    checkbox(
                        "Exclude FP due to MNV (mnv_proba > 0.5)", filters.exclude_mnv
                    )

                # Dropdown menu filters
                with ui.row().classes("gap-2 items-center flex-wrap"):
                    create_geneset_filter_menu(
                        filters.genesets, available_genesets, on_change=on_change
                    )
                    create_consequence_filter_menu(filters.impacts, on_change=on_change)
                    create_validation_filter_menu(
                        all_statuses=list(FILTER_STATUSES),
                        filter_state=filters.validations,
                        on_change=on_change,
                        label="Validation",
                        button_classes="",
                    )
                if with_freq:
                    render_freq_bounds(filters, on_change)


def render_freq_bounds(filters: WombatFilters, on_change: Callable[[], Any]) -> None:
    """The cohort-frequency maxima: founders' AF and carrier families."""

    def setter(state: Dict[str, Any], integer: bool) -> Callable[[Any], None]:
        def changed(e) -> None:
            state["value"] = freq_bound(e.value, integer=integer)
            on_change()

        return changed

    with ui.row().classes("gap-2 items-center"):
        ui.number(
            "Max founders' AF", value=filters.max_f_af["value"], min=0, max=1,
            step=0.001, on_change=setter(filters.max_f_af, False),
        ).props("dense outlined clearable debounce=600").classes("w-40").tooltip(
            "Cohort AF among the founders (the freq step). Variants the"
            " version does not count (chrY, chrM) are kept."
        ).mark("wombat-max-faf")  # fmt: skip
        ui.number(
            "Max carrier families", value=filters.max_families["value"], min=0,
            step=1, precision=0, on_change=setter(filters.max_families, True),
        ).props("dense outlined clearable debounce=600").classes("w-40").tooltip(
            "Families of the cohort with a carrier, this one included: 1 keeps"
            " the variants private to the family."
        ).mark("wombat-max-families")  # fmt: skip
