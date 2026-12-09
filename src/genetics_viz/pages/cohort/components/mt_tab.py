"""MT tab (family pages): the ghfc-ngs ``mito`` step's mtDNA results.

A QC strip, one card per selected member (status, mtCN, haplogroup, the
maternal-lineage check), then the transmission table: one row per allele and
member, the child's level beside the mother's, with filters in its header
(opening on the coding region and the calls Mutect2 passed). A row's review
(:func:`genetics_viz.components.mt_dialog.show_mt_dialog`) shows the reads on
chrM with the mother's, and records a validation and a diagnostic. The display rules are those of
:mod:`genetics_viz.utils.mito`: the ``LOW`` tier hidden behind a switch, filtered
calls, artefact sites and a cell line's heteroplasmies greyed, nothing worded
as pathogenic.
"""

import asyncio
import logging
from typing import Any, Callable, Dict, List, Optional

from nicegui import ui

from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.mt_dialog import show_mt_dialog
from genetics_viz.components.mt_evidence import render_evidence_controls
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.utils.auth import can_write
from genetics_viz.utils.export import export_filename, rows_to_tsv
from genetics_viz.utils.mito import (
    DEFAULT_FAMILY_FILTERS,
    FAMILY_FILTER_FIELDS,
    MitoFamily,
    apply_filters,
    filter_options,
    lineage_summary,
    load_family_mito,
    member_cards,
    percent,
    probe_family_mito,
    transmission_rows,
)
from genetics_viz.utils.mito_annotation import (
    EvidenceFilter,
    evidence_columns,
    export_columns,
    has_annotation,
    has_hmtvar,
)
from genetics_viz.utils.mito_curation import family_curation, parse_review_link

logger = logging.getLogger(__name__)

__all__ = ["probe_family_mito", "render_mt_tab"]

REVIEW_ACTION = "review_mt"

TRANSMISSION_COLUMNS: List[Dict[str, Any]] = [
    # Not "": the table falls back to the id for an empty header.
    {"id": "review", "header": " ", "cellType": "action", "actionName": REVIEW_ACTION,
     "actionIcon": "rate_review", "actionColor": "#1976d2",
     "actionTooltip": "Reads on chrM, validation and diagnostic", "sortable": False},
    {"id": "variant", "header": "Variant", "sortable": True, "sortField": "_pos",
     "sorting": "numerical", "filter": {"type": "text", "size": 9}},
    {"id": "gene", "header": "Gene", "sortable": True,
     "filter": {"type": "text", "size": 7}},
    {"id": "locus_class", "header": "Class", "sortable": True},
    {"id": "region", "header": "Region", "sortable": True},
    {"id": "sample", "header": "Sample", "sortable": True},
    {"id": "tier", "header": "Tier", "cellType": "badge_list", "sortable": True},
    {"id": "level", "header": "Level", "sortable": True, "sortField": "_level",
     "sorting": "numerical"},
    {"id": "reads", "header": "Alt/depth"},
    {"id": "mother_level", "header": "Mother", "sortable": True,
     "sortField": "_mother_level", "sorting": "numerical"},
    {"id": "shift", "header": "Shift", "sortable": True, "sortField": "_shift",
     "sorting": "numerical"},
    {"id": "transmission", "header": "Transmission", "cellType": "badge_list",
     "sortable": True},
    {"id": "father_level", "header": "Father"},
    {"id": "floor", "header": "Floor"},
    {"id": "flags", "header": "Flags", "cellType": "badge_list"},
    {"id": "gatk_filter", "header": "Filter"},
    {"id": "validation", "header": "Validation", "cellType": "badge_list",
     "sortable": True},
    {"id": "diagnostic", "header": "Diagnostic", "cellType": "badge_list",
     "sortable": True},
    {"id": "status", "header": "Sample status"},
    {"id": "note", "header": "Greyed", "maxWidth": 220},
]  # fmt: skip


def table_columns(
    rows: List[Dict[str, Any]], evidence: Optional[List[Dict[str, Any]]] = None
) -> List[Dict[str, Any]]:
    """The columns, a multiselect in the header of each category column, and
    the Evidence group last when shown."""
    out = []
    for column in TRANSMISSION_COLUMNS:
        if column["id"] in FAMILY_FILTER_FIELDS:
            column = {
                **column,
                "filter": {
                    "type": "multiselect",
                    "options": filter_options(rows, column["id"]),
                    "placeholder": "All",
                },
            }
        out.append(column)
    return out + list(evidence or [])


_EXPORT_COLUMNS = [
    "variant", "gene", "locus_class", "region", "sample", "status", "tier",
    "level", "reads", "mother_level", "shift", "transmission", "father_level",
    "floor", "gatk_filter", "validation", "diagnostic", "note",
]  # fmt: skip


def _number(value: Optional[float], digits: int = 0) -> str:
    if value is None:
        return "—"
    return f"{value:,.{digits}f}".replace(",", " ")


def _member_card(card: Dict[str, Any]) -> None:
    status = card["status"]
    with (
        ui.card()
        .classes("p-3 gap-1 min-w-[13rem] max-w-[18rem]")
        .mark(f"mt-member-{card['sample']}")
    ):
        with ui.row().classes("items-center gap-2 w-full"):
            ui.label(card["sample"]).classes("font-semibold")
            ui.space()
            chip = ui.label(status["label"]).classes(
                "text-xs text-white rounded px-2 py-0.5"
            )
            chip.style(f"background-color: {status['color']}")
            if status["meaning"]:
                chip.tooltip(status["meaning"])
        quality = card["haplogroup_quality"]
        ui.label(
            f"Haplogroup {card['haplogroup'] or '—'}"
            + (f" ({quality:.2f})" if quality is not None else "")
        ).classes("text-sm").tooltip("HaploGrep haplogroup and its quality")
        ui.label(
            f"mtCN {_number(card['mtcn'])} · floor {percent(card['floor']) or '—'}"
        ).classes("text-sm").tooltip(
            "Copies per cell; NUMT floor max(1%, 3/(1+mtCN)): heteroplasmies under"
            " it are not called"
        )
        ui.label(
            f"chrM depth {_number(card['depth'])}× · contamination"
            f" {percent(card['contamination']) or '—'}"
        ).classes("text-xs text-gray-600")
        if card["n_het"] is not None:
            ui.label(f"{card['n_het']} heteroplasmies at 5% or more").classes(
                "text-xs text-gray-600"
            )
        if card["maternal"]:
            ui.label(card["maternal"]["label"]).classes(
                "text-xs text-white rounded px-2 py-0.5 self-start"
            ).style(f"background-color: {card['maternal']['color']}").mark(
                f"mt-maternal-{card['sample']}"
            )


def render_mt_tab(
    store: Any,
    family_id: str,
    cohort_name: str,
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    cohort: Any = None,
    review: Optional[str] = None,
    on_saved: Optional[Callable[[], None]] = None,
) -> None:
    """Render the MT tab: it follows the member selection.

    ``cohort`` gives the params' ``mito_label``; without it (the standalone
    family page) the newest label is read. ``review`` is a link's
    ``mtv=<sample>:<pos>:<ref>:<alt>``, opened once the tables are in;
    ``on_saved`` runs after a review saved something (the page's Diagnostics
    panel).
    """
    curator = can_write()
    state: Dict[str, Any] = {
        "data": None,
        "loading": True,
        "show_low": False,
        "filters": {k: list(v) for k, v in DEFAULT_FAMILY_FILTERS.items()},
        "curation": ({}, {}),
        "table": None,
        "evidence": EvidenceFilter(),
        # Whether the transmission table carries the annotation bundle's columns.
        "annotated": False,
        "hmtvar": False,
    }

    def all_rows() -> List[Dict[str, Any]]:
        data: Optional[MitoFamily] = state["data"]
        if data is None:
            return []
        validations, verdicts = state["curation"]
        return transmission_rows(
            data.transmission,
            selected_members["value"],
            state["show_low"],
            validations=validations,
            diagnostics=verdicts,
        )

    def filtered(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """The header filters, then the evidence filters."""
        return state["evidence"].apply(apply_filters(rows, state["filters"]))

    def shown() -> List[Dict[str, Any]]:
        return filtered(all_rows())

    def shown_evidence() -> List[Dict[str, Any]]:
        if not (state["annotated"] and state["evidence"].show):
            return []
        return evidence_columns(state["hmtvar"])

    # The review dialog hangs here, outside the refreshable sections.
    review_anchor = ui.element("div")

    def open_review(sample: str, pos: int, ref: str, alt: str) -> None:
        data: Optional[MitoFamily] = state["data"]
        if data is None:
            return
        show_mt_dialog(
            review_anchor,
            store.data_dir,
            family_id,
            data,
            sample,
            pos,
            ref,
            alt,
            on_saved=after_save,
        )

    def after_save() -> None:
        state["curation"] = family_curation(store.data_dir, family_id)
        body.refresh()
        if on_saved is not None:
            on_saved()

    def on_row_action(e: Dict[str, Any]) -> None:
        row = e.get("row") or {}
        if e.get("action") != REVIEW_ACTION or not row.get("sample"):
            return
        try:
            pos = int(row.get("_pos"))
        except (TypeError, ValueError):
            return
        open_review(row["sample"], pos, row.get("_ref") or "", row.get("_alt") or "")

    def build_export() -> str:
        extra = export_columns(state["hmtvar"]) if shown_evidence() else []
        return rows_to_tsv(shown(), _EXPORT_COLUMNS + extra)

    with ui.card().classes("w-full"):
        with ui.row().classes("items-center gap-2 w-full"):
            ui.label("Mitochondrial DNA").classes("text-lg font-semibold text-blue-700")
            provenance = ui.label("").classes("text-xs text-gray-500")
            ui.space()
            download_button(
                [
                    Download(
                        "transmission",
                        "Transmission (shown)",
                        lambda: export_filename(
                            family_id, "mt", "transmission", tag=state.get("label")
                        ),
                        build_export,
                    )
                ],
                mark="download-mt",
            )

        @ui.refreshable
        def strip() -> None:
            data: Optional[MitoFamily] = state["data"]
            if data is None:
                return
            members = selected_members["value"]
            text, color = lineage_summary(data, members, curator)
            with ui.row().classes("items-center gap-2"):
                ui.icon("circle").style(f"color: {color}").classes("text-xs")
                ui.label(text).classes("text-sm").mark("mt-lineage")
            with ui.row().classes("gap-3 w-full flex-wrap").mark("mt-members"):
                for card in member_cards(data, members, curator):
                    _member_card(card)

        strip()

        def on_low(e: Any) -> None:
            state["show_low"] = bool(e.value)
            body.refresh()

        with ui.row().classes("items-center gap-4"):
            ui.switch("Show LOW tier (1–5%)", value=False, on_change=on_low).props(
                "dense"
            ).tooltip(
                "Calls between 1% and 5%, above the floor: uncalibrated until the"
                " trio calibration, used by no analysis"
            ).mark("mt-show-low")

        @ui.refreshable
        def evidence_controls() -> None:
            if not state["annotated"]:
                return
            render_evidence_controls(
                state["evidence"],
                body.refresh,
                hmtvar=state["hmtvar"],
                mark="mt-annotation",
            )

        evidence_controls()

        @ui.refreshable
        def body() -> None:
            if state["loading"]:
                with ui.row().classes("items-center gap-2 p-4"):
                    ui.spinner(size="md")
                    ui.label("Loading mtDNA results…").classes("text-gray-500")
                return
            if state["data"] is None:
                ui.label("No mito step results for this family").classes(
                    "text-gray-500 italic"
                )
                return
            every = all_rows()
            if not every:
                ui.label("No allele among the selected members.").classes(
                    "text-gray-500 italic text-sm"
                )
                return
            rows = filtered(every)
            count = ui.label("").classes("text-xs text-gray-600").mark("mt-count")

            def show_count(n: int) -> None:
                count.text = (
                    f"{n} of {len(every)} rows"
                    + (" (header filters: coding region, PASS or not called by default)"
                       if state["filters"] == DEFAULT_FAMILY_FILTERS else "")
                    + (" · evidence filters on" if state["evidence"].active else "")
                )  # fmt: skip

            show_count(len(rows))

            def on_filter(e: Dict[str, Any]) -> None:
                state["filters"] = dict(e.get("filters") or {})
                kept = filtered(every)
                if state["table"] is not None:
                    state["table"].update_data(kept)
                show_count(len(kept))

            with ui.element("div").classes("w-full").mark("mt-transmission"):
                state["table"] = DataTable(
                    columns=table_columns(every, shown_evidence()),
                    rows=rows,
                    row_key="key",
                    pagination={"rowsPerPage": 25},
                    on_filter=on_filter,
                    on_row_action=on_row_action,
                    initial_filters=state["filters"],
                )
            ui.label(
                "One row per allele and member. Mother and Shift are the mother's"
                " level and the child's minus it. Greyed: a call Mutect2 filtered,"
                " a cohort artefact or NUMT-like site, a call with low read support,"
                " a heteroplasmy of a cell line, contaminated or hypermutated"
                " sample, or a class the step made uncertain (doubtful call, child"
                " or mother not OK; hover a flag for why). Levels from the counts"
                " (not called) have no filter. Nothing here is a classification."
                + (
                    " Evidence is the step's annotation bundle as written; the"
                    " filters and cut-offs are the app's. An allele listed by MITOMAP"
                    " (Cfrm) or ClinVar (P/LP, 2 stars or more) is shown at the LOW"
                    " tier too."
                    if state["annotated"]
                    else ""
                )
            ).classes("text-xs text-gray-500")

        body()

    def refresh() -> None:
        strip.refresh()
        evidence_controls.refresh()
        body.refresh()

    async def load() -> None:
        try:
            data = await asyncio.to_thread(
                load_family_mito, store.data_dir, family_id, cohort
            )
            curation = await asyncio.to_thread(
                family_curation, store.data_dir, family_id
            )
        except Exception:
            logger.warning(
                "Failed to read the mito tables of %s", family_id, exc_info=True
            )
            data, curation = None, ({}, {})
        state.update(data=data, loading=False, curation=curation)
        transmission = data.transmission if data is not None else []
        state["annotated"] = has_annotation(transmission)
        state["hmtvar"] = has_hmtvar(transmission)
        state["label"] = data.label if data is not None else None
        provenance.text = f"mito step · {data.label}" if data is not None else ""
        refresh()
        linked = parse_review_link(review)
        if data is not None and linked is not None:
            open_review(*linked)

    data_table_refreshers.append(refresh)
    ui.timer(0.05, load, once=True)
