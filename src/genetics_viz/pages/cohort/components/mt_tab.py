"""MT tab (family pages): the ghfc-ngs ``mito`` step's mtDNA results.

A QC strip, one card per selected member (status, mtCN, haplogroup, the
maternal-lineage check), then the transmission table: one row per allele and
member, the child's level beside the mother's. The display rules are those of
:mod:`genetics_viz.utils.mito`: the ``LOW`` tier hidden behind a switch, filtered
calls, artefact sites and a cell line's heteroplasmies greyed, nothing worded
as pathogenic.
"""

import asyncio
import logging
from typing import Any, Callable, Dict, List, Optional

from nicegui import ui

from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.utils.auth import can_write
from genetics_viz.utils.export import export_filename, rows_to_tsv
from genetics_viz.utils.mito import (
    MitoFamily,
    lineage_summary,
    load_family_mito,
    member_cards,
    percent,
    probe_family_mito,
    transmission_rows,
)

logger = logging.getLogger(__name__)

__all__ = ["probe_family_mito", "render_mt_tab"]

TRANSMISSION_COLUMNS: List[Dict[str, Any]] = [
    {"id": "variant", "header": "Variant", "sortable": True, "sortField": "_pos",
     "sorting": "numerical"},
    {"id": "gene", "header": "Gene", "sortable": True},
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
    {"id": "status", "header": "Sample status"},
    {"id": "note", "header": "Greyed", "maxWidth": 220},
]  # fmt: skip

_EXPORT_COLUMNS = [
    "variant", "gene", "locus_class", "region", "sample", "status", "tier",
    "level", "reads", "mother_level", "shift", "transmission", "father_level",
    "floor", "gatk_filter", "note",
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
) -> None:
    """Render the MT tab: it follows the member selection.

    ``cohort`` gives the params' ``mito_label``; without it (the standalone
    family page) the newest label is read.
    """
    curator = can_write()
    state: Dict[str, Any] = {"data": None, "loading": True, "show_low": False}

    def shown() -> List[Dict[str, Any]]:
        data: Optional[MitoFamily] = state["data"]
        if data is None:
            return []
        return transmission_rows(
            data.transmission, selected_members["value"], state["show_low"]
        )

    def build_export() -> str:
        return rows_to_tsv(shown(), _EXPORT_COLUMNS)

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
            rows = shown()
            if not rows:
                ui.label("No allele among the selected members.").classes(
                    "text-gray-500 italic text-sm"
                )
                return
            with ui.element("div").classes("w-full").mark("mt-transmission"):
                DataTable(
                    columns=TRANSMISSION_COLUMNS,
                    rows=rows,
                    row_key="key",
                    pagination={"rowsPerPage": 25},
                )
            ui.label(
                "One row per allele and member. Mother and Shift are the mother's"
                " level and the child's minus it. Greyed: a call Mutect2 filtered,"
                " a cohort artefact or NUMT-like site, a call with low read support,"
                " a heteroplasmy of a cell line, contaminated or hypermutated"
                " sample, or a class the step made uncertain (doubtful call, child"
                " or mother not OK; hover a flag for why). Levels from the counts"
                " (not called) have no filter. Nothing here is a classification."
            ).classes("text-xs text-gray-500")

        body()

    def refresh() -> None:
        strip.refresh()
        body.refresh()

    async def load() -> None:
        try:
            data = await asyncio.to_thread(
                load_family_mito, store.data_dir, family_id, cohort
            )
        except Exception:
            logger.warning(
                "Failed to read the mito tables of %s", family_id, exc_info=True
            )
            data = None
        state.update(data=data, loading=False)
        state["label"] = data.label if data is not None else None
        provenance.text = f"mito step · {data.label}" if data is not None else ""
        refresh()

    data_table_refreshers.append(refresh)
    ui.timer(0.05, load, once=True)
