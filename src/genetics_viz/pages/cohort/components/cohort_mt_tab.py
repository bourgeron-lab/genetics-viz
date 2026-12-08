"""MT tab (cohort page): the ghfc-ngs ``mito`` step's cohort tables.

The samples table (QC statuses, mtCN, haplogroups; it follows the individuals
filter), the sites table with its filters, and the learned artefact list. The
``LOW`` tier is hidden until the switch is on; artefact and NUMT-like sites
are greyed, and so is a sample whose heteroplasmies are not interpretable.
"""

import asyncio
import logging
from typing import Any, Callable, Dict, List, Optional, Set, Tuple

from nicegui import ui

from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.utils.auth import can_write
from genetics_viz.utils.export import export_filename, rows_to_tsv
from genetics_viz.utils.mito import (
    LOCUS_CLASSES,
    MitoCohort,
    artefact_rows,
    cohort_sample_rows,
    load_cohort_mito,
    probe_cohort_mito,
    site_rows,
    status_counts,
    status_info,
)

logger = logging.getLogger(__name__)

__all__ = ["probe_cohort_mito", "render_cohort_mt_tab"]

_LOW_SAMPLE_COLUMN = {"id": "n_low", "header": "LOW", "cellType": "number",
                      "sortable": True, "sorting": "numerical"}  # fmt: skip


def _sample_columns(show_low: bool) -> List[Dict[str, Any]]:
    columns: List[Dict[str, Any]] = [
        {"id": "sample", "header": "Sample", "sortable": True},
        {"id": "FID", "header": "Family", "cellType": "link", "hrefField": "_href",
         "sortable": True},
        {"id": "founder", "header": "Founder", "sortable": True},
        {"id": "status", "header": "Status", "cellType": "badge_list", "sortable": True},
        {"id": "mtcn", "header": "mtCN", "sortable": True,
         "sorting": "numerical"},
        {"id": "depth", "header": "chrM depth", "cellType": "number", "sortable": True,
         "sorting": "numerical"},
        {"id": "floor", "header": "Floor"},
        {"id": "haplogroup", "header": "Haplogroup", "sortable": True},
        {"id": "haplogroup_quality", "header": "Quality", "sortable": True,
         "sorting": "numerical"},
        {"id": "contamination", "header": "Contamination"},
        {"id": "n_hom", "header": "HOM", "cellType": "number", "sortable": True,
         "sorting": "numerical"},
        {"id": "n_het", "header": "HET", "cellType": "number", "sortable": True,
         "sorting": "numerical"},
    ]  # fmt: skip
    if show_low:
        columns.append(_LOW_SAMPLE_COLUMN)
    columns += [
        {"id": "maternal", "header": "Maternal line", "cellType": "badge_list"},
        {"id": "sibling_mismatch", "header": "Sibling mismatch"},
    ]
    return columns


def _site_columns(show_low: bool) -> List[Dict[str, Any]]:
    columns: List[Dict[str, Any]] = [
        {"id": "variant", "header": "Variant", "sortable": True, "sortField": "_pos",
         "sorting": "numerical"},
        {"id": "variant_type", "header": "Type", "sortable": True},
        {"id": "gene", "header": "Gene", "sortable": True},
        {"id": "locus_class", "header": "Class", "sortable": True},
        {"id": "region", "header": "Region", "sortable": True},
        {"id": "n_samples", "header": "Samples", "cellType": "number",
         "sortable": True, "sorting": "numerical"},
        {"id": "hom", "header": "HOM AC/AN", "sortable": True, "sortField": "_hom_ac",
         "sorting": "numerical"},
        {"id": "het", "header": "HET AC/AN", "sortable": True, "sortField": "_het_ac",
         "sorting": "numerical"},
    ]  # fmt: skip
    if show_low:
        columns.append({"id": "low_ac", "header": "LOW AC", "cellType": "number",
                        "sortable": True, "sorting": "numerical"})  # fmt: skip
    columns += [
        {"id": "max_het_level", "header": "Max HET", "sortable": True,
         "sortField": "_max_het", "sorting": "numerical"},
        {"id": "founders_hom", "header": "Founders HOM"},
        {"id": "founders_het", "header": "Founders HET"},
        {"id": "flags", "header": "Flags", "cellType": "badge_list"},
        {"id": "note", "header": "Greyed"},
    ]  # fmt: skip
    return columns


_ARTEFACT_COLUMNS: List[Dict[str, Any]] = [
    {"id": "variant", "header": "Variant", "sortable": True, "sortField": "_pos",
     "sorting": "numerical"},
    {"id": "low_carriers", "header": "Low-level carriers", "cellType": "number",
     "sortable": True, "sorting": "numerical"},
    {"id": "usable_samples", "header": "Usable samples", "cellType": "number"},
    {"id": "share", "header": "Share", "sortable": True, "sortField": "_share",
     "sorting": "numerical"},
    {"id": "numt_rho", "header": "ρ with 1/(1+mtCN)", "sortable": True,
     "sorting": "numerical"},
    {"id": "reason", "header": "Reason"},
]  # fmt: skip


def _keys(filtered_state: Dict[str, Any]) -> Set[Tuple[str, str]]:
    return {
        (ind.get("FID") or "", ind.get("Sample ID") or "")
        for ind in filtered_state["individuals"]
        if ind.get("Sample ID")
    }


def _ids(columns: List[Dict[str, Any]]) -> List[str]:
    return [c["id"] for c in columns]


def render_cohort_mt_tab(
    store: Any,
    cohort: Any,
    filtered_state: Dict[str, Any],
    refreshers: List[Callable[[], None]],
) -> None:
    """Render the cohort MT panel; the samples follow the individuals filter."""
    curator = can_write()
    state: Dict[str, Any] = {
        "data": None,
        "loading": True,
        "label": None,
        "show_low": False,
        "gene": "",
        "region": "",
        "locus_class": "",
        "heteroplasmic_only": False,
        "hide_greyed": False,
    }

    def samples() -> List[Dict[str, Any]]:
        data: Optional[MitoCohort] = state["data"]
        if data is None:
            return []
        return cohort_sample_rows(
            data.samples, _keys(filtered_state), cohort.name, curator
        )

    def sites() -> List[Dict[str, Any]]:
        data: Optional[MitoCohort] = state["data"]
        if data is None:
            return []
        return site_rows(
            data.sites,
            show_low=state["show_low"],
            gene=state["gene"],
            region=state["region"],
            locus_class=state["locus_class"],
            heteroplasmic_only=state["heteroplasmic_only"],
            hide_greyed=state["hide_greyed"],
        )

    def artefacts() -> List[Dict[str, Any]]:
        data: Optional[MitoCohort] = state["data"]
        return artefact_rows(data.artefacts) if data is not None else []

    def filename(kind: Optional[str], ext: str = "tsv") -> Callable[[], str]:
        return lambda: export_filename(
            cohort.name, "mt", kind, tag=state["label"], ext=ext
        )

    with ui.card().classes("w-full"):
        with ui.row().classes("items-center gap-2 w-full"):
            ui.label("Mitochondrial DNA").classes("text-lg font-semibold text-blue-700")
            provenance = ui.label("").classes("text-xs text-gray-500")
            ui.space()

            def on_low(e: Any) -> None:
                state["show_low"] = bool(e.value)
                samples_body.refresh()
                sites_body.refresh()

            ui.switch("Show LOW tier (1–5%)", value=False, on_change=on_low).props(
                "dense"
            ).tooltip(
                "Calls between 1% and 5%, above the floor: uncalibrated until the"
                " trio calibration, used by no analysis"
            ).mark("cohort-mt-show-low")
            download_button(
                [
                    Download("samples", "Samples (shown)", filename("samples"),
                             lambda: rows_to_tsv(samples(), _ids(_sample_columns(state["show_low"])))),
                    Download("sites", "Sites (shown)", filename("sites"),
                             lambda: rows_to_tsv(sites(), _ids(_site_columns(state["show_low"])))),
                    Download("artefacts", "Artefact sites", filename("artefacts"),
                             lambda: rows_to_tsv(artefacts(), _ids(_ARTEFACT_COLUMNS))),
                ],
                mark="download-mt",
                zip_filename=filename(None, "zip"),
            )  # fmt: skip

        @ui.refreshable
        def samples_body() -> None:
            if state["loading"]:
                with ui.row().classes("items-center gap-2 p-4"):
                    ui.spinner(size="md")
                    ui.label("Loading mtDNA results…").classes("text-gray-500")
                return
            if state["data"] is None:
                ui.label("No cohort-level mito results").classes("text-gray-500 italic")
                return
            rows = samples()
            ui.label("Samples").classes("text-md font-semibold mt-2")
            with ui.row().classes("items-center gap-2").mark("cohort-mt-statuses"):
                ui.label(f"{len(rows)} samples:").classes("text-sm")
                raw = [
                    r for r in state["data"].samples
                    if (r.get("family_id") or "", r.get("sample") or "")
                    in _keys(filtered_state)
                ]  # fmt: skip
                for code, n in status_counts(raw).items():
                    info = status_info(code)
                    chip = ui.label(f"{n} {info['label']}").classes(
                        "text-xs text-white rounded px-2 py-0.5"
                    )
                    chip.style(f"background-color: {info['color']}")
                    if info["meaning"]:
                        chip.tooltip(info["meaning"])
            with ui.element("div").classes("w-full").mark("cohort-mt-samples"):
                DataTable(
                    columns=_sample_columns(state["show_low"]),
                    rows=rows,
                    row_key="key",
                    pagination={"rowsPerPage": 20},
                )
            ui.label(
                "Greyed: a cell line, contaminated or hypermutated sample, whose"
                " heteroplasmies and copy number are not interpretable."
            ).classes("text-xs text-gray-500")

        samples_body()

        @ui.refreshable
        def site_controls() -> None:
            if state["data"] is None:
                return
            ui.label("Sites").classes("text-md font-semibold mt-4")
            with ui.row().classes("items-center gap-3 w-full flex-wrap"):

                def on_gene(e: Any) -> None:
                    state["gene"] = e.value or ""
                    sites_body.refresh()

                def on_select(key: str) -> Callable[[Any], None]:
                    def handler(e: Any) -> None:
                        state[key] = e.value or ""
                        sites_body.refresh()

                    return handler

                def on_switch(key: str) -> Callable[[Any], None]:
                    def handler(e: Any) -> None:
                        state[key] = bool(e.value)
                        sites_body.refresh()

                    return handler

                ui.input(
                    "Gene or position", value=state["gene"], on_change=on_gene
                ).props("outlined dense clearable debounce=300").classes("w-44").mark(
                    "cohort-mt-gene"
                )
                ui.select(
                    {"": "Any region", "control": "Control", "coding": "Coding"},
                    value=state["region"],
                    label="Region",
                    on_change=on_select("region"),
                ).props("outlined dense").classes("w-36").mark("cohort-mt-region")
                ui.select(
                    {"": "Any class", **{k: k for k in LOCUS_CLASSES}},
                    value=state["locus_class"],
                    label="Class",
                    on_change=on_select("locus_class"),
                ).props("outlined dense").classes("w-36").mark("cohort-mt-class")
                ui.switch(
                    "Heteroplasmic only",
                    value=state["heteroplasmic_only"],
                    on_change=on_switch("heteroplasmic_only"),
                ).props("dense").mark("cohort-mt-het-only")
                ui.switch(
                    "Hide greyed sites",
                    value=state["hide_greyed"],
                    on_change=on_switch("hide_greyed"),
                ).props("dense").tooltip(
                    "Sites on the learned artefact list, NUMT-like or with low read support"
                ).mark("cohort-mt-hide-greyed")

        site_controls()

        @ui.refreshable
        def sites_body() -> None:
            if state["data"] is None:
                return
            rows = sites()
            ui.label(f"{len(rows)} sites").classes("text-xs text-gray-600")
            with ui.element("div").classes("w-full").mark("cohort-mt-sites"):
                DataTable(
                    columns=_site_columns(state["show_low"]),
                    rows=rows,
                    row_key="key",
                    pagination={"rowsPerPage": 25},
                )
            ui.label(
                "AC/AN over the cohort's samples; Founders over its founders. Greyed:"
                " artefact, NUMT-like or low-support sites. Nothing here is a"
                " classification."
            ).classes("text-xs text-gray-500")

        sites_body()

        @ui.refreshable
        def artefacts_body() -> None:
            if state["data"] is None:
                return
            rows = artefacts()
            with (
                ui.expansion(f"Learned artefact sites ({len(rows)})")
                .classes("w-full mt-2")
                .mark("cohort-mt-artefacts")
            ):
                ui.label(
                    "Sites at a low level in many samples, whose level follows"
                    " 1/(1+mtCN) across samples: reads from nuclear copies (NUMTs)."
                    " The next run flags them in every sample."
                ).classes("text-xs text-gray-600")
                if rows:
                    DataTable(
                        columns=_ARTEFACT_COLUMNS,
                        rows=rows,
                        row_key="key",
                        pagination={"rowsPerPage": 20},
                    )
                else:
                    ui.label("None learned.").classes("text-gray-500 italic text-sm")

        artefacts_body()

    async def load() -> None:
        try:
            data = await asyncio.to_thread(load_cohort_mito, cohort)
        except Exception:
            logger.warning(
                "Failed to read the mito tables of %s", cohort.name, exc_info=True
            )
            data = None
        state.update(data=data, loading=False)
        state["label"] = data.label if data is not None else None
        provenance.text = f"mito step · {data.label}" if data is not None else ""
        samples_body.refresh()
        site_controls.refresh()
        sites_body.refresh()
        artefacts_body.refresh()

    refreshers.append(samples_body.refresh)
    ui.timer(0.05, load, once=True)
