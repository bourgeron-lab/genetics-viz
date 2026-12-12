"""Cohort-wide MEI tab: the ``mei`` step's insertions across the families.

The cohort's candidates table is read off-thread (cached on the file's stat),
then filtered on the raw rows for the individuals the cohort filters leave
and the presets and Filters card the family sub-tab has. Display rows (gene
badges, curation) are built only for what is shown, at most
:data:`MAX_ROWS`, the first in the table's own order (gene tier before the
pipeline's score): a cohort of a thousand genomes holds over a million
insertions. Genes hit in two or more families come first. A row opens the
same review as on the family page.
"""

from __future__ import annotations

import asyncio
import logging
from typing import Any, Callable, Dict, List, Set, Tuple

from nicegui import ui

from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.mei_dialog import show_mei_dialog
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.pages.cohort.components.mei_tab import (
    COLUMNS,
    FilterPanel,
    add_curation,
    make_columns,
    relations,
    render_legend,
    render_noisy,
)
from genetics_viz.utils import mei
from genetics_viz.utils.export import export_filename, rows_to_tsv
from genetics_viz.utils.gene_scoring import build_gene_badges, get_gene_scorer
from genetics_viz.utils.validation_status import filter_by_status

logger = logging.getLogger(__name__)

__all__ = ["probe_cohort_mei", "render_cohort_mei_tab"]

#: Rows built and shown at most; past it, the best by the pipeline's score.
MAX_ROWS = 5000

_NUM = {"sortable": True, "sorting": "numerical"}
_GENE_EXPORT = [
    "gene", "n_families", "n_samples", "n_insertions", "families", "consequences",
]  # fmt: skip


def probe_cohort_mei(cohort: Any) -> bool:
    return mei.probe_cohort_mei(cohort)


def _keys(filtered_state: Dict[str, Any]) -> Set[Tuple[str, str]]:
    return {
        (str(ind.get("FID") or ""), str(ind["Sample ID"]))
        for ind in filtered_state.get("individuals", [])
        if ind.get("Sample ID")
    }


def _load(cohort: Any) -> Dict[str, Any]:
    """Blocking: the raw rows and the pedigree's families and relations."""
    label = mei.pick_label(cohort)
    path = mei.candidates_path(cohort, label)
    family_of: Dict[str, str] = {}
    relation_of: Dict[str, str] = {}
    members_of: Dict[str, List[str]] = {}
    for fid in cohort.families:
        members = cohort.get_family_members(fid)
        ids = [m["Sample ID"] for m in members if m.get("Sample ID")]
        members_of[fid] = ids
        for sid in ids:
            family_of[sid] = fid
        relation_of.update(relations(members))
    raw = mei.read_candidates(path)
    noisy = mei.read_noisy(mei.samples_path(cohort, label))
    flagged = sorted({r["sample"] for r in raw if r.get("sample_flag")} | set(noisy))
    return {
        "label": label,
        "path": path,
        "raw": raw,
        "noisy": [(s, noisy.get(s)) for s in flagged],
        "family_of": family_of,
        "relation_of": relation_of,
        "members_of": members_of,
    }


def _gene_columns() -> List[Dict[str, Any]]:
    return [
        {
            "id": "gene",
            "header": "Gene",
            "cellType": "gene_badge",
            "badgesField": "gene_badges",
            "sortable": True,
        },
        {"id": "n_families", "header": "Families", **_NUM},
        {"id": "n_samples", "header": "Carriers", **_NUM},
        {"id": "n_insertions", "header": "Insertions", **_NUM},
        {"id": "families", "header": "Family IDs", "sortable": True},
        {"id": "consequences", "header": "Consequences", "sortable": True},
    ]


def render_cohort_mei_tab(
    store: Any,
    cohort: Any,
    filtered_state: Dict[str, Any],
    refreshers: List[Callable[[], None]],
) -> None:
    """Render the cohort-wide MEI tab."""
    if not probe_cohort_mei(cohort):
        ui.label("No cohort MEI table (ghfc-ngs mei step)").classes(
            "text-gray-500 italic"
        )
        return
    scorer = get_gene_scorer()  # reads the user's storage: on the event loop
    data_dir = store.data_dir
    state: Dict[str, Any] = {"loaded": None, "shown": ([], [], 0)}
    filters = mei.MeiFilters.preset(mei.default_preset())
    shown_cols = {"value": [c for c, _, on in COLUMNS if on]}
    anchor = ui.element("div")  # the review dialog, outside the refreshable

    def compute() -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], int]:
        """The rows shown, the recurrent genes and how many rows matched."""
        loaded = state["loaded"]
        if not loaded:
            return [], [], 0
        family_of = loaded["family_of"]
        keys = _keys(filtered_state)
        samples = {s for fid, s in keys if family_of.get(s) == fid}
        kept = mei.apply_filters(
            loaded["raw"],
            filters,
            samples=samples,
            gene_symbols=panel.gene_symbols(),
            resolve=scorer.resolve,
            loeuf_of=scorer.loeuf,
        )
        genes = mei.recurrent_genes(kept, family_of)
        for g in genes:
            g["gene_badges"] = build_gene_badges([g["gene"]], scorer)
            symbol = scorer.resolve(g["gene"])
            if symbol:
                g["gene_badges"][0]["label"] = symbol
        n_matched = len(kept)
        kept = mei.top_rows(kept, MAX_ROWS, scorer.rank, scorer.resolve)
        rows = mei.table_rows(kept, family_of, loaded["relation_of"])
        mei.add_gene_badges(rows, scorer)
        add_curation(rows, data_dir, None)
        rows = filter_by_status(rows, filters.validations)
        rows.sort(key=mei.sort_key)
        return rows, genes, n_matched

    def refresh() -> None:
        state["shown"] = compute()
        render_body.refresh()

    panel = FilterPanel(filters, data_dir, scorer, refresh, mark="cohort-mei")

    async def load() -> None:
        try:
            state["loaded"] = await asyncio.to_thread(_load, cohort)
        except Exception as e:
            logger.warning(
                "Cannot read the MEI table of %s", cohort.name, exc_info=True
            )
            state["loaded"] = {"error": str(e)}
            render_body.refresh()
            return
        refresh()

    def open_review(row: Dict[str, Any]) -> None:
        loaded = state["loaded"]
        fid = row.get("FID")
        if not fid:
            ui.notify("This sample is in no family of the pedigree", type="warning")
            return
        members = loaded["members_of"].get(fid, [])
        family_rows = mei.table_rows(
            [r for r in loaded["raw"] if r["sample"] in set(members)],
            loaded["family_of"],
            loaded["relation_of"],
        )
        show_mei_dialog(
            anchor,
            data_dir,
            fid,
            row,
            label=loaded["label"],
            members=members,
            relation_of=loaded["relation_of"],
            family_rows=family_rows,
            on_saved=refresh,
        )

    with ui.card().classes("w-full min-w-0"):
        with ui.row().classes("items-center gap-2 w-full"):
            ui.label("Mobile element insertions (MEGAnE)").classes(
                "text-lg font-semibold text-blue-700"
            )
            ui.label("of the individuals shown (mei step)").classes(
                "text-xs text-gray-500"
            )
            ui.space()

            def label() -> str:
                return (state["loaded"] or {}).get("label") or ""

            download_button(
                [
                    Download(
                        "insertions",
                        "The insertions shown, with every column",
                        lambda: export_filename(
                            cohort.name, "mei", "insertions", tag=label()
                        ),
                        lambda: rows_to_tsv(state["shown"][0], mei.export_columns()),
                    ),
                    Download(
                        "genes",
                        "Genes hit in two or more families",
                        lambda: export_filename(
                            cohort.name, "mei", "recurrent_genes", tag=label()
                        ),
                        lambda: rows_to_tsv(state["shown"][1], _GENE_EXPORT),
                    ),
                ],
                mark="download-cohort-mei",
            )
        render_legend(scorer)
        panel.render()

        def on_row_action(e: Dict[str, Any]) -> None:
            sent = e.get("row", {}) or {}
            by_id = {r["id"]: r for r in state["shown"][0]}
            row = by_id.get(sent.get("id"))
            if row is not None:
                open_review(row)

        def columns() -> List[Dict[str, Any]]:
            cols = make_columns(shown_cols["value"], "view_mei")
            family = {
                "id": "FID",
                "header": "Family",
                "cellType": "link",
                "href": f"/cohort/{cohort.name}/family/{{FID}}?tab=svs&svtab=mei",
                "sortable": True,
            }
            return [cols[0], family, *cols[1:]]

        @ui.refreshable
        def render_body() -> None:
            loaded = state["loaded"]
            if loaded is None:
                with ui.row().classes("items-center gap-2"):
                    ui.spinner(size="sm")
                    ui.label("Reading the cohort's insertions…").classes(
                        "text-xs text-gray-500"
                    )
                return
            if "error" in loaded:
                ui.label(f"Error reading the MEI table: {loaded['error']}").classes(
                    "text-red-600"
                )
                return
            render_noisy(loaded.get("noisy") or [])
            rows, genes, n_matched = state["shown"]
            note = f"{n_matched:,} insertions match"
            if n_matched > MAX_ROWS:
                note += f"; the first {MAX_ROWS:,} in the table's order are listed"
            ui.label(
                f"{note}; {len(genes):,} gene{'s' if len(genes) != 1 else ''} hit in"
                " two or more families."
            ).classes("text-xs text-gray-500").mark("cohort-mei-note")
            ui.label("Genes hit in two or more families").classes(
                "text-base font-semibold text-blue-700 mt-2"
            )
            if genes:
                DataTable(
                    columns=_gene_columns(),
                    rows=genes,
                    row_key="gene",
                    pagination={"rowsPerPage": 10},
                )
            else:
                ui.label("No gene is hit in two families with these filters").classes(
                    "text-sm text-gray-500 italic"
                )
            ui.label("Insertions").classes("text-base font-semibold text-blue-700 mt-4")
            if rows:
                DataTable(
                    columns=columns(),
                    rows=rows,
                    row_key="_key",
                    pagination={"rowsPerPage": 25},
                    on_row_action=on_row_action,
                )
            else:
                ui.label("No insertion among the individuals shown").classes(
                    "text-sm text-gray-500 italic"
                )

        render_body()
        refreshers.append(refresh)
        ui.timer(0.05, load, once=True)
