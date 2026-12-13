"""Cohort-wide De novo QC tab: the ``denovo`` step's per-child QC and flags.

The candidates themselves, and the genes they hit in several families, are
the SNVs/Indels tab's (``cohort_snvs_tab.py``).

Follows the filters of the individuals table: the children shown are those
the filters leave, and every count, chart and table is theirs. From top:

1. the cohort against the literature (``references`` in ``config/denovo.yaml``);
2. strict candidates per callable Gb per child, with the published rate and the
   QC range; paternal share and transitions per child;
3. the children's QC table, linked to their family's De novo sub-tab;
4. the flags: how many candidates each marks, and what curators said of them;
5. curated de novo calls the strict set loses, or the candidates lack.

The cohort tables and the curation files are read off-thread, and the
per-child rows and the candidates as dicts are built then, once: on
dataset_paper (665 children, 125,000 candidates) building them again took
0.8 s of every filter change, on the event loop. What a filter change
recomputes (the children and candidates shown, the summary, the flags and
the curation check) runs off-thread too, the latest change winning.
"""

from __future__ import annotations

import asyncio
import logging
from typing import Any, Callable, Dict, List, Optional, Set, Tuple

from nicegui import background_tasks, ui

from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.utils import denovo, denovo_plots
from genetics_viz.utils.auth import can_write
from genetics_viz.utils.denovo import probe_cohort_denovo
from genetics_viz.utils.export import export_filename, rows_to_tsv

logger = logging.getLogger(__name__)

__all__ = ["probe_cohort_denovo", "render_cohort_denovo_tab"]

_NUM = {"sortable": True, "sorting": "numerical"}

_CHILD_EXPORT = [
    "FID", "child", "father", "mother", "sex", "qc", "n_candidates", "n_strict",
    "n_strict_snv", "n_strict_indel", "rate_per_gb", "snv_per_gb", "indel_per_gb",
    "indel_share", "ti_fraction", "n_phased", "paternal_share", "n_parent_alt",
    "n_child_mosaic", "n_sib_shared", "n_sib_shared_strict", "callable_gb",
    "callable_status", "qc_low", "qc_high", "qc_reference", "sampleqc_flags",
    "seq_class", "genomeqc_flags", "qc_flags", "n_phased_strict_snv",
    "paternal_share_snv", "paternal_p", "spectrum_cosine", "expected_germline_share",
    "indel_per_snv", "indel_1bp_share",
]  # fmt: skip


def _box() -> ui.element:
    """A block box the table can scroll inside (see cohort_roh_tab)."""
    return ui.element("div").classes("w-full min-w-0")


def _keys(filtered_state: Dict[str, Any]) -> Set[Tuple[str, str]]:
    return {
        (str(ind.get("FID")), str(ind["Sample ID"]))
        for ind in filtered_state.get("individuals", [])
        if ind.get("Sample ID")
    }


def _family_link(cohort: Any, extra: str = "") -> str:
    return f"/cohort/{cohort.name}/family/{{FID}}?tab=snvs&wcfg=denovo{extra}"


def _load(cohort: Any, data_dir: Any, label: Optional[str]) -> Dict[str, Any]:
    """Blocking: the cohort tables and the curation of their families."""
    data = denovo.load_cohort_denovo(cohort, label)
    if data is None:
        return {"data": None}
    families = (
        {str(f) for f in data.dnm["family_id"].to_list()} if len(data.dnm) else set()
    )
    curation = denovo.load_curation(data_dir, families)
    rows = data.rows()
    return {
        "data": data,
        "curation": curation,
        "families": families,
        "children": denovo.child_rows(data),
        "rows": rows,
        "row_keys": [(str(r.get("family_id")), str(r.get("child"))) for r in rows],
    }


def _view(
    loaded: Dict[str, Any], keys: Set[Tuple[str, str]], show_curation: bool
) -> Dict[str, Any]:
    """Blocking: what the tab shows for the children in ``keys``."""
    children = [c for c in loaded["children"] if (c["FID"], c["child"]) in keys]
    wanted = {(c["FID"], c["child"]) for c in children}
    candidates = [r for r, k in zip(loaded["rows"], loaded["row_keys"]) if k in wanted]
    # Cell lines' strict candidates are mostly somatic: they stay in the
    # charts and the table, not in the comparison with the literature (the
    # pipeline leaves them out of its reference too).
    germline = [c for c in children if not c["cell_line"]]
    curation = loaded.get("curation") if show_curation else None
    view: Dict[str, Any] = {
        "children": children,
        "candidates": candidates,
        "cell_lines": [c for c in children if c["cell_line"]],
        "summary": denovo.cohort_summary(germline),
        "flags": denovo.flag_summary(candidates, curation),
        "curation": None,
    }
    if curation is not None:
        view["curation"] = _curation_view(candidates, curation, loaded["families"])
    return view


def _curation_view(
    candidates: List[Dict[str, Any]], curation: denovo.Curation, families: Set[str]
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """The curation issues of the shown children, and strict vs curation."""
    shown_families = {str(r.get("family_id")) for r in candidates}
    shown_keys = {(str(r.get("family_id")), str(r.get("child"))) for r in candidates}
    issues = [
        r
        for r in denovo.curation_check(candidates, curation, families & shown_families)
        if (r["FID"], r["sample"]) in shown_keys or r["problem"] == "missing"
    ]
    return issues, denovo.strict_vs_curation(candidates, curation)


def render_cohort_denovo_tab(
    store: Any,
    cohort: Any,
    filtered_state: Dict[str, Any],
    refreshers: List[Callable[[], None]],
) -> None:
    """Render the cohort-wide De novo tab."""
    directory = denovo.get_cohort_denovo_dir(cohort)
    labels = denovo.find_denovo_labels(directory, cohort.name)
    if not labels:
        ui.label(f"No cohort-level denovo results in: {directory}").classes(
            "text-gray-500 italic"
        )
        return
    show_curation = can_write()
    state: Dict[str, Any] = {
        "label": labels[0],
        "loaded": None,
        "loading": True,
        "view": None,
        "run": 0,
    }

    async def load() -> None:
        state["loading"] = True
        label = state["label"]
        try:
            loaded = await asyncio.to_thread(_load, cohort, store.data_dir, label)
        except Exception:
            logger.warning(
                "Failed to read the denovo tables of %s", cohort.name, exc_info=True
            )
            loaded = {"data": None}
        if label != state["label"]:
            return
        state.update(loaded=loaded)
        await recompute()

    async def recompute() -> None:
        """The view of the children the filters leave, off the event loop."""
        loaded = state["loaded"]
        if loaded is None:
            return  # still reading: the load recomputes when done
        state["run"] += 1
        run = state["run"]
        view = None
        if loaded and loaded.get("data") is not None and loaded["data"].qc is not None:
            try:
                view = await asyncio.to_thread(
                    _view, loaded, _keys(filtered_state), show_curation
                )
            except Exception:
                logger.warning(
                    "Cannot summarise the denovo tables of %s",
                    cohort.name,
                    exc_info=True,
                )
        if run != state["run"]:
            return  # a newer change is on its way
        state.update(view=view, loading=False)
        render_body.refresh()

    def refresh() -> None:
        background_tasks.create(recompute(), name="cohort-denovo")

    with ui.card().classes("w-full min-w-0"):
        with ui.row().classes("items-center gap-2 w-full"):
            ui.label("De novo QC").classes("text-lg font-semibold text-blue-700")
            ui.label(f"denovo step · {labels[0] if len(labels) == 1 else ''}").classes(
                "text-xs text-gray-500"
            )
            ui.space()

            def export_children() -> str:
                if not state["view"]:
                    return ""
                return rows_to_tsv(state["view"]["children"], _CHILD_EXPORT)

            download_button(
                [
                    Download(
                        "children",
                        "Per-child QC of the children shown",
                        lambda: export_filename(
                            cohort.name, "denovo", "children", tag=state["label"]
                        ),
                        export_children,
                    ),
                ],
                mark="download-denovo",
            )

        if len(labels) > 1:

            def on_label(e: Any) -> None:
                state.update(label=e.value, loaded=None, loading=True, view=None)
                render_body.refresh()
                ui.timer(0.05, load, once=True)

            ui.select(
                options=labels, value=labels[0], label="Label", on_change=on_label
            ).props("outlined dense").classes("w-64 mb-2")

        @ui.refreshable
        def render_body() -> None:
            if state["loading"]:
                with ui.row().classes("items-center gap-2"):
                    ui.spinner(size="sm")
                    ui.label("Reading the cohort's de novo tables…").classes(
                        "text-xs text-gray-500"
                    )
                return
            loaded = state["loaded"] or {}
            data = loaded.get("data")
            view = state["view"]
            if data is None or data.qc is None or view is None:
                ui.label(
                    f"No cohort de novo tables for label {state['label']}"
                ).classes("text-gray-500 italic")
                return
            children, candidates = view["children"], view["candidates"]
            if not children:
                ui.label(
                    "No child with de novo results among the individuals shown"
                ).classes("text-gray-500 italic")
                return
            cell_lines, summary = view["cell_lines"], view["summary"]
            masks = data.meta.get("masks")
            ui.label(
                f"{len(children)} children shown, {len(candidates):,} candidates,"
                f" {summary['n_strict']:,} strict on the autosomes"
                f" ({summary['n_snv']:,} SNVs, {summary['n_indel']:,} indels)"
                + (
                    f" without the {len(cell_lines)} cell-line"
                    f" child{'ren' if len(cell_lines) > 1 else ''}"
                    f" ({', '.join(c['child'] for c in cell_lines)}), left out of"
                    " the comparison with the literature"
                    if cell_lines
                    else ""
                )
                + "."
                + (f" Masks {masks}." if masks else "")
                + f" Median callable unmasked genome {summary['callable_gb_median'] or 0:.2f} Gb."
            ).classes("text-xs text-gray-500").mark("denovo-cohort-note")

            _render_references(summary)

            with ui.row().classes("w-full gap-4 no-wrap mt-2"):
                ui.echart(denovo_plots.rate_option(children)).classes(
                    "flex-1 min-w-0"
                ).style("height: 380px").mark("denovo-rate-chart")
                ui.echart(denovo_plots.shares_option(children)).classes(
                    "flex-1 min-w-0"
                ).style("height: 380px").mark("denovo-shares-chart")

            _render_children(cohort, children)

            flags = view["flags"]
            ui.label("Flags").classes("text-base font-semibold text-blue-700 mt-4")
            with ui.row().classes("w-full gap-4 no-wrap"):
                ui.echart(denovo_plots.flags_option(flags, len(candidates))).classes(
                    "w-[34%] min-w-0 shrink-0"
                ).style(f"height: {120 + 26 * len(flags)}px").mark("denovo-flags-chart")
                with _box():
                    _render_flag_table(flags, show_curation)

            if view["curation"] is not None:
                _render_curation(cohort, *view["curation"])

        render_body()
        refreshers.append(refresh)
        ui.timer(0.05, load, once=True)


def _fmt(fmt: str, value: Any) -> str:
    if value is None or not fmt:
        return "–"
    try:
        return fmt.format(value)
    except (ValueError, TypeError):
        return str(value)


def _render_references(summary: Dict[str, Any]) -> None:
    """This cohort beside the published values, one metric per line."""
    ui.label("Against the literature").classes(
        "text-base font-semibold text-blue-700 mt-2"
    )
    with (
        ui.element("div")
        .classes("grid gap-x-4 gap-y-1 text-sm w-full items-baseline")
        .style(
            "grid-template-columns: minmax(12rem, 20rem) minmax(6rem, 8rem) minmax(10rem, 14rem) minmax(0, 1fr)"
        )
        .mark("denovo-references")
    ):
        for h in ("Metric", "Shown children", "Literature", "Source"):
            ui.label(h).classes("text-xs font-semibold text-gray-500")
        for ref in denovo.REFERENCES:
            label = ui.label(ref["label"])
            if ref.get("note"):
                label.classes("underline decoration-dotted cursor-help").tooltip(
                    ref["note"]
                )
            ui.label(_fmt(ref.get("format", ""), summary.get(ref["metric"]))).classes(
                "font-semibold"
            )
            ui.label(ref["literature"])
            ui.label(ref["source"]).classes("text-xs text-gray-600")
    ui.label(
        "Rates are per child per Gb of callable, unmasked haploid sequence (2 × μ);"
        " the masks leave out a fifth of the genome, where the true rate is higher,"
        " so the published figures are a slight upper bound here. Medians over the"
        " children shown; shares pooled."
    ).classes("text-xs text-gray-500")


def _render_children(cohort: Any, children: List[Dict[str, Any]]) -> None:
    ui.label("Children").classes("text-base font-semibold text-blue-700 mt-4")
    rows = sorted(
        children,
        key=lambda c: (c["qc"] == "ok" and not c["qc_flags"], -(c["rate_per_gb"] or 0)),
    )
    with _box():
        DataTable(
            columns=[
                {
                    "id": "child",
                    "header": "Child",
                    "sortable": True,
                    "filter": {"type": "text"},
                },
                {
                    "id": "FID",
                    "header": "Family",
                    "cellType": "link",
                    "href": _family_link(cohort),
                    "sortable": True,
                },
                {
                    "id": "qc",
                    "header": "QC",
                    "cellType": "badge_list",
                    "badgesField": "QcBadges",
                    "sortable": True,
                },
                {"id": "n_candidates", "header": "Candidates", **_NUM},
                {"id": "n_strict", "header": "Strict", **_NUM},
                {"id": "n_strict_snv", "header": "SNVs", **_NUM},
                {"id": "n_strict_indel", "header": "Indels", **_NUM},
                {"id": "rate_per_gb", "header": "Per Gb", **_NUM},
                {"id": "ti_fraction", "header": "Ti", **_NUM},
                {"id": "n_phased", "header": "Phased", **_NUM},
                {"id": "paternal_share", "header": "Paternal", **_NUM},
                {"id": "n_parent_alt", "header": "Parent alt", **_NUM},
                {"id": "n_child_mosaic", "header": "Mosaic?", **_NUM},
                {"id": "n_sib_shared", "header": "Sib. shared", **_NUM},
                {"id": "callable_gb", "header": "Callable Gb", **_NUM},
                {"id": "expected_germline_share", "header": "Germline share", **_NUM},
                {"id": "paternal_p", "header": "Paternal p", **_NUM},
                {"id": "spectrum_cosine", "header": "Spectrum cos.", **_NUM},
                {
                    "id": "qc_flags",
                    "header": "QC flags",
                    "cellType": "badge_list",
                    "badgesField": "QcFlagBadges",
                    "sortable": True,
                },
                {
                    "id": "seq_class",
                    "header": "Class",
                    "cellType": "badge_list",
                    "badgesField": "SeqClassBadges",
                    "sortable": True,
                },
                {"id": "sampleqc_flags", "header": "Sample QC flags", "sortable": True},
            ],  # fmt: skip
            rows=rows,
            row_key="id",
            pagination={"rowsPerPage": 15},
        )
    ui.label(
        "Strict, SNVs, Indels, Per Gb, Ti and Paternal: strict candidates on the"
        " autosomes (Paternal: share of the phased ones). Parent alt, Mosaic? and"
        " Sib. shared: candidates carrying the flag, strict or not. QC: the"
        " pipeline's verdict on the strict rate, against the children of the same"
        " class (read length and library) when the cohort has a genome QC."
        " Germline share, Paternal p and Spectrum cos.: the pipeline's checks of"
        " whether the strict SNVs are germline (paternal share against the"
        " reference's, about 0.77; spectrum against the reference's)."
    ).classes("text-xs text-gray-500")


def _render_flag_table(flags: List[Dict[str, Any]], show_curation: bool) -> None:
    columns: List[Dict[str, Any]] = [
        {"id": "flag", "header": "Flag", "cellType": "badge_list", "badgesField": "FlagBadges", "sortable": True},
        {"id": "category", "header": "Category", "sortable": True},
        {"id": "n", "header": "Candidates", **_NUM},
        {"id": "share", "header": "Share", **_NUM},
        {"id": "alone", "header": "Only flag", **_NUM},
    ]  # fmt: skip
    if show_curation:
        columns += [
            {"id": "present", "header": "Validated de novo", **_NUM},
            {"id": "absent", "header": "Validated absent", **_NUM},
            {"id": "diagnosed", "header": "Diagnostic", **_NUM},
        ]
    DataTable(columns=columns, rows=flags, row_key="id", pagination={"rowsPerPage": 20})
    if show_curation:
        ui.label(
            "Validated de novo: present without an inherited mode. A flag that marks"
            " validated de novo calls costs real ones when it hides them."
        ).classes("text-xs text-gray-500")


def _render_curation(
    cohort: Any, issues: List[Dict[str, Any]], table: Dict[str, Any]
) -> None:
    ui.label("Curation against the strict set").classes(
        "text-base font-semibold text-blue-700 mt-4"
    )
    yes, no = table.get("yes", {}), table.get("no", {})
    ui.label(
        f"Validated candidates: strict {yes.get('present', 0)} de novo,"
        f" {yes.get('absent', 0)} absent; flagged {no.get('present', 0)} de novo,"
        f" {no.get('absent', 0)} absent."
    ).classes("text-sm").mark("denovo-curation-summary")
    if not issues:
        ui.label(
            "No curated de novo call is hidden by the strict set or missing from"
            " the candidates."
        ).classes("text-sm text-green-800").mark("denovo-curation-ok")
        return
    for r in issues:
        r["problem_label"] = (
            "Not strict" if r["problem"] == "hidden" else "Not a candidate"
        )
    with _box():
        DataTable(
            columns=[
                {"id": "problem_label", "header": "Problem", "sortable": True},
                {"id": "sample", "header": "Sample", "sortable": True},
                {
                    "id": "FID",
                    "header": "Family",
                    "cellType": "link",
                    "href": _family_link(cohort, "&wdm=all"),
                    "sortable": True,
                },
                {
                    "id": "Variant",
                    "header": "Variant",
                    "sortable": True,
                    "sorting": "genomic",
                },
                {"id": "genes", "header": "Genes", "sortable": True},
                {"id": "validation", "header": "Validation", "sortable": True},
                {"id": "inheritance", "header": "Inheritance", "sortable": True},
                {"id": "diagnostic", "header": "Diagnostic", "sortable": True},
                {
                    "id": "flags",
                    "header": "Flags",
                    "cellType": "badge_list",
                    "badgesField": "FlagBadges",
                },
            ],  # fmt: skip
            rows=issues,
            row_key="id",
            pagination={"rowsPerPage": 10},
        )
    ui.label(
        "Not strict: a candidate validated present without an inherited mode, or with"
        " a diagnostic, that a flag keeps out of the strict set. Not a candidate: a"
        " validation saying de novo with no row in the Wombat de novo table."
    ).classes("text-xs text-gray-500")
