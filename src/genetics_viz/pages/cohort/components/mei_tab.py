"""SVs tab, MEI sub-tab: the family's mobile element insertions (ghfc-ngs ``mei`` step).

The cohort's candidates table (:mod:`genetics_viz.utils.mei`) is read
off-thread and cut to the family's members, then filtered in Python: members
(the page's selection), presets and the Filters card (class, consequence,
subfamily age, transmission, frequency, masked regions, ClinVar sites,
genesets, validation). The filters are in the page link (``m…`` keys); a
review opens from ``meiv=<sample>:<chrom>:<pos>:<class>``.

Rows sort by a known pathogenic site first, then the gene's GeneTrek tier, the
consequence, rarity and the pipeline's score. A row opens the MEI review
(``components/mei_dialog.py``): IGV at the insertion, validation saved to
``validations/meis.tsv``, diagnostics to ``diagnostics/meis.tsv``.
"""

from __future__ import annotations

import asyncio
import logging
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

from nicegui import ui

from genetics_viz.components.diagnostic_loader import (
    add_diagnostic_status_to_row,
    load_diagnostic_map,
)
from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.filters import (
    create_geneset_filter_menu,
    create_validation_filter_menu,
)
from genetics_viz.components.mei_dialog import show_mei_dialog
from genetics_viz.components.page_link import PageLink
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.components.validation_loader import (
    add_validation_status_to_row,
    load_validation_map,
)
from genetics_viz.utils import mei
from genetics_viz.utils import mei_curation as mc
from genetics_viz.utils.export import export_filename, rows_to_tsv
from genetics_viz.utils.gene_scoring import get_gene_scorer, tier_legend_html
from genetics_viz.utils.genesets import geneset_sources, selected_symbols
from genetics_viz.utils.validation_status import FILTER_STATUSES, filter_by_status

logger = logging.getLogger(__name__)

#: (id, header, shown by default).
COLUMNS: List[Tuple[str, str, bool]] = [
    ("locus", "Locus", True),
    ("class", "Class", True),
    ("subfamily", "Subfamily", True),
    ("subfamily_age", "Age", True),
    ("sample", "Carrier", True),
    ("relation", "Member", True),
    ("sample_flag", "Library", True),
    ("gt", "GT", True),
    ("transmission", "Transmission", True),
    ("gene", "Gene", True),
    ("consequence", "Consequence", True),
    ("other_transcript", "Other transcript", True),
    ("location", "Location", True),
    ("splice_distance", "Splice distance", False),
    ("orientation", "Orientation", True),
    ("element_length", "Length", True),
    ("full_length", "Full length", True),
    ("tsd_length", "TSD (bp)", False),
    ("polya", "Poly(A)", False),
    ("gnomad_af", "gnomAD-SV AF", True),
    ("longread_af", "Long-read AF", True),
    ("internal_af", "Cohort AF", True),
    ("known_pathogenic", "ClinVar site", True),
    ("masked_text", "Masked", False),
    ("composite_score", "Pipeline score", False),
    ("transcript", "Transcript", False),
    ("me_strand", "Element strand", False),
    ("element_span", "Consensus span", False),
    ("cn_conf", "CN confidence", False),
    ("rescue", "Rescue", False),
    ("filter", "Filter", False),
    ("Validation", "Validation", True),
    ("Diagnostic", "Diagnostic", True),
]
NUMBER_COLUMNS = {
    "splice_distance", "element_length", "tsd_length", "gnomad_af", "longread_af",
    "internal_af", "composite_score",
}  # fmt: skip
BADGE_LIST_COLUMNS = {
    "sample_flag",
    "subfamily_age",
    "transmission",
    "consequence",
    "other_transcript",
    "known_pathogenic",
}


def relations(members: List[Dict[str, Any]]) -> Dict[str, str]:
    """``father`` / ``mother`` / ``child`` per member, from the pedigree."""
    fathers = {m.get("Father") for m in members}
    mothers = {m.get("Mother") for m in members}
    out: Dict[str, str] = {}
    for m in members:
        sid = m.get("Sample ID")
        if not sid:
            continue
        if sid in fathers:
            out[sid] = "father"
        elif sid in mothers:
            out[sid] = "mother"
        elif any(
            m.get(p) not in (None, "", "0", "-", "-9") for p in ("Father", "Mother")
        ):
            out[sid] = "child"
    return out


def make_columns(shown: List[str], action: str) -> List[Dict[str, Any]]:
    """The DataTable columns, an action column first."""
    cols: List[Dict[str, Any]] = [
        {
            "id": "actions",
            "header": "",
            "cellType": "action",
            "actionName": action,
            "actionIcon": "visibility",
            "actionColor": "#1976d2",
            "actionTooltip": "Review: reads, validation, diagnostic",
            "sortable": False,
        }
    ]
    for col, header, _ in COLUMNS:
        if col not in shown:
            continue
        c: Dict[str, Any] = {"id": col, "header": header, "sortable": True}
        if col == "locus":
            c["sorting"] = "genomic"
        elif col == "class":
            c.update(cellType="badge", colorField="_class_color")
        elif col == "gene":
            c.update(cellType="gene_badge", badgesField="gene_badges")
        elif col in BADGE_LIST_COLUMNS:
            c.update(cellType="badge_list", badgesField=f"{col}_badges")
        elif col == "Validation":
            c["cellType"] = "validation"
        elif col == "Diagnostic":
            c["cellType"] = "diagnostic"
        elif col in NUMBER_COLUMNS:
            c["cellType"] = "number"
        cols.append(c)
    return cols


def add_curation(
    rows: List[Dict[str, Any]], data_dir: Path, family_id: Optional[str]
) -> None:
    """Each row's validation and diagnostic status (blocking)."""
    vmap = load_validation_map(mc.validation_file(data_dir), family_id)
    dmap = load_diagnostic_map(mc.diagnostic_file(data_dir), family_id)
    for row in rows:
        add_validation_status_to_row(row, vmap, row["_variant_key"], row["sample"])
        add_diagnostic_status_to_row(row, dmap, row["_variant_key"], row["sample"])


def _load(
    store: Any, family_id: str, cohort_name: str, scorer: Any
) -> Optional[Dict[str, Any]]:
    """The family's rows and what the tab needs around them (blocking)."""
    cohort = mei.family_cohort(store, family_id, cohort_name)
    if cohort is None:
        return None
    label = mei.pick_label(cohort)
    path = mei.candidates_path(cohort, label)
    members = cohort.get_family_members(family_id)
    member_ids = [m["Sample ID"] for m in members if m.get("Sample ID")]
    relation_of = relations(members)
    raw = [r for r in mei.read_candidates(path) if r["sample"] in set(member_ids)]
    rows = mei.table_rows(raw, {m: family_id for m in member_ids}, relation_of)
    mei.add_gene_badges(rows, scorer)
    add_curation(rows, store.data_dir, family_id)
    rows.sort(key=mei.sort_key)
    noisy = mei.read_noisy(mei.samples_path(cohort, label))
    # A table's own flags stand when the samples table is missing
    flagged = sorted(
        {r["sample"] for r in raw if r.get("sample_flag")}
        | (set(noisy) & set(member_ids))
    )
    return {
        "cohort": cohort,
        "label": label,
        "path": path,
        "rows": rows,
        "noisy": [(s, noisy.get(s)) for s in flagged],
        "members": member_ids,
        "relation_of": relation_of,
    }


def render_noisy(noisy: List[Tuple[str, Optional[Dict[str, int]]]]) -> None:
    """A warning per sample whose library the pipeline flagged."""
    for sample, counts in noisy:
        with (
            ui.row()
            .classes("items-center gap-2 p-2 rounded bg-orange-50 w-full no-wrap")
            .mark("mei-noisy")
        ):
            ui.icon("warning", color="orange-9")
            ui.label(mei.noisy_text(sample, counts)).classes(
                "text-sm text-orange-900 flex-1"
            )


def render_legend(scorer: Any) -> None:
    ui.html(tier_legend_html(scorer, exonic_border=True), sanitize=False).classes(
        "mt-2"
    )
    with ui.row().classes("gap-2 mt-1 items-center flex-wrap text-sm"):
        for title, section, describe in (
            ("Consequence:", "consequences", mei.consequence_info),
            ("Age:", "subfamily_ages", mei.age_info),
        ):
            ui.label(title).classes("font-semibold ml-2")
            for code in mei.codes(section):
                info = describe(code)
                ui.label(info["label"]).classes(
                    "text-xs text-white rounded px-1"
                ).style(f"background-color: {info['color']}").tooltip(info["meaning"])
    ui.label(
        "Gene badges show the GeneTrek tiers of your profile, bordered when the"
        " insertion is in or at an exon. A ClinVar site is a pathogenic insertion"
        " within 50 bp, which a common insertion nearby also matches."
    ).classes("text-xs text-gray-500")


class FilterPanel:
    """Presets and the Filters card, shared by the family and cohort tables."""

    def __init__(
        self,
        filters: mei.MeiFilters,
        data_dir: Path,
        scorer: Any,
        on_change: Callable[[], None],
        mark: str,
    ) -> None:
        self.filters = filters
        self.scorer = scorer
        self.genesets = geneset_sources(data_dir, scorer)
        self.geneset_state = {"value": list(filters.genesets)}
        self.validation_state = {"value": list(filters.validations or FILTER_STATUSES)}
        self._on_change = on_change
        self.mark = mark
        self._presets: Optional[Any] = None

    def gene_symbols(self) -> Optional[set]:
        if not self.filters.genesets:
            return None
        return set(selected_symbols(self.genesets, self.filters.genesets))

    def changed(self) -> None:
        self.filters.genesets = list(self.geneset_state["value"])
        statuses = self.validation_state["value"]
        self.filters.validations = (
            [] if set(statuses) >= set(FILTER_STATUSES) else list(statuses)
        )
        if self._presets is not None:
            self._presets.refresh()
        self._on_change()

    def apply(
        self, rows: List[Dict[str, Any]], samples: Optional[set]
    ) -> List[Dict[str, Any]]:
        kept = mei.apply_filters(
            rows,
            self.filters,
            samples=samples,
            gene_symbols=self.gene_symbols(),
            loeuf_of=self.scorer.loeuf,
        )
        return filter_by_status(kept, self.filters.validations)

    def render(self) -> None:
        """The presets row, then the Filters card."""
        filters, mark = self.filters, self.mark

        def apply_preset(name: str) -> None:
            filters.apply_preset(name)
            controls.refresh()
            self.changed()

        @ui.refreshable
        def presets() -> None:
            with ui.row().classes("items-center gap-2 mt-4"):
                ui.label("Presets:").classes("text-sm font-semibold")
                for name in mei.preset_names():
                    cfg = mei.MEI_CONFIG["presets"][name]
                    active = filters.matches_preset(name)
                    ui.button(
                        cfg.get("label", name),
                        on_click=lambda _, n=name: apply_preset(n),
                    ).props(
                        "unelevated color=blue size=sm"
                        if active
                        else "outline color=blue size=sm"
                    ).tooltip(cfg.get("tooltip", "")).mark(f"{mark}-preset-{name}")

        def toggle(attr: str, code: str) -> Callable[[Any], None]:
            def handler(e: Any) -> None:
                current = list(getattr(filters, attr))
                if e.value and code not in current:
                    current.append(code)
                elif not e.value and code in current:
                    current.remove(code)
                setattr(filters, attr, current)
                self.changed()

            return handler

        def set_value(attr: str) -> Callable[[Any], None]:
            def handler(e: Any) -> None:
                value = e.value
                if attr in ("max_af", "max_internal_af", "max_loeuf"):
                    value = None if value in (None, "") else float(value)
                elif attr == "max_splice_distance":
                    value = None if value in (None, "") else int(value)
                setattr(filters, attr, value)
                self.changed()

            return handler

        def menu(label: str, attr: str, section: str, describe: Callable) -> None:
            with ui.button(label, icon="filter_list").props(
                "outline color=blue size=sm"
            ):
                with ui.menu(), ui.column().classes("p-2 gap-0"):
                    ui.label("None ticked: any").classes("text-xs text-gray-500")
                    for code in mei.codes(section):
                        ui.checkbox(
                            describe(code)["label"],
                            value=code in getattr(filters, attr),
                            on_change=toggle(attr, code),
                        ).classes("text-sm").mark(f"{mark}-{attr}-{code}")

        @ui.refreshable
        def controls() -> None:
            with ui.row().classes("gap-4 items-center flex-wrap p-2"):
                with ui.row().classes("gap-1 items-center"):
                    for code in mei.codes("classes"):
                        ui.checkbox(
                            mei.class_info(code)["label"],
                            value=code in filters.classes,
                            on_change=toggle("classes", code),
                        ).mark(f"{mark}-class-{code}")
                menu(
                    "Consequence", "consequences", "consequences", mei.consequence_info
                )
                menu("Age", "ages", "subfamily_ages", mei.age_info)
                menu(
                    "Transmission",
                    "transmissions",
                    "transmissions",
                    mei.transmission_info,
                )
                ui.number(
                    "Max population AF",
                    value=filters.max_af,
                    min=0,
                    max=1,
                    step=0.001,
                    on_change=set_value("max_af"),
                ).props("dense outlined debounce=600").classes("w-44").tooltip(
                    "Below this in gnomAD-SV and the long-read catalogs"
                ).mark(f"{mark}-max-af")
                ui.number(
                    "Max cohort AF",
                    value=filters.max_internal_af,
                    min=0,
                    max=1,
                    step=0.001,
                    on_change=set_value("max_internal_af"),
                ).props("dense outlined debounce=600").classes("w-36").tooltip(
                    "At most this in the cohort: a singleton's is 1 / the genomes"
                    " called"
                ).mark(f"{mark}-max-internal-af")
                ui.number(
                    "Max bp from exon",
                    value=filters.max_splice_distance,
                    min=0,
                    step=50,
                    format="%d",
                    on_change=set_value("max_splice_distance"),
                ).props("dense outlined debounce=600").classes("w-36").tooltip(
                    "Intronic insertions at most this far from an exon; other"
                    " consequences are kept"
                ).mark(f"{mark}-max-splice-distance")
                ui.number(
                    "Max LOEUF",
                    value=filters.max_loeuf,
                    min=0,
                    max=2,
                    step=0.05,
                    on_change=set_value("max_loeuf"),
                ).props("dense outlined debounce=600").classes("w-32").tooltip(
                    "Genes with a gnomAD LOEUF at most this (GeneTrek's): 0.35 is"
                    " a usual cut for loss-of-function intolerance. Genes without"
                    " one are left out"
                ).mark(f"{mark}-max-loeuf")
                ui.switch(
                    "Hide masked regions",
                    value=filters.hide_masked,
                    on_change=set_value("hide_masked"),
                ).props("dense").tooltip(
                    "Centromeres and acrocentric arms, where calls are unreliable"
                ).mark(f"{mark}-hide-masked")
                ui.switch(
                    "Hide noisy libraries",
                    value=filters.hide_noisy,
                    on_change=set_value("hide_noisy"),
                ).props("dense").tooltip(
                    "Samples the pipeline flagged for far too many private insertions"
                ).mark(f"{mark}-hide-noisy")
                ui.switch(
                    "Hide 5'-truncated L1",
                    value=filters.hide_truncated_l1,
                    on_change=set_value("hide_truncated_l1"),
                ).props("dense").tooltip(
                    "L1 insertions that stop short of the element's 5' end; a full-length"
                    " L1 brings its own promoter and splice sites. Alu, SVA and L1s the"
                    " pipeline could not tell are kept"
                ).mark(f"{mark}-hide-truncated-l1")
                ui.switch(
                    "ClinVar sites only",
                    value=filters.known_only,
                    on_change=set_value("known_only"),
                ).props("dense").mark(f"{mark}-known")
                create_geneset_filter_menu(
                    self.geneset_state,
                    self.genesets,
                    on_change=self.changed,
                    button_props="size=sm",
                )
                create_validation_filter_menu(
                    all_statuses=list(FILTER_STATUSES),
                    filter_state=self.validation_state,
                    on_change=self.changed,
                    label="Validation",
                    button_classes="",
                    button_props="size=sm",
                )

        self._presets = presets
        presets()
        with ui.card().classes("w-full p-0 mt-2"):
            with (
                ui.expansion("Filters", icon="filter_list", value=False)
                .classes("w-full")
                .props("header-class='text-lg font-semibold text-blue-700'")
            ):
                controls()


def push_filters(link: Optional[PageLink], filters: mei.MeiFilters) -> None:
    if link is None:
        return
    link.drop(*mei.LINK_KEYS)
    for key, value in mei.filters_to_params(filters).items():
        if key == "mpre":
            link.set(key, value, default=mei.default_preset())
        elif isinstance(value, list):
            link.set(key, value, default=[])
        else:
            link.set(key, value)
    link.push()


def render_mei_subtab(
    store: Any,
    family_id: str,
    cohort_name: str,
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    link: Optional[PageLink] = None,
) -> None:
    """The MEI sub-tab: loads the family's rows off-thread, then builds."""
    container = ui.column().classes("w-full")
    with container:
        with ui.column().classes("w-full items-center py-12"):
            ui.spinner(size="lg", color="blue")
            ui.label("Loading mobile element insertions...").classes("text-gray-600")

    async def load() -> None:
        scorer = get_gene_scorer()  # reads the session: on the event loop
        try:
            loaded = await asyncio.to_thread(
                _load, store, family_id, cohort_name, scorer
            )
        except Exception as e:  # a degraded state, shown, never raised
            logger.warning("Cannot read the MEI table of %s", family_id, exc_info=True)
            container.clear()
            with container:
                ui.label(f"Error reading the MEI table: {e}").classes("text-red-600")
            return
        container.clear()
        with container:
            if loaded is None:
                ui.label("No MEI table for this family's cohort").classes(
                    "text-gray-500 italic"
                )
                return
            _build(
                store, family_id, loaded, selected_members, data_table_refreshers, link
            )

    ui.timer(0.1, load, once=True)


def _build(
    store: Any,
    family_id: str,
    loaded: Dict[str, Any],
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    link: Optional[PageLink],
) -> None:
    from nicegui import context

    page_client = context.client
    data_dir = store.data_dir
    scorer = get_gene_scorer()
    all_rows: List[Dict[str, Any]] = loaded["rows"]
    by_id = {r["id"]: r for r in all_rows}

    with ui.card().classes("w-full p-4"):
        ui.label("Mobile element insertions (MEGAnE)").classes(
            "text-lg font-semibold text-blue-700 mb-2"
        )
        with ui.row().classes("gap-4 items-center"):
            ui.label("File:").classes("font-semibold")
            ui.label(str(loaded["path"])).classes("text-sm text-gray-600 font-mono")
            ui.label("Label:").classes("font-semibold")
            ui.label(loaded["label"]).classes("text-sm text-gray-600 font-mono")
        render_noisy(loaded.get("noisy") or [])
        render_legend(scorer)

    if not all_rows:
        ui.label("No PASS insertion in this family's members").classes(
            "text-gray-500 italic"
        )
        return

    filters = (
        mei.filters_from_params(link.get, link.get_list)
        if link is not None
        else mei.MeiFilters.preset(mei.default_preset())
    )
    shown = {"value": [c for c, _, on in COLUMNS if on]}
    table_ref: Dict[str, Any] = {"dt": None}
    anchor = ui.element("div")  # the review dialog, outside the refreshable

    def changed() -> None:
        push_filters(link, filters)
        render_table.refresh()

    panel = FilterPanel(filters, data_dir, scorer, changed, mark="mei")
    panel.render()

    def on_saved() -> None:
        add_curation(all_rows, data_dir, family_id)
        with page_client:
            for refresh in data_table_refreshers:
                refresh()

    def closed() -> None:
        if link is not None:
            link.set("meiv", None)
            link.push()

    def open_review(row: Dict[str, Any]) -> None:
        show_mei_dialog(
            anchor,
            data_dir,
            family_id,
            row,
            label=loaded["label"],
            members=loaded["members"],
            relation_of=loaded["relation_of"],
            family_rows=all_rows,
            on_saved=on_saved,
            on_closed=closed,
        )
        if link is not None:
            link.set(
                "meiv",
                mei.review_link(
                    row["sample"], row["chrom"], row["pos"], row["mei_class"]
                ),
            )
            link.push()

    def on_row_action(e: Dict[str, Any]) -> None:
        sent = e.get("row", {}) or {}
        row = by_id.get(sent.get("id"))
        if row is not None:
            open_review(row)

    def export() -> str:
        table = table_ref.get("dt")
        return rows_to_tsv(table.rows, mei.export_columns()) if table else ""

    def set_shown(col: str, value: bool) -> None:
        current = set(shown["value"])
        current = current | {col} if value else current - {col}
        shown["value"] = [c for c, _, _ in COLUMNS if c in current]
        render_table.refresh()

    @ui.refreshable
    def render_table() -> None:
        rows = panel.apply(all_rows, set(selected_members["value"]))
        n_sites = len({r["_variant_key"] for r in rows})
        with ui.row().classes("items-center gap-4 mt-4 mb-2 w-full"):
            ui.label(f"Data ({len(rows)} rows, {n_sites} sites)").classes(
                "text-lg font-semibold text-blue-700"
            ).mark("mei-count")
            ui.space()
            with ui.button("Columns", icon="view_column").props(
                "outline color=blue size=sm"
            ):
                with ui.menu(), ui.column().classes("p-2 gap-0"):
                    for col, header, _ in COLUMNS:
                        ui.checkbox(
                            header,
                            value=col in shown["value"],
                            on_change=lambda e, c=col: set_shown(c, e.value),
                        ).classes("text-sm")
            download_button(
                [
                    Download(
                        "insertions",
                        "The insertions shown, with every column",
                        lambda: export_filename(family_id, "mei", tag=loaded["label"]),
                        export,
                    )
                ],
                mark="download-mei",
            )
        with ui.card().classes("w-full"):
            table_ref["dt"] = DataTable(
                columns=make_columns(shown["value"], "view_mei"),
                rows=rows,
                pagination={"rowsPerPage": 25},
                on_row_action=on_row_action,
            )

    data_table_refreshers.append(render_table.refresh)
    render_table()

    linked = mei.parse_review_link(link.get("meiv")) if link is not None else None
    if linked is not None:
        sample, chrom, pos, cls = linked
        row = next(
            (
                r
                for r in all_rows
                if r["sample"] == sample
                and r["chrom"] == chrom
                and r["pos"] == pos
                and r["mei_class"] == cls
            ),
            None,
        )
        if row is not None:
            open_review(row)
        else:
            ui.notify(f"No insertion {link.get('meiv')} in this family", type="warning")
