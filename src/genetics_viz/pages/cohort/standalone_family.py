"""Standalone family page — displays family data independently of any cohort/project."""

import asyncio
from datetime import datetime
from typing import Any, Dict, List

from fastapi import Request
from nicegui import ui

from genetics_viz.components.diagnostics_panel import render_family_diagnostics
from genetics_viz.components.cell_line_note import family_cohorts
from genetics_viz.components.family_report_dialog import render_report_buttons
from genetics_viz.components.family_status import render_family_status
from genetics_viz.components.pedigree_consistency import (
    render_family_banner,
    render_family_held,
)
from genetics_viz.components.header import create_header
from genetics_viz.components.family_tabs import (
    TAB_LABELS,
    TAB_SLUGS,
    canonical_tab,
    family_tab_bar,
)
from genetics_viz.components.tab_badge import family_review_badges
from genetics_viz.components.page_link import PageLink, link_members
from genetics_viz.components.notes_loader import (
    delete_note,
    ensure_notes_file,
    load_family_notes,
    save_note,
)
from genetics_viz.components.sample_dialog import show_sample_dialog
from genetics_viz.pages.cohort.components.ancestry_tab import (
    probe_ancestry_data,
    render_ancestry_tab,
)
from genetics_viz.pages.cohort.components.member_selector import (
    render_member_selector,
    sequenced_ids,
)
from genetics_viz.pages.cohort.components.pgs_tab import (
    probe_pgs_data,
    render_pgs_tab,
)
from genetics_viz.pages.cohort.components.roh_tab import (
    probe_roh_data,
    render_roh_tab,
)
from genetics_viz.pages.cohort.components.sample_qc_tab import (
    family_qc_summary,
    probe_qc_data,
    render_sample_qc_tab,
)
from genetics_viz.utils.genome_qc import probe_family_gqc
from genetics_viz.pages.cohort.components.mt_tab import (
    probe_family_mito,
    render_mt_tab,
)
from genetics_viz.pages.cohort.components.str_tab import probe_eh_data, render_str_tab
from genetics_viz.pages.cohort.components.svs_tab import render_svs_tab
from genetics_viz.pages.cohort.components.upd_tab import render_upd_tab
from genetics_viz.pages.cohort.components.wombat_tab import render_wombat_tab
from genetics_viz.utils.auth import can_write, check_auth, get_current_user
from genetics_viz.utils.data import get_data_store
from genetics_viz.utils.data_availability import check_family_availability
from genetics_viz.utils.pedigree import load_family_object
from genetics_viz.utils.sample_qc import flags_by_sample
from genetics_viz.utils.sharding import get_family_path
from genetics_viz.utils.upd import parse_upd_link, probe_family_upd


def _render_availability_badges(avail: dict) -> None:
    """Render colored badges for data availability."""
    _ITEMS = [
        ("pedigree", "Pedigree"),
        ("vcfs", "VCFs"),
        ("wombat", "Wombat"),
        ("wisecondorx", "WisecondorX"),
        ("extractor", "Extractor"),
    ]
    for key, label in _ITEMS:
        present = avail.get(key, False)
        color = "green" if present else "grey"
        ui.badge(label, color=color).props("outline" if not present else "")


@ui.page("/family/{family_id}")
async def standalone_family_page(family_id: str, request: Request) -> None:
    """Render the standalone family detail page (no cohort context).

    The open tab, the selected members and the Wombat and SV filters are in
    the URL query, as on the cohort family page.
    """
    if redirect := check_auth():
        return redirect
    link = PageLink.from_request(request)
    create_header()

    # Add IGV.js library at page level
    ui.add_head_html(
        '<script src="https://cdn.jsdelivr.net/npm/igv@2.15.13/dist/igv.min.js"></script>'
    )

    try:
        store = get_data_store()
        family_path = get_family_path(store.data_dir, family_id)

        if not family_path.is_dir():
            with ui.column().classes("w-full px-6 py-6"):
                ui.label(f"Family not found: {family_id}").classes(
                    "text-xl text-red-500"
                )
                ui.button("← Back to Home", on_click=lambda: ui.navigate.to("/"))
            return

        pedigree_file = family_path / f"{family_id}.pedigree.tsv"

        # Load pedigree data asynchronously
        if pedigree_file.exists():
            family = await asyncio.to_thread(
                load_family_object, pedigree_file, family_id
            )
            members_data = family.member_rows(include_dummies=True)
        else:
            members_data = []
            family = None

        # The sequenced members: dummies are listed, never looked up.
        sample_ids = sequenced_ids(members_data)

        # Check data availability asynchronously
        avail = await asyncio.to_thread(
            check_family_availability, store.data_dir, family_id, sample_ids
        )

        with ui.column().classes("w-full px-6 py-6"):
            # Breadcrumb navigation
            with ui.row().classes("items-center gap-2 mb-4"):
                ui.link("Home", "/").classes("text-blue-600 hover:text-blue-800")
                ui.label("/").classes("text-gray-400")
                ui.label(f"Family: {family_id}").classes("font-semibold")

            # The status chip, once drawn (a family with a pedigree only).
            status_chip: Dict[str, Any] = {"chip": None}

            def refresh_status() -> None:
                if status_chip["chip"] is not None:
                    status_chip["chip"].refresh()

            # Family header
            with ui.row().classes("w-full items-center gap-4 mb-4"):
                ui.label(f"Family: {family_id}").classes(
                    "text-3xl font-bold text-blue-900"
                )
                if family:
                    ui.badge(f"{family.num_samples} members").props("color=blue")
                    ui.badge(f"{family.num_founders} founders").props("color=teal")
                    ui.space()
                    status_chip["chip"] = render_family_status(
                        store.data_dir, family_id, family, family_cohorts(family_id)
                    )
                    render_report_buttons(store.data_dir, family_id, family)

            render_family_banner(store, family_id, None)
            render_family_held(store, family_id)

            # Data availability panel
            with ui.card().classes("w-full mb-4"):
                with ui.column().classes("p-4 gap-2"):
                    ui.label("Data Availability").classes(
                        "text-lg font-semibold text-blue-700 mb-2"
                    )
                    # Family-level availability
                    with ui.row().classes("items-center gap-2 mb-2"):
                        ui.label("Family:").classes("font-semibold text-sm w-16")
                        _render_availability_badges(avail)

                    # Per-sample availability
                    sample_avail = avail.get("samples", {})
                    if sample_avail:
                        ui.separator()
                        ui.label("Samples:").classes(
                            "font-semibold text-sm text-gray-600 mt-1"
                        )
                        for sid, s_avail in sample_avail.items():
                            with ui.row().classes("items-center gap-2"):
                                ui.label(sid).classes("font-mono text-sm w-28")
                                _SAMPLE_ITEMS = [
                                    ("cram", "CRAM"),
                                    ("bedgraph", "Bedgraph"),
                                    ("vaf_bedgraph", "VAF"),
                                    ("deepvariant", "DeepVariant"),
                                    ("svs", "SVs"),
                                ]
                                for key, label in _SAMPLE_ITEMS:
                                    present = s_avail.get(key, False)
                                    color = "green" if present else "grey"
                                    ui.badge(label, color=color).props(
                                        "outline" if not present else ""
                                    ).classes("text-xs")

                                def make_viz_handler(sample_id):
                                    def handler():
                                        show_sample_dialog(sample_id)

                                    return handler

                                if s_avail.get("bedgraph") or s_avail.get("cram"):
                                    ui.button(
                                        icon="visibility",
                                        on_click=make_viz_handler(sid),
                                    ).props("flat dense size=sm color=blue").tooltip(
                                        f"Visualize {sid}"
                                    )

            if not members_data:
                ui.label("No pedigree file found for this family.").classes(
                    "text-lg text-amber-700 italic"
                )

            # Track selected members for filtering (default: all selected)
            selected_members: Dict[str, List[str]] = {"value": list(sample_ids)}
            data_table_refreshers: List = []
            link_members(link, selected_members, sample_ids, data_table_refreshers)

            # Redraws the member QC icons after a review in the Sample QC tab.
            qc_icons: Dict[str, Any] = {"update": None}

            # Also after a UPD validation/diagnostic: the Diagnostics panel, the
            # UPD tab's count and every tab showing a UPD's status follow.
            diagnostics_refresh: Dict[str, Any] = {"fn": None}
            upd_listeners: List = []
            # The tabs' review badges, keyed by tab slug, once drawn.
            review_badges: Dict[str, Any] = {}

            def on_acks_changed() -> None:
                refresh_status()
                if qc_icons["update"] is not None:
                    _, active, acked = family_qc_summary(store, family_id)
                    qc_icons["update"](flags_by_sample(active), flags_by_sample(acked))
                if diagnostics_refresh["fn"] is not None:
                    diagnostics_refresh["fn"]()
                for key in ("qc", "upd"):
                    if key in review_badges:
                        review_badges[key].refresh()
                for listener in upd_listeners:
                    listener()

            if members_data:
                qc_checked, qc_active, qc_acked = family_qc_summary(store, family_id)
                with ui.row().classes("w-full gap-4 items-start"):
                    qc_icons["update"] = render_member_selector(
                        members_data=members_data,
                        selected_members=selected_members,
                        data_table_refreshers=data_table_refreshers,
                        qc_flags=(flags_by_sample(qc_active) if qc_checked else None),
                        show_qc_detail=can_write(),
                        qc_acked=flags_by_sample(qc_acked),
                    )

                    # ---- Right column: Notes + Diagnostics ----
                    with ui.column().classes("flex-1 gap-4"):
                        # ---- Notes panel ----
                        with ui.card().classes("w-full"):
                            with ui.column().classes("p-4 gap-2"):
                                with ui.row().classes("items-center gap-2"):
                                    ui.label("Notes").classes(
                                        "text-lg font-semibold text-blue-700"
                                    )
                                    ui.icon("info_outline", color="grey").classes(
                                        "text-sm cursor-help"
                                    ).tooltip(
                                        "User-provided information relative to"
                                        " the family or some of its samples"
                                    )

                                @ui.refreshable
                                def render_notes_panel():
                                    notes_file = store.data_dir / "notes" / "notes.tsv"
                                    ensure_notes_file(notes_file)
                                    entries = load_family_notes(notes_file, family_id)

                                    if can_write():
                                        with ui.row().classes("w-full items-end gap-2"):
                                            note_input = (
                                                ui.input(placeholder="Add a note...")
                                                .props("outlined dense")
                                                .classes("flex-1")
                                            )
                                            sample_options = {"": "Family"} | {
                                                sid: sid for sid in sample_ids
                                            }
                                            sample_select = (
                                                ui.select(sample_options, value="")
                                                .props("outlined dense")
                                                .classes("w-36")
                                            )

                                            def add_note():
                                                msg = (
                                                    note_input.value.strip()
                                                    if note_input.value
                                                    else ""
                                                )
                                                if not msg:
                                                    return
                                                try:
                                                    save_note(
                                                        notes_file,
                                                        family_id,
                                                        sample_select.value or "",
                                                        msg,
                                                        get_current_user(),
                                                        datetime.now().isoformat(),
                                                    )
                                                except PermissionError as ex:
                                                    ui.notify(str(ex), type="negative")
                                                    return
                                                render_notes_panel.refresh()

                                            ui.button(
                                                icon="add", on_click=add_note
                                            ).props("flat dense color=blue")

                                    if not entries:
                                        ui.label("No notes").classes(
                                            "text-gray-400 text-sm italic"
                                        )
                                    else:
                                        for entry in entries:
                                            with ui.row().classes(
                                                "items-center gap-2 w-full"
                                                " px-2 py-1 border-b"
                                                " border-gray-100"
                                            ):
                                                ui.label(
                                                    entry.get("Message", "")
                                                ).classes("text-sm flex-1")
                                                sample_val = entry.get("Sample", "")
                                                if sample_val:
                                                    ui.badge(sample_val).props(
                                                        "color=blue outline"
                                                    ).classes("text-xs")
                                                ui.label(entry.get("User", "")).classes(
                                                    "text-xs text-gray-400"
                                                )
                                                ts = entry.get("Timestamp", "")
                                                if ts:
                                                    short_ts = ts[:16].replace("T", " ")
                                                    ui.label(short_ts).classes(
                                                        "text-xs text-gray-400"
                                                    )
                                                if can_write():

                                                    def make_del(e_ts, e_user):
                                                        def handler():
                                                            try:
                                                                delete_note(
                                                                    notes_file,
                                                                    family_id,
                                                                    e_ts,
                                                                    e_user,
                                                                )
                                                            except (
                                                                PermissionError
                                                            ) as ex:
                                                                ui.notify(
                                                                    str(ex),
                                                                    type="negative",
                                                                )
                                                                return
                                                            render_notes_panel.refresh()

                                                        return handler

                                                    ui.button(
                                                        icon="close",
                                                        on_click=make_del(
                                                            ts,
                                                            entry.get("User", ""),
                                                        ),
                                                    ).props(
                                                        "flat dense size=xs color=red"
                                                    )

                                render_notes_panel()
                                data_table_refreshers.append(render_notes_panel.refresh)

                        # ---- Diagnostics panel ----
                        with ui.card().classes("w-full"):
                            with ui.column().classes("p-4 gap-2"):
                                ui.label("Diagnostics").classes(
                                    "text-lg font-semibold text-blue-700"
                                )

                            @ui.refreshable
                            def render_diagnostics():
                                render_family_diagnostics(
                                    store.data_dir,
                                    family_id,
                                    selected_members["value"],
                                )

                            render_diagnostics()
                            diagnostics_refresh["fn"] = render_diagnostics.refresh
                            data_table_refreshers.append(render_diagnostics.refresh)
                            data_table_refreshers.append(refresh_status)

            # Analysis tabs
            has_ancestry = probe_ancestry_data(store.data_dir, family_id)
            has_pgs = probe_pgs_data(store.data_dir, family_id)
            has_roh = probe_roh_data(store.data_dir, family_id)
            has_str = probe_eh_data(store.data_dir, family_id)
            has_mt = probe_family_mito(store.data_dir, family_id)
            # Sample QC, or genome QC alone (the tab then shows what applies).
            has_qc = probe_qc_data(store.data_dir, family_id) or probe_family_gqc(
                store.data_dir, family_id
            )
            has_upd = probe_family_upd(store.data_dir, family_id)

            wombat_state = {"loaded": False}
            svs_state = {"loaded": False}
            ancestry_state = {"loaded": False}
            pgs_state = {"loaded": False}
            roh_state = {"loaded": False}
            str_state = {"loaded": False}
            mt_state = {"loaded": False}
            qc_state = {"loaded": False}
            upd_state = {"loaded": False}
            # The UPD tab's review opener, once it is drawn; a review asked for
            # before that (a link, the Sample QC tab) waits in "pending".
            upd_review: Dict[str, Any] = {"open": None, "pending": None}

            tab_has_data = {
                "snvs": True,
                "svs": True,
                "ancestry": has_ancestry,
                "pgs": has_pgs,
                "roh": has_roh,
                "upd": has_upd,
                "str": has_str,
                "mt": has_mt,
                "qc": has_qc,
            }
            # A tab without data is disabled
            tabs, tab_by_slug = family_tab_bar(tab_has_data)
            wombat_tab = tab_by_slug["snvs"]
            svs_tab = tab_by_slug["svs"]
            ancestry_tab = tab_by_slug["ancestry"]
            pgs_tab = tab_by_slug["pgs"]
            roh_tab = tab_by_slug["roh"]
            upd_tab = tab_by_slug["upd"]
            str_tab = tab_by_slug["str"]
            mt_tab = tab_by_slug["mt"]
            qc_tab = tab_by_slug["qc"]

            # Counts of what waits for a curator, drawn on the tabs once in
            review_badges.update(
                family_review_badges(
                    store.data_dir, family_id, tab_by_slug, tab_has_data, can_write()
                )
            )

            # A shared link opens its tab, when the family has its data
            linked_tab = canonical_tab(link.get("tab"))
            open_tab = linked_tab if tab_has_data.get(linked_tab) else "snvs"
            if open_tab == "upd":
                upd_review["pending"] = parse_upd_link(link.get("upd"))

            with ui.tab_panels(tabs, value=tab_by_slug[open_tab]).classes("w-full"):
                with ui.tab_panel(wombat_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def wombat_content():
                        if wombat_state["loaded"]:
                            render_wombat_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                family=family,
                                link=link,
                                on_review_changed=_badge_refresh(review_badges, "snvs"),
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading variants...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    wombat_content()

                with ui.tab_panel(svs_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def svs_content():
                        if svs_state["loaded"]:
                            render_svs_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                link=link,
                                on_acks_changed=on_acks_changed,
                                review_listeners=upd_listeners,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading structural variants...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    svs_content()

                with ui.tab_panel(ancestry_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def ancestry_content():
                        if not has_ancestry:
                            ui.label("No ancestry data available").classes(
                                "text-gray-500 italic"
                            )
                        elif ancestry_state["loaded"]:
                            render_ancestry_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading ancestry...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    ancestry_content()

                with ui.tab_panel(pgs_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def pgs_content():
                        if not has_pgs:
                            ui.label("No polygenic score data available").classes(
                                "text-gray-500 italic"
                            )
                        elif pgs_state["loaded"]:
                            render_pgs_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading polygenic scores...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    pgs_content()

                # Runs of homozygosity tab panel
                with ui.tab_panel(roh_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def roh_content():
                        if not has_roh:
                            ui.label("No ROH data available").classes(
                                "text-gray-500 italic"
                            )
                        elif roh_state["loaded"]:
                            render_roh_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                on_acks_changed=on_acks_changed,
                                on_open_upd=show_upd_tab if has_upd else None,
                                upd_listeners=upd_listeners,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading runs of homozygosity...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    roh_content()

                # Uniparental disomy tab panel
                with ui.tab_panel(upd_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def upd_content():
                        if not has_upd:
                            ui.label("No UPD data available").classes(
                                "text-gray-500 italic"
                            )
                        elif upd_state["loaded"]:
                            upd_review["open"] = render_upd_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                on_acks_changed=on_acks_changed,
                                link=link,
                                upd_listeners=upd_listeners,
                            )
                            pending, upd_review["pending"] = upd_review["pending"], None
                            if pending:
                                upd_review["open"](*pending)
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading uniparental disomy...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    upd_content()

                # Short tandem repeats tab panel: no cohort, so no cohort context
                with ui.tab_panel(str_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def str_content():
                        if not has_str:
                            ui.label("No STR data available").classes(
                                "text-gray-500 italic"
                            )
                        elif str_state["loaded"]:
                            render_str_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                on_review_changed=_badge_refresh(review_badges, "str"),
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading short tandem repeats...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    str_content()

                # Mitochondrial DNA tab panel
                with ui.tab_panel(mt_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def mt_content():
                        if not has_mt:
                            ui.label("No mtDNA data available").classes(
                                "text-gray-500 italic"
                            )
                        elif mt_state["loaded"]:
                            render_mt_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                cohort=None,
                                review=link.get("mtv"),
                                on_saved=on_acks_changed,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading mtDNA...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    mt_content()

                # Sample QC tab panel: no cohort, so no cross-family relatives
                with ui.tab_panel(qc_tab).classes(
                    "border border-gray-300 rounded-lg p-4"
                ):

                    @ui.refreshable
                    def qc_content():
                        if not has_qc:
                            ui.label("No sample QC data available").classes(
                                "text-gray-500 italic"
                            )
                        elif qc_state["loaded"]:
                            render_sample_qc_tab(
                                store=store,
                                family_id=family_id,
                                cohort_name="",
                                selected_members=selected_members,
                                data_table_refreshers=data_table_refreshers,
                                on_acks_changed=on_acks_changed,
                                on_open_upd=show_upd_tab if has_upd else None,
                                upd_listeners=upd_listeners,
                            )
                        else:
                            with ui.column().classes(
                                "w-full items-center justify-center py-16"
                            ):
                                ui.spinner(size="xl", color="blue")
                                ui.label("Loading sample QC...").classes(
                                    "text-lg text-gray-600 mt-4"
                                )

                    qc_content()

            def load_wombat():
                wombat_state["loaded"] = True
                wombat_content.refresh()

            ui.timer(0.1, load_wombat, once=True)

            # Each tab loads its data on first view, keyed by tab name.
            lazy_tabs = {
                "SVs": (True, svs_state, svs_content),
                "Ancestry": (has_ancestry, ancestry_state, ancestry_content),
                "Polygenic Scores": (has_pgs, pgs_state, pgs_content),
                "ROH": (has_roh, roh_state, roh_content),
                "UPD": (has_upd, upd_state, upd_content),
                "STR": (has_str, str_state, str_content),
                "MT": (has_mt, mt_state, mt_content),
                "Sample QC": (has_qc, qc_state, qc_content),
            }

            def on_tab_change(e):
                link.set("tab", TAB_SLUGS.get(e.args), default="snvs")
                link.push()
                entry = lazy_tabs.get(e.args)
                if entry is None:
                    return
                available, state, content = entry
                if not available or state["loaded"]:
                    return

                def load():
                    state["loaded"] = True
                    content.refresh()

                ui.timer(0.1, load, once=True)

            tabs.on("update:model-value", on_tab_change)

            def show_upd_tab(sample: str, chrom: str) -> None:
                """Open the UPD tab on ``sample``'s ``chrom``, its review open."""
                if not has_upd:
                    return
                tabs.set_value(upd_tab)
                link.set("tab", "upd", default="snvs")
                link.push()
                if upd_state["loaded"] and upd_review["open"] is not None:
                    upd_review["open"](sample, chrom)
                    return
                upd_review["pending"] = (sample, chrom)
                if not upd_state["loaded"]:

                    def load_upd():
                        upd_state["loaded"] = True
                        upd_content.refresh()

                    ui.timer(0.1, load_upd, once=True)

            # The linked tab loads as a click on it would
            if open_tab != "snvs":
                _, state, content = lazy_tabs[TAB_LABELS[open_tab]]

                def load_linked():
                    state["loaded"] = True
                    content.refresh()

                ui.timer(0.1, load_linked, once=True)

    except Exception as e:
        import traceback

        with ui.column().classes("w-full px-6 py-6"):
            ui.label(f"Error: {e}").classes("text-red-500 text-xl mb-4")
            ui.label(traceback.format_exc()).classes(
                "text-red-500 text-xs font-mono whitespace-pre"
            )


def _badge_refresh(badges: Dict[str, Any], key: str) -> Any:
    """The refresh of one review badge, or ``None`` when the tab has none."""
    badge = badges.get(key)
    return badge.refresh if badge is not None else None
