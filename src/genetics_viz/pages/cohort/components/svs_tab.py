"""SVs tab component for family page."""

from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

from nicegui import ui

from genetics_viz.components.aneuploidy_dialog import render_aneuploidy_card
from genetics_viz.components.cell_line_note import (
    family_cell_lines,
    render_cell_line_note,
)
from genetics_viz.utils.validation_status import row_status
from genetics_viz.components.diagnostic_dialog import show_diagnostic_dialog
from genetics_viz.utils.diagnostic_snapshot import wisecondorx_snapshot
from genetics_viz.utils.sharding import get_family_path
from genetics_viz.components.diagnostic_loader import (
    add_diagnostic_status_to_row,
    load_diagnostic_map,
)
from genetics_viz.components.sample_counts import (
    render_cohort_comparison,
    render_sample_count_bars,
)
from genetics_viz.components.sv_dialog import show_sv_dialog
from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.utils.export import export_filename, is_export_column, rows_to_tsv
from genetics_viz.components.page_link import PageLink
from genetics_viz.pages.cohort.components.mei_tab import render_mei_subtab
from genetics_viz.pages.cohort.components.vedette_tab import render_vedette_subtab
from genetics_viz.utils.mei import probe_family_mei
from genetics_viz.utils.vedette import probe_vedette
from genetics_viz.components.validation_loader import (
    add_validation_status_to_row,
    load_validation_map,
)
from genetics_viz.utils.column_names import (
    apply_width_constraints,
    get_column_group,
    get_column_sorting,
    get_column_type,
    get_display_label,
    reorder_columns_by_group,
)
from genetics_viz.utils.cytobands import CHROM_ORDER, VALIDATION_COLORS
from genetics_viz.utils.genetrek import search_url
from genetics_viz.utils.sample_counts import cohort_wcx_file
from genetics_viz.utils.gene_scoring import (
    build_gene_badges,
    get_gene_scorer,
    split_genes,
    tier_legend_html,
)
from genetics_viz.utils.wisecondorx import (
    WISECONDORX_CONFIG,
    build_call_colors,
    build_color_thresholds,
    infer_sv_type,
    parse_wisecondorx_bed_for_display,
)


_GENE_BADGE_COLUMNS = {
    "genic_symbol",
    "genic_ensg",
    "exonic_symbol",
    "exonic_ensg",
    "VEP_Gene",
}


def probe_svs_data(
    data_dir: Path, family_id: str, store: Any = None, cohort_name: str = ""
) -> bool:
    """Check whether SVs data exists for this family: WisecondorX, Vedette, or
    the cohort's MEI table (with ``store``)."""
    svs_dir = get_family_path(data_dir, family_id) / "svs"
    aberrations_file = (
        svs_dir / "wisecondorx" / f"{family_id}_aberrations.annotated.bed"
    )
    return (
        aberrations_file.exists()
        or probe_vedette(data_dir, family_id)
        or (store is not None and probe_family_mei(store, family_id, cohort_name))
    )


def render_svs_tab(
    store: Any,
    family_id: str,
    cohort_name: str,
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    link: Optional[PageLink] = None,
    on_acks_changed: Optional[Callable[[], None]] = None,
    review_listeners: Optional[List[Callable[[], None]]] = None,
) -> None:
    """Render the SVs tab panel content.

    Args:
        store: DataStore instance
        family_id: Family ID
        cohort_name: Cohort name
        selected_members: Dict with 'value' key containing list of selected member IDs
        data_table_refreshers: List to append refresh functions to
        link: The page link: the sub-tab (``svtab``), the WisecondorX call
            types shown (``svcalls``), the Vedette filters (``v…``) and the
            MEI filters and review (``m…``, ``meiv``)
        on_acks_changed: Called after an aneuploidy review saved something:
            a karyotype flag's acknowledgement follows
        review_listeners: The page's listeners of curation saves; the
            Aneuploidy card adds its reload
    """
    svs_dir = get_family_path(store.data_dir, family_id) / "svs"
    # MEIs are read from the cohort's table: a family can have them alone.
    has_mei = probe_family_mei(store, family_id, cohort_name)

    if not svs_dir.exists() and not has_mei:
        ui.label(f"No SVs directory found at: {svs_dir}").classes(
            "text-gray-500 italic"
        )
        return

    # Pre-check WisecondorX data to determine tab state
    wcx_dir = svs_dir / "wisecondorx"
    wcx_file = wcx_dir / f"{family_id}_aberrations.annotated.bed"
    wcx_count: int | None = None
    if wcx_file.exists():
        df = parse_wisecondorx_bed_for_display(wcx_file)
        wcx_count = 0 if df is None else len(df)

    has_vedette = probe_vedette(store.data_dir, family_id)

    # Cell-line members (genome QC): their CNVs may come from culture. The
    # note follows the member selection.
    cell_line_flags = family_cell_lines(
        family_id, store.cohorts.get(cohort_name) if cohort_name else None
    )
    if cell_line_flags:

        @ui.refreshable
        def cell_line_note() -> None:
            render_cell_line_note(
                family_id, selected_members["value"], "cnv", known=cell_line_flags
            )

        cell_line_note()
        data_table_refreshers.append(cell_line_note.refresh)

    # Whole-chromosome events and atypical sex chromosomes, reviewed here.
    render_aneuploidy_card(
        store,
        family_id,
        cohort_name,
        selected_members,
        data_table_refreshers,
        on_saved=on_acks_changed,
        listeners=review_listeners,
    )

    # Create subtabs for different SV callers
    with ui.tabs().classes("w-full").mark("svs-subtabs") as svs_subtabs:
        if wcx_count is not None and wcx_count > 0:
            wisecondorx_tab = ui.tab("WisecondorX", label=f"WisecondorX ({wcx_count})")
        else:
            wisecondorx_tab = ui.tab("WisecondorX")
            # Empty file ("step ran, no results") or no file: disabled.
            wisecondorx_tab.props("disable")
        vedette_tab = ui.tab("Vedette")
        if not has_vedette:
            vedette_tab.props("disable")
        mei_tab = ui.tab("MEI").tooltip(
            "Mobile element insertions: Alu, L1 and SVA (mei step, MEGAnE)"
        )
        if not has_mei:
            mei_tab.props("disable")

    # The linked sub-tab, else the first one with data.
    wcx_usable = bool(wcx_count)
    linked = link.get("svtab") if link is not None else None
    if has_mei and (linked == "mei" or (not wcx_usable and not has_vedette)):
        first_tab = mei_tab
    elif has_vedette and (linked == "vedette" or not wcx_usable):
        first_tab = vedette_tab
    else:
        first_tab = wisecondorx_tab
    default_slug = "wisecondorx" if wcx_usable else "vedette" if has_vedette else "mei"
    vedette_state = {"loaded": first_tab is vedette_tab}
    mei_state = {"loaded": first_tab is mei_tab}
    slugs = {"Vedette": "vedette", "MEI": "mei", "WisecondorX": "wisecondorx"}

    def on_subtab_change(e) -> None:
        if e.value == "Vedette" and not vedette_state["loaded"]:
            vedette_state["loaded"] = True
            vedette_content.refresh()
        if e.value == "MEI" and not mei_state["loaded"]:
            mei_state["loaded"] = True
            mei_content.refresh()
        if link is not None:
            link.set("svtab", slugs.get(e.value, "wisecondorx"), default=default_slug)
            link.push()

    svs_subtabs.on_value_change(on_subtab_change)

    with ui.tab_panels(svs_subtabs, value=first_tab).classes("w-full"):
        with ui.tab_panel(vedette_tab):
            # Built on first view: its table is read off-thread.
            @ui.refreshable
            def vedette_content() -> None:
                if not has_vedette:
                    ui.label("No Vedette data available").classes(
                        "text-gray-500 italic"
                    )
                elif vedette_state["loaded"]:
                    render_vedette_subtab(
                        store=store,
                        family_id=family_id,
                        cohort_name=cohort_name,
                        selected_members=selected_members,
                        data_table_refreshers=data_table_refreshers,
                        link=link,
                    )

            vedette_content()

        with ui.tab_panel(mei_tab):
            # Built on first view: the cohort's table is read off-thread.
            @ui.refreshable
            def mei_content() -> None:
                if not has_mei:
                    ui.label("No MEI table for this family's cohort").classes(
                        "text-gray-500 italic"
                    )
                elif mei_state["loaded"]:
                    render_mei_subtab(
                        store=store,
                        family_id=family_id,
                        cohort_name=cohort_name,
                        selected_members=selected_members,
                        data_table_refreshers=data_table_refreshers,
                        link=link,
                    )

            mei_content()

        # WisecondorX subtab
        with ui.tab_panel(wisecondorx_tab):
            if wcx_count is None:
                ui.label("No WisecondorX data available").classes(
                    "text-gray-500 italic"
                )
            elif wcx_count == 0:
                ui.label("No aberrations found").classes("text-gray-500 italic")
            else:
                render_wisecondorx_subtab(
                    store=store,
                    family_id=family_id,
                    svs_dir=svs_dir,
                    selected_members=selected_members,
                    data_table_refreshers=data_table_refreshers,
                    cohort_name=cohort_name,
                    link=link,
                )


def render_wisecondorx_subtab(
    store: Any,
    family_id: str,
    svs_dir: Path,
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    cohort_name: str,
    link: Optional[PageLink] = None,
) -> None:
    """Render the WisecondorX subtab content.

    Args:
        store: DataStore instance
        family_id: Family ID
        svs_dir: Path to SVs directory
        selected_members: Dict with 'value' key containing list of selected member IDs
        data_table_refreshers: List to append refresh functions to
        cohort_name: Cohort name
    """
    wisecondorx_dir = svs_dir / "wisecondorx"
    aberrations_file = wisecondorx_dir / f"{family_id}_aberrations.annotated.bed"

    if not wisecondorx_dir.exists():
        ui.label(f"No WisecondorX directory found at: {wisecondorx_dir}").classes(
            "text-gray-500 italic"
        )
        return

    if not aberrations_file.exists():
        ui.label(f"No aberrations file found at: {aberrations_file}").classes(
            "text-gray-500 italic"
        )
        return

    with ui.card().classes("w-full p-4"):
        ui.label("WisecondorX Aberrations").classes(
            "text-lg font-semibold text-blue-700 mb-2"
        )
        with ui.row().classes("gap-4"):
            ui.label("File Path:").classes("font-semibold")
            ui.label(str(aberrations_file)).classes("text-sm text-gray-600 font-mono")

        # Gene badge legend: the user's tiers, plus the exonic border
        ui.html(
            tier_legend_html(get_gene_scorer(), exonic_border=True), sanitize=False
        ).classes("mt-3")

        # CNV call legend
        with ui.row().classes("gap-4 mt-2 items-center"):
            ui.label("CNV calls:").classes("text-sm font-semibold")

            robust_loss = WISECONDORX_CONFIG["robust_loss"]
            with ui.row().classes("gap-2 items-center"):
                ui.html(
                    f'<span class="q-badge" style="background-color: {robust_loss["color"]}; color: white; padding: 2px 6px; border-radius: 4px; font-size: 12px;">{robust_loss["label"]}</span>',
                    sanitize=False,
                )
                ui.label(
                    f"(log2≤{robust_loss['ratio_threshold']} & Z≤{robust_loss['zscore_threshold']})"
                ).classes("text-xs text-gray-600")

            permissive_loss = WISECONDORX_CONFIG["permissive_loss"]
            with ui.row().classes("gap-2 items-center"):
                ui.html(
                    f'<span class="q-badge" style="background-color: {permissive_loss["color"]}; color: white; padding: 2px 6px; border-radius: 4px; font-size: 12px;">{permissive_loss["label"]}</span>',
                    sanitize=False,
                )
                ui.label(
                    f"(log2≤{permissive_loss['ratio_threshold']} & Z≤{permissive_loss['zscore_threshold']})"
                ).classes("text-xs text-gray-600")

            robust_gain = WISECONDORX_CONFIG["robust_gain"]
            with ui.row().classes("gap-2 items-center"):
                ui.html(
                    f'<span class="q-badge" style="background-color: {robust_gain["color"]}; color: white; padding: 2px 6px; border-radius: 4px; font-size: 12px;">{robust_gain["label"]}</span>',
                    sanitize=False,
                )
                ui.label(
                    f"(log2≥{robust_gain['ratio_threshold']} & Z≥{robust_gain['zscore_threshold']})"
                ).classes("text-xs text-gray-600")

            permissive_gain = WISECONDORX_CONFIG["permissive_gain"]
            with ui.row().classes("gap-2 items-center"):
                ui.html(
                    f'<span class="q-badge" style="background-color: {permissive_gain["color"]}; color: white; padding: 2px 6px; border-radius: 4px; font-size: 12px;">{permissive_gain["label"]}</span>',
                    sanitize=False,
                )
                ui.label(
                    f"(log2≥{permissive_gain['ratio_threshold']} & Z≥{permissive_gain['zscore_threshold']})"
                ).classes("text-xs text-gray-600")

    # Display BED file content in a table
    try:
        df = parse_wisecondorx_bed_for_display(aberrations_file)
        if df is None or len(df) == 0:
            ui.label("File is empty").classes("text-gray-500 italic")
            return

        # Convert to list of dicts for NiceGUI table
        all_rows = df.to_dicts()

        # Store original chr:start-end for each row before any modifications
        for row in all_rows:
            if "chr:start-end" in row:
                row["_original_locus"] = row["chr:start-end"]

        # Function to reload and apply validation + diagnostic data
        def reload_validations():
            """Reload validation and diagnostic data and update all rows."""
            # Load validation data from svs.tsv
            validation_file = store.data_dir / "validations" / "svs.tsv"
            validation_map = load_validation_map(validation_file, family_id)
            # Load diagnostic data from svs.tsv
            diagnostic_file = store.data_dir / "diagnostics" / "svs.tsv"
            diagnostic_map = load_diagnostic_map(diagnostic_file, family_id)

            # Add Validation status to each row
            for row in all_rows:
                # Reset to original locus and clear curated flags
                if "_original_locus" in row:
                    row["chr:start-end"] = row["_original_locus"]
                row["IsCurated"] = False
                row["_curated_tooltip"] = ""
                row.pop("OriginalLocus", None)

                # For SVs, variant_key is the original chr:start-end format
                variant_key = row.get("_original_locus", row.get("chr:start-end", ""))

                sample_id = row.get("sample", "")

                # Construct variant key in the format stored in svs.tsv
                # Format: chr:start-end:type (e.g., chr1:1000-2000:del or chr1:1000-2000:dup)
                # First, determine type from call
                sv_call = row.get("call", "")
                if (
                    "GAIN" in str(sv_call).upper()
                    or "gain" in str(sv_call).lower()
                    or "Gain" in str(sv_call)
                ):
                    sv_type = "dup"
                elif (
                    "LOSS" in str(sv_call).upper()
                    or "loss" in str(sv_call).lower()
                    or "Loss" in str(sv_call)
                ):
                    sv_type = "del"
                else:
                    # Try to infer from ratio
                    ratio = row.get("ratio", 0)
                    try:
                        ratio_val = float(ratio) if ratio else 0
                        sv_type = "dup" if ratio_val > 0 else "del"
                    except (ValueError, TypeError):
                        sv_type = "del"  # Default to deletion

                # Construct the full variant key
                full_variant_key = f"{variant_key}:{sv_type}"

                add_validation_status_to_row(
                    row, validation_map, full_variant_key, sample_id
                )
                add_diagnostic_status_to_row(
                    row, diagnostic_map, full_variant_key, sample_id
                )

                # Check if there are "present" validations with curated boundaries
                # If so, update the chr:start-end display to show curated values
                # Store original coordinates separately for dialog opening
                map_key = (full_variant_key, sample_id)
                if map_key in validation_map:
                    validations = validation_map[map_key]
                    # Find present validations with curated boundaries (not ignored)
                    present_with_curated = [
                        v
                        for v in validations
                        if v[0] == "present" and v[3] != "1" and (v[4] or v[5])
                    ]
                    if present_with_curated:
                        # Sort by timestamp (most recent first)
                        present_with_curated.sort(key=lambda v: v[6], reverse=True)
                        most_recent = present_with_curated[0]
                        curated_start = most_recent[4]
                        curated_end = most_recent[5]

                        # Parse original chr:start-end
                        parts = variant_key.split(":")
                        if len(parts) == 2:
                            chrom = parts[0]
                            range_parts = parts[1].split("-")
                            if len(range_parts) == 2:
                                orig_start = range_parts[0]
                                orig_end = range_parts[1]

                                # Store original coordinates for dialog opening
                                row["OriginalLocus"] = variant_key

                                # Use curated values if provided, otherwise keep original
                                new_start = (
                                    curated_start if curated_start else orig_start
                                )
                                new_end = curated_end if curated_end else orig_end

                                # Update the display value and mark as curated
                                row["chr:start-end"] = f"{chrom}:{new_start}-{new_end}"
                                row["IsCurated"] = True
                                row["_curated_tooltip"] = (
                                    f"Original: {variant_key}\n"
                                    f"Curated: {row['chr:start-end']}"
                                )
                                # Recompute svlen from curated boundaries
                                try:
                                    row["svlen"] = int(new_end) - int(new_start)
                                except (ValueError, TypeError):
                                    pass

            # Add gene badge information for all rows
            gene_scorer = get_gene_scorer()
            for row in all_rows:
                # Main gene column: "SYMBOL:type,SYMBOL2:type"; exonic genes
                # get a black border.
                symbols, exonic = [], set()
                for gene_part in split_genes(row.get("gene", ""), ","):
                    symbol, _, gene_type = gene_part.partition(":")
                    symbol = symbol.strip()
                    if symbol and symbol != "-":
                        symbols.append(symbol)
                        if gene_type.strip() == "exonic":
                            exonic.add(symbol)
                row["GeneBadges"] = build_gene_badges(
                    symbols, gene_scorer, bordered=exonic
                )
                # The displayed region (curated when curated) opens GeneTrek
                # on the genes it overlaps.
                locus = row.get("chr:start-end")
                row["_genetrek_url"] = search_url([locus]) if locus else ""

                # genic/exonic symbol and ENSG columns, one badge per gene
                for col_name in _GENE_BADGE_COLUMNS:
                    idents = [
                        g for g in split_genes(row.get(col_name, ""), ",") if g != "-"
                    ]
                    row[f"{col_name}_badges"] = build_gene_badges(
                        idents,
                        gene_scorer,
                        cap=None,
                        sort=False,
                        bordered=idents if col_name.startswith("exonic") else (),
                    )

        # Initial load of validations
        reload_validations()

        # Get all columns (add Validation column), group same-group columns together
        all_columns = reorder_columns_by_group(
            list(df.columns) + ["Validation", "Diagnostic"]
        )

        # All columns visible by default except gene ID and symbol columns and type
        unchecked_columns = {
            "genic_ensg",
            "exonic_ensg",
            "genic_symbol",
            "exonic_symbol",
            "type",
        }
        selected_cols = {
            "value": [col for col in all_columns if col not in unchecked_columns]
        }

        # Define all possible call values
        all_call_values = [
            "Robust LOSS",
            "Robust GAIN",
            "Permissive LOSS",
            "Permissive Gain",
            "Below threshold",
        ]
        # Default: all selected except "Below threshold"
        default_calls = [call for call in all_call_values if call != "Below threshold"]
        linked_calls = link.get_list("svcalls") if link is not None else None
        selected_calls = {
            "value": (
                [c for c in all_call_values if c in linked_calls]
                if linked_calls is not None
                else list(default_calls)
            )
        }

        # Create a container for the data table
        data_container = ui.column().classes("w-full")

        # Capture the client context for use in callbacks
        from nicegui import context

        page_client = context.client

        with data_container:

            @ui.refreshable
            def render_data_table():
                # The table the Download button reads, set below the toolbar.
                table_ref: Dict[str, Any] = {"dt": None}

                # Filter rows by selected members if 'sample' column exists
                if "sample" in df.columns:
                    rows = [
                        r
                        for r in all_rows
                        if r.get("sample") in selected_members["value"]
                    ]
                else:
                    rows = all_rows

                # Filter rows by selected call values if 'call' column exists
                if "call" in df.columns:
                    rows = [r for r in rows if r.get("call") in selected_calls["value"]]

                ratio_thresholds = build_color_thresholds("ratio")
                zscore_thresholds = build_color_thresholds("zscore")
                call_colors = build_call_colors()

                def make_columns(visible_cols):
                    cols = [
                        {
                            "id": "actions",
                            "header": "",
                            "cellType": "action",
                            "actionName": "view_sv",
                            "actionIcon": "visibility",
                            "actionColor": "#1976d2",
                            "actionTooltip": "View in IGV",
                            "sortable": False,
                        }
                    ]
                    for col in visible_cols:
                        col_def: Dict[str, Any] = {
                            "id": col,
                            "header": get_display_label(col),
                            "group": get_column_group(col),
                            "sorting": get_column_sorting(col),
                            "sortable": True,
                        }
                        if col == "chr:start-end":
                            col_def["cellType"] = "curated_locus"
                            col_def["curatedField"] = "IsCurated"
                            col_def["tooltipField"] = "_curated_tooltip"
                        elif col == "Validation":
                            col_def["cellType"] = "validation"
                        elif col == "Diagnostic":
                            col_def["cellType"] = "diagnostic"
                        elif col == "call":
                            col_def["cellType"] = "cnv_call"
                            col_def["callColors"] = call_colors
                        elif col == "ratio":
                            col_def["cellType"] = "color_scale"
                            col_def["thresholds"] = ratio_thresholds
                        elif col == "zscore":
                            col_def["cellType"] = "color_scale"
                            col_def["thresholds"] = zscore_thresholds
                        elif col == "gene":
                            col_def["cellType"] = "gene_badge"
                            col_def["badgesField"] = "GeneBadges"
                        elif col in _GENE_BADGE_COLUMNS:
                            col_def["cellType"] = "gene_badge"
                            col_def["badgesField"] = f"{col}_badges"
                        else:
                            col_type = get_column_type(col)
                            if col_type in ("int", "float"):
                                col_def["cellType"] = "number"
                        apply_width_constraints(col_def, col)
                        cols.append(col_def)
                    return cols

                with ui.row().classes("items-center gap-4 mt-4 mb-2 w-full"):
                    ui.label(f"Data ({len(rows)} rows)").classes(
                        "text-lg font-semibold text-blue-700"
                    )

                    ui.space()  # Push buttons to the right

                    # Column selector
                    with ui.button("Columns", icon="view_column").props(
                        "outline color=blue size=sm"
                    ):
                        with ui.menu():
                            ui.label("Show/Hide Columns:").classes(
                                "px-4 py-2 font-semibold text-sm"
                            )
                            ui.separator()

                            with ui.column().classes("p-2"):
                                with ui.row().classes("gap-2 mb-2"):
                                    checkboxes: Dict[str, Any] = {}

                                    def select_all():
                                        selected_cols["value"] = list(all_columns)
                                        render_data_table.refresh()

                                    def select_none():
                                        selected_cols["value"] = []
                                        render_data_table.refresh()

                                    ui.button("All", on_click=select_all).props(
                                        "size=sm flat dense"
                                    ).classes("text-xs")
                                    ui.button("None", on_click=select_none).props(
                                        "size=sm flat dense"
                                    ).classes("text-xs")

                                ui.separator()

                                for col in all_columns:
                                    checkboxes[col] = ui.checkbox(
                                        col,
                                        value=col in selected_cols["value"],
                                        on_change=lambda e, c=col: handle_col_change(
                                            c, e.value
                                        ),
                                    ).classes("text-sm")

                    # Call filter
                    with ui.button("Filter Call", icon="filter_list").props(
                        "outline color=blue size=sm"
                    ):
                        with ui.menu():
                            ui.label("Filter by Call:").classes(
                                "px-4 py-2 font-semibold text-sm"
                            )
                            ui.separator()

                            with ui.column().classes("p-2"):
                                with ui.row().classes("gap-2 mb-2"):
                                    call_checkboxes: Dict[str, Any] = {}

                                    def select_all_calls():
                                        selected_calls["value"] = list(all_call_values)
                                        update_call_filter()

                                    def select_none_calls():
                                        selected_calls["value"] = []
                                        update_call_filter()

                                    ui.button("All", on_click=select_all_calls).props(
                                        "size=sm flat dense"
                                    ).classes("text-xs")
                                    ui.button("None", on_click=select_none_calls).props(
                                        "size=sm flat dense"
                                    ).classes("text-xs")

                                ui.separator()

                                for call_value in all_call_values:
                                    call_checkboxes[call_value] = ui.checkbox(
                                        call_value,
                                        value=call_value in selected_calls["value"],
                                        on_change=lambda e, c=call_value: (
                                            handle_call_change(c, e.value)
                                        ),
                                    ).classes("text-sm")

                    # Stats button
                    def show_stats_dialog(current_rows=rows):
                        from collections import Counter

                        with (
                            ui.dialog().props("full-width") as stats_dialog,
                            ui.card().classes("w-full"),
                        ):
                            with ui.column().classes("w-full p-4"):
                                # Header
                                with ui.row().classes(
                                    "items-center justify-between w-full mb-2"
                                ):
                                    with ui.row().classes("items-center gap-3"):
                                        ui.label("SV Statistics").classes(
                                            "text-xl font-bold text-blue-900"
                                        )
                                        ui.label(f"{len(current_rows)} SVs").classes(
                                            "text-sm text-gray-500"
                                        )
                                    ui.button(
                                        icon="close",
                                        on_click=lambda: stats_dialog.close(),
                                    ).props("flat round")

                                # --- Chromosome distribution (stacked bar) ---
                                chrom_counts: Dict[str, Dict[str, int]] = {
                                    c: {} for c in CHROM_ORDER
                                }
                                for r in current_rows:
                                    locus = r.get("chr:start-end", "")
                                    if ":" in locus:
                                        chrom = locus.split(":")[0].replace("chr", "")
                                        status = row_status(r)
                                        if chrom in chrom_counts:
                                            chrom_counts[chrom][status] = (
                                                chrom_counts[chrom].get(status, 0) + 1
                                            )

                                all_statuses = sorted(
                                    {s for cc in chrom_counts.values() for s in cc}
                                )

                                ui.label("SVs per Chromosome").classes(
                                    "text-lg font-semibold text-gray-800 mt-2"
                                )

                                stacked_series = [
                                    {
                                        "name": status,
                                        "type": "bar",
                                        "stack": "total",
                                        "data": [
                                            chrom_counts[c].get(status, 0)
                                            for c in CHROM_ORDER
                                        ],
                                        "itemStyle": {
                                            "color": VALIDATION_COLORS.get(
                                                status, "#94a3b8"
                                            )
                                        },
                                    }
                                    for status in all_statuses
                                ]
                                ui.echart(
                                    {
                                        "tooltip": {
                                            "trigger": "axis",
                                            "axisPointer": {"type": "shadow"},
                                        },
                                        "legend": {"data": all_statuses, "top": 0},
                                        "grid": {"top": 30},
                                        "xAxis": {
                                            "type": "category",
                                            "data": list(CHROM_ORDER),
                                            "name": "Chromosome",
                                        },
                                        "yAxis": {"type": "value", "name": "Count"},
                                        "series": stacked_series,
                                    }
                                ).classes("w-full h-64")

                                # --- Calls per member, then against the cohort ---
                                call_colors_map = build_call_colors()
                                per_member: Dict[str, Dict[str, int]] = {
                                    m: {} for m in selected_members["value"]
                                }
                                for r in current_rows:
                                    member = per_member.setdefault(
                                        r.get("sample", ""), {}
                                    )
                                    call = r.get("call", "N/A")
                                    member[call] = member.get(call, 0) + 1
                                member_calls = sorted(
                                    {c for m in per_member.values() for c in m}
                                )
                                render_sample_count_bars(
                                    per_member,
                                    member_calls,
                                    call_colors_map,
                                    "SVs per Sample (current view)",
                                )
                                render_cohort_comparison(
                                    cohort_wcx_file(store.data_dir, cohort_name),
                                    "wcx",
                                    store.cohorts.get(cohort_name),
                                    list(selected_members["value"]),
                                    unit="SVs",
                                )

                                # --- Pie charts row ---
                                with ui.row().classes("w-full gap-4 flex-wrap mt-4"):
                                    # Call type pie chart
                                    with ui.column().classes("flex-1 min-w-[400px]"):
                                        ui.label("Call Type Distribution").classes(
                                            "text-lg font-semibold text-gray-800"
                                        )
                                        call_counts = Counter(
                                            r.get("call", "N/A") for r in current_rows
                                        )
                                        call_data = [
                                            {
                                                "name": call,
                                                "value": count,
                                                "itemStyle": {
                                                    "color": call_colors_map.get(
                                                        call, "#94a3b8"
                                                    )
                                                },
                                            }
                                            for call, count in call_counts.most_common()
                                        ]
                                        ui.echart(
                                            {
                                                "tooltip": {"trigger": "item"},
                                                "series": [
                                                    {
                                                        "type": "pie",
                                                        "radius": "70%",
                                                        "data": call_data,
                                                        "label": {
                                                            "formatter": "{b}: {c} ({d}%)"
                                                        },
                                                    }
                                                ],
                                            }
                                        ).classes("w-full h-64")

                                    # Validation status pie chart
                                    with ui.column().classes("flex-1 min-w-[400px]"):
                                        ui.label("Validation Status").classes(
                                            "text-lg font-semibold text-gray-800"
                                        )
                                        val_counts = Counter(
                                            row_status(r) for r in current_rows
                                        )
                                        val_data = [
                                            {
                                                "name": status,
                                                "value": count,
                                                "itemStyle": {
                                                    "color": VALIDATION_COLORS.get(
                                                        status, "#94a3b8"
                                                    )
                                                },
                                            }
                                            for status, count in val_counts.most_common()
                                        ]
                                        ui.echart(
                                            {
                                                "tooltip": {"trigger": "item"},
                                                "series": [
                                                    {
                                                        "type": "pie",
                                                        "radius": "70%",
                                                        "data": val_data,
                                                        "label": {
                                                            "formatter": "{b}: {c} ({d}%)"
                                                        },
                                                    }
                                                ],
                                            }
                                        ).classes("w-full h-64")

                        stats_dialog.open()

                    ui.button(
                        "Stats",
                        icon="bar_chart",
                        on_click=show_stats_dialog,
                    ).props("outline color=blue size=sm")

                    def export() -> str:
                        """The calls as filtered and sorted, columns shown."""
                        table = table_ref.get("dt")
                        if table is None:
                            return ""
                        columns = [
                            c for c in selected_cols["value"] if is_export_column(c)
                        ]
                        return rows_to_tsv(table.rows, columns)

                    download_button(
                        [
                            Download(
                                "calls",
                                "The calls shown, with the columns shown",
                                lambda: export_filename(family_id, "wisecondorx"),
                                export,
                            )
                        ],
                        mark="download-svs",
                    )

                def _on_save_refresh():
                    """Refresh callback for validation/diagnostic saves."""
                    reload_validations()
                    with page_client:
                        for rfn in data_table_refreshers:
                            rfn()

                def on_row_action(e):
                    action = e.get("action", "")
                    row_data = e.get("row", {})
                    locus = row_data.get("chr:start-end", "")
                    sample_id = row_data.get("sample", "")

                    if not locus or not sample_id:
                        ui.notify(
                            "Missing locus or sample information",
                            type="warning",
                        )
                        return

                    if action == "open_diagnostic":
                        # Extract gene symbols from gene column
                        gene_str = row_data.get("gene", "")
                        gene_symbols = []
                        if gene_str and gene_str != "-":
                            for gp in str(gene_str).split(","):
                                sym = gp.split(":")[0].strip()
                                if sym:
                                    gene_symbols.append(sym)
                        gene = ", ".join(gene_symbols) if gene_symbols else ""

                        # Impact from call type
                        sv_call = str(row_data.get("call", "")).upper()
                        if "GAIN" in sv_call:
                            impact = "GAIN"
                        elif "LOSS" in sv_call:
                            impact = "LOSS"
                        else:
                            impact = sv_call

                        # Use original locus + sv_type for variant key
                        # Must match the full_variant_key format used in
                        # reload_validations() and sv_dialog.py
                        orig_locus = row_data.get("_original_locus", locus)
                        sv_type = infer_sv_type(row_data)
                        full_variant_key = f"{orig_locus}:{sv_type}"
                        diag_file = store.data_dir / "diagnostics" / "svs.tsv"
                        show_diagnostic_dialog(
                            details=wisecondorx_snapshot(row_data),
                            family_id=family_id,
                            variant_key=full_variant_key,
                            gene=gene,
                            impact=impact,
                            sample=sample_id,
                            variant_type="sv",
                            diagnostic_file=diag_file,
                            on_save_callback=lambda s: _on_save_refresh(),
                        )
                    else:
                        # Default: open SV validation dialog
                        try:
                            locus_to_parse = row_data.get("OriginalLocus", locus)
                            parts = locus_to_parse.split(":")
                            if len(parts) == 2:
                                chrom = parts[0]
                                range_parts = parts[1].split("-")
                                if len(range_parts) == 2:
                                    start = range_parts[0]
                                    end = range_parts[1]

                                    show_sv_dialog(
                                        cohort_name=cohort_name,
                                        family_id=family_id,
                                        chrom=chrom,
                                        start=start,
                                        end=end,
                                        sample=sample_id,
                                        sv_data=row_data,
                                        on_validation_saved=_on_save_refresh,
                                    )
                                else:
                                    ui.notify(
                                        "Invalid locus format. Expected chr:start-end",
                                        type="warning",
                                    )
                            else:
                                ui.notify(
                                    "Invalid locus format. Expected chr:start-end",
                                    type="warning",
                                )
                        except Exception as ex:
                            ui.notify(
                                f"Error parsing locus: {ex}",
                                type="warning",
                            )

                with ui.card().classes("w-full"):
                    table_ref["dt"] = DataTable(
                        columns=make_columns(selected_cols["value"]),
                        rows=rows,
                        pagination={"rowsPerPage": 10},
                        on_row_action=on_row_action,
                    )

                def handle_col_change(col_name, is_checked):
                    if is_checked and col_name not in selected_cols["value"]:
                        selected_cols["value"].append(col_name)
                    elif not is_checked and col_name in selected_cols["value"]:
                        selected_cols["value"].remove(col_name)

                    # Reorder to match all_columns order
                    selected_cols["value"] = [
                        col for col in all_columns if col in selected_cols["value"]
                    ]

                    render_data_table.refresh()

                def handle_call_change(call_value, is_checked):
                    if is_checked and call_value not in selected_calls["value"]:
                        selected_calls["value"].append(call_value)
                    elif not is_checked and call_value in selected_calls["value"]:
                        selected_calls["value"].remove(call_value)
                    update_call_filter()

                def update_call_filter():
                    render_data_table.refresh()
                    if link is not None:
                        link.set(
                            "svcalls", selected_calls["value"], default=default_calls
                        )
                        link.push()

            data_table_refreshers.append(render_data_table.refresh)
            render_data_table()

    except Exception as e:
        ui.label(f"Error reading file: {e}").classes("text-red-500 mt-4")
