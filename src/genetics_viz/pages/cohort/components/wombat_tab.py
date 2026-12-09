"""SNVs/Indels tab of the family page (Wombat results).

A De novo sub-tab first, then one sub-tab per other Wombat config of the
family, each built when first shown: the rows and columns come from
``wombat_rows``, the filters from ``wombat_filters``, the Stats dialog from
``wombat_stats``.

The De novo sub-tab shows the Wombat config the ``denovo`` step reads (its
inputs name it; without the step, ``de_novo_mutations`` or the first
``de_?novo`` config), that config's own sub-tab left out. With the step's
tables each row carries its evidence and flags (``utils/denovo.py``), the
Strict filter is on, and the Wombat exclusions (LCR, gnomAD, MNV) are off:
the step's masks replace them. ``wombat_denovo`` draws its own parts.
"""

from __future__ import annotations

import asyncio
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

import polars as pl
from nicegui import ui

from genetics_viz.components.column_selector import build_column_selector
from genetics_viz.components.diagnostic_dialog import show_diagnostic_dialog
from genetics_viz.components.download_button import Download, download_button
from genetics_viz.components.filters import notify_unknown_terms
from genetics_viz.components.freq_card import render_freq_note, render_outside_note
from genetics_viz.components.page_link import PageLink, decode_sorting, encode_sorting
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.components.variant_dialog import show_variant_dialog
from genetics_viz.models import Family
from genetics_viz.pages.cohort.components.wombat_filters import (
    LINK_KEYS,
    filters_from_link,
    filters_to_link,
    WombatFilters,
    apply_filters,
    render_filter_panel,
)
from genetics_viz.pages.cohort.components.wombat_rows import (
    add_curation_status,
    add_variant_counts,
    build_rows,
    count_rows,
    DENOVO_CONFIG,
    find_wombat_files,
    load_config_frame,
    presort_rows,
    table_columns,
    variant_key,
    wombat_columns,
    wombat_file_pattern,
)
from genetics_viz.pages.cohort.components.wombat_stats import show_wombat_stats_dialog
from genetics_viz.pages.cohort.components.wombat_denovo import (
    filter_from_link as denovo_filter_from_link,
    filter_to_link as denovo_filter_to_link,
    missing_validations,
    render_child_summary,
    render_curation_banner,
    render_denovo_filter,
)
from genetics_viz.utils import acmg_auto, denovo, freq
from genetics_viz.utils.denovo import DenovoData, DenovoFilter
from genetics_viz.utils import gene_index
from genetics_viz.utils.auth import can_write
from genetics_viz.utils.data import user_data_dirs
from genetics_viz.utils.export import export_filename, is_export_column, rows_to_tsv
from genetics_viz.utils.gene_scoring import get_gene_scorer
from genetics_viz.utils.genesets import geneset_sources
from genetics_viz.utils.sample_counts import cohort_wombat_file
from genetics_viz.utils.sample_qc import (
    FlagRow,
    denovo_risk,
    flag_title,
    gates_denovo,
    load_family_qc,
)
from genetics_viz.utils.sample_qc_acks import (
    ack_summary,
    load_acks,
)
from genetics_viz.utils.sharding import get_family_path
from genetics_viz.utils.view_presets import VIEW_PRESETS, select_preset_for_config
from genetics_viz.utils.diagnostic_snapshot import snv_snapshot
from genetics_viz.utils.wombat import aggregate_by_variant

logger = logging.getLogger(__name__)


def probe_wombat_data(data_dir: Path, family_id: str) -> bool:
    """Check whether any wombat result files exist for this family."""
    wombat_dir = get_family_path(data_dir, family_id) / "wombat"
    if not wombat_dir.exists():
        return False
    pattern = wombat_file_pattern(family_id)
    return any(pattern.match(f.name) for f in wombat_dir.glob("*.tsv"))


#: Wombat configs whose calls are de novo mutations.
_DENOVO_CONFIG = DENOVO_CONFIG

#: The De novo sub-tab's name and link value (``wcfg``).
DENOVO_TAB = "denovo"
#: Its preset when the denovo step's evidence is there.
_DENOVO_PRESET = "De novo View"


@dataclass
class _DenovoQC:
    """The family's Sample QC flags that make its de novo calls unreliable."""

    risky: List[FlagRow]
    acks: Any

    @property
    def gate(self) -> List[FlagRow]:
        """The wrong relationships among them: the de novo table is held back."""
        return gates_denovo(self.risky)


def _denovo_qc(store: Any, family_id: str) -> Optional[_DenovoQC]:
    """The flags that doubt the family's de novo calls, or ``None``.

    A parent who is not the parent, a swapped, duplicated or contaminated
    sample: each turns inherited variants into apparent de novo calls. Only the
    family's own QC files are read (a few KB, cached).

    A flag a curator acknowledged as explained (known MZ twins, say) is left
    out. One acknowledged as a confirmed issue stays: the calls are still
    unreliable, and the warning says it was confirmed.
    """
    try:
        qc = load_family_qc(store.data_dir, family_id)
    except Exception:
        logger.warning("Failed to read sample QC of %s", family_id, exc_info=True)
        return None
    if qc is None:
        return None
    acks = load_acks(store.data_dir)
    risky = [
        f
        for f in denovo_risk(
            qc.flags, [r.get("sample") or "" for r in qc.sample_rows()]
        )
        if f not in acks or acks[f].status != "explained"
    ]
    return _DenovoQC(risky, acks) if risky else None


def _render_denovo_qc_warning(
    qc: _DenovoQC, on_open_qc: Optional[Callable[[], None]]
) -> None:
    """A warning above a de novo table when sample QC doubts the trio."""
    show_detail = can_write()
    with (
        ui.row()
        .classes(
            "w-full items-start gap-2 p-3 mb-2 rounded border border-amber-400"
            " bg-amber-50 no-wrap"
        )
        .mark("denovo-qc-warning")
    ):
        ui.icon("warning", color="amber-9").classes("mt-0.5")
        with ui.column().classes("gap-0 min-w-0 flex-1"):
            ui.label(
                "Sample QC: de novo calls of this family may be unreliable."
            ).classes("font-semibold text-amber-900")
            if show_detail:
                for f in qc.risky:
                    ack = qc.acks.get(f)
                    ui.label(
                        f"{flag_title(f, True)} — {' – '.join(f.samples)}"
                        + (f": {f.evidence}" if f.evidence else "")
                        + (f" ({ack_summary(f, ack, True)})" if ack else "")
                    ).classes("text-sm text-amber-900")
            else:
                ui.label(
                    "Sample QC flags a pedigree or sample issue in this family"
                    " (relationship, duplicate or contamination)."
                ).classes("text-sm text-amber-900")
        if on_open_qc is not None:
            ui.button("Sample QC", on_click=on_open_qc).props(
                "flat dense no-caps color=amber-10"
            )


def _config_card(wf: Dict[str, Any]) -> None:
    with ui.card().classes("w-full p-4"):
        ui.label(f"Wombat Configuration: {wf['wombat_config']}").classes(
            "text-lg font-semibold text-blue-700 mb-2"
        )
        with ui.row().classes("gap-4 mb-4"):
            ui.label("VEP Config:").classes("font-semibold")
            ui.badge(wf["vep_config"]).props("color=indigo")
        with ui.row().classes("gap-4"):
            ui.label("File Path:").classes("font-semibold")
            ui.label(str(wf["file_path"])).classes("text-sm text-gray-600 font-mono")


@dataclass
class _Prepared:
    """One config's rows, built (off the event loop when held back)."""

    df_columns: List[str]
    has_sample: bool
    rows: List[Dict[str, Any]]
    unknown_consequences: Any
    unknown_clinvar: Any
    #: Rows the denovo step has no evidence for (with its tables only).
    not_assessed: int = 0
    #: What could be subtracted for the numbers outside the family
    #: (``freq.FamilyShare.status``), with the cohort's frequencies.
    outside: Optional[str] = None


@dataclass(frozen=True)
class _CountScope:
    """Where the variant counts look: taken on the event loop (the user's dirs)."""

    data_dirs: List[str]
    cohort: str
    cohort_size: int


def _count_scope(store: Any, cohort_name: str) -> _CountScope:
    cohort = store.cohorts.get(cohort_name)
    size = (
        len({s.sample_id for f in cohort.families.values() for s in f.samples})
        if cohort is not None
        else 0
    )
    return _CountScope(user_data_dirs(), cohort_name, size)


def _prepare(
    df: pl.DataFrame,
    data_dir: Path,
    family_id: str,
    family: Optional[Family],
    scope: _CountScope,
    gene_scorer: Any = None,
    load_counts: bool = False,
    evidence: Optional[DenovoData] = None,
    freq_version: Optional[freq.FreqVersion] = None,
) -> _Prepared:
    """One row per variant and sample (other columns joined), badged.

    The cohort and all-cohort counts come from the gene index in memory;
    ``load_counts`` (off the event loop only) reads it from disk if need be.
    ``evidence``: the denovo step's tables, joined on variant and child.
    ``freq_version``: the cohort's frequencies (the freq step), joined on the
    variant: from its sites, or AC 0 and AN from its arrays.
    """
    df = aggregate_by_variant(df)
    rows, unknown_consequences, unknown_clinvar = build_rows(
        df, data_dir, family_id, family, gene_scorer
    )
    here = str(data_dir)
    counts = gene_index.variant_counts(
        (r.get("Variant") for r in rows), scope.data_dirs, load=load_counts
    )
    add_variant_counts(
        rows,
        counts if gene_index.counts_loaded(here) else None,
        here,
        scope.cohort,
        scope.cohort_size,
        scope.cohort in gene_index.indexed_cohorts(here),
    )
    columns = list(df.columns)
    outside = None
    try:
        if freq.add_freq_columns(freq_version, rows):
            columns += freq.FREQ_COLUMNS
            share = freq.add_outside_columns(freq_version, data_dir, family_id, rows)
            columns += freq.OUT_COLUMNS
            outside = share.status if share is not None else None
    except Exception:
        logger.warning("Cannot read the cohort frequencies", exc_info=True)
    not_assessed = 0
    if evidence is not None:
        not_assessed = denovo.add_evidence(rows, evidence)
        columns += denovo.EVIDENCE_COLUMNS
    return _Prepared(
        columns,
        "sample" in df.columns,
        rows,
        unknown_consequences,
        unknown_clinvar,
        not_assessed,
        outside,
    )


@dataclass
class _ConfigView:
    """One config's sub-tab: its rows and columns, and what the user chose."""

    has_sample: bool
    all_rows: List[Dict[str, Any]]
    all_columns: List[str]
    selected_cols: Dict[str, List[str]]
    selected_preset: Dict[str, str]
    filters: WombatFilters = field(default_factory=WombatFilters)
    # Sorting and page, kept across refreshes
    table_state: Dict[str, Any] = field(
        default_factory=lambda: {"sorting": [], "page": 0}
    )
    table: Optional[DataTable] = None
    family: Optional[Family] = None
    #: The De novo sub-tab's flag filter, with the denovo step's tables.
    denovo: Optional[DenovoFilter] = None
    #: The view presets offered (``_Tab.presets``).
    presets: List[Dict[str, Any]] = field(default_factory=lambda: VIEW_PRESETS)

    def row_for(self, sent: Dict[str, Any]) -> Dict[str, Any]:
        """The Python row of a row sent back by the table, else the one sent."""
        key, sample = sent.get("Variant"), sent.get("sample")
        return next(
            (
                r
                for r in self.all_rows
                if r.get("Variant") == key and r.get("sample") == sample
            ),
            sent,
        )

    def diagnostic_details(self, row: Dict[str, Any], source: str) -> Dict[str, str]:
        samples = self.family.samples if self.family else []
        sex = next((s.sex for s in samples if s.sample_id == row.get("sample")), None)
        return snv_snapshot(
            row,
            source=source,
            rows=self.all_rows,
            phenotypes={s.sample_id: s.phenotype for s in samples},
            sex=sex,
        )


class _WombatLink:
    """The Wombat tab's part of the page link.

    It holds the shown config (``wcfg``) and that config's filters, sorting
    (``wsort``) and page (``wpage``). The other configs keep their own state
    while hidden, but only the shown one is in the link.
    """

    def __init__(self, link: Optional[PageLink], default_cfg: str, shown: str):
        self.link = link
        self.default_cfg = default_cfg
        self.current = shown
        self.views: Dict[str, _ConfigView] = {}

    def initial_state(
        self, cfg: str, exclusions: bool = True, with_denovo: bool = False
    ) -> tuple[WombatFilters, Dict[str, Any], Optional[DenovoFilter]]:
        """The filters, table state and de novo filter a config opens with.

        The link's apply to the config it names, once: a config opened later
        starts from the defaults. ``exclusions``: the Wombat exclusions'
        default; ``with_denovo``: the config has a de novo filter.
        """
        if self.link is not None and cfg == self.current and not self.views:
            page = self.link.get("wpage") or "0"
            return (
                filters_from_link(self.link, exclusions),
                {
                    "sorting": decode_sorting(self.link.get("wsort")),
                    "page": int(page) if page.isdigit() else 0,
                },
                denovo_filter_from_link(self.link) if with_denovo else None,
            )
        return (
            WombatFilters(exclusions=exclusions),
            {"sorting": [], "page": 0},
            DenovoFilter() if with_denovo else None,
        )

    def register(self, cfg: str, view: _ConfigView) -> None:
        self.views[cfg] = view

    def show(self, cfg: str) -> None:
        self.current = cfg
        self.write()

    def changed(self, cfg: str) -> None:
        if cfg == self.current:
            self.write()

    def write(self) -> None:
        if self.link is None:
            return
        self.link.set("wcfg", self.current, default=self.default_cfg)
        view = self.views.get(self.current)
        if view is None:
            self.link.drop(*LINK_KEYS, "wsort", "wpage")
            denovo_filter_to_link(None, self.link)
        else:
            filters_to_link(view.filters, self.link)
            denovo_filter_to_link(view.denovo, self.link)
            self.link.set("wsort", encode_sorting(view.table_state.get("sorting", [])))
            self.link.set("wpage", view.table_state.get("page", 0), default=0)
        self.link.push()


def render_wombat_tab(
    store: Any,
    family_id: str,
    cohort_name: str,
    selected_members: Dict[str, List[str]],
    data_table_refreshers: List[Callable[[], None]],
    family: Optional[Family] = None,
    on_open_qc: Optional[Callable[[], None]] = None,
    link: Optional[PageLink] = None,
    on_review_changed: Optional[Callable[[], None]] = None,
) -> None:
    """Render the Wombat tab panel content.

    Args:
        store: DataStore instance
        family_id: Family ID
        cohort_name: Cohort name
        selected_members: Dict with 'value' key containing list of selected member IDs
        data_table_refreshers: List to append refresh functions to
        family: The family's pedigree, for the MOI column's sex and parental
            phenotypes
        on_open_qc: Opens the family's Sample QC tab, from the de novo warning
        link: The page link: the shown config, its filters, sorting and page
        on_review_changed: Called after a validation or diagnostic is saved,
            so the tab's review badge recounts
    """
    wombat_dir = get_family_path(store.data_dir, family_id) / "wombat"

    if not wombat_dir.exists():
        ui.label(f"No wombat directory found at: {wombat_dir}").classes(
            "text-gray-500 italic"
        )
        return

    wombat_files = find_wombat_files(wombat_dir, family_id)
    if not wombat_files:
        ui.label(
            f"No wombat TSV files found matching pattern in: {wombat_dir}"
        ).classes("text-gray-500 italic")
        return

    # Gene sets for the filter menu (shared across all configs): the user's
    # tiers, GeneTrek's lists and the data directory's params/genesets/*.tsv
    available_genesets = geneset_sources(store.data_dir, get_gene_scorer())

    # The denovo step's tables (the cohort's when as new: they know
    # RECURRENT), and the Wombat config its De novo sub-tab shows.
    cohort = getattr(store, "cohorts", {}).get(cohort_name) if cohort_name else None
    try:
        evidence = denovo.load_family_denovo(store.data_dir, family_id, cohort)
    except Exception:
        logger.warning(
            "Failed to read the denovo tables of %s", family_id, exc_info=True
        )
        evidence = None
    source = denovo.denovo_source(wombat_files, evidence)
    if source is None:
        evidence = None
    # The cohort's frequencies: the version its freq label's ``current`` names
    try:
        freq_version = freq.cohort_freq_version(cohort)
    except Exception:
        logger.warning(
            "Cannot read the freq versions of %s", cohort_name, exc_info=True
        )
        freq_version = None
    # Sub-tab key -> Wombat file: De novo first, then every other config.
    entries: Dict[str, Dict[str, Any]] = {}
    if source is not None:
        entries[DENOVO_TAB] = source
    for wf in wombat_files:
        if wf is not source:
            entries[wf["wombat_config"]] = wf

    # De novo configs of a family whose Sample QC finds a wrong relationship
    # are held back: their table is mostly inherited variants read as de
    # novo, tens of thousands of rows. Only counted, loaded on request.
    denovo_qc = (
        _denovo_qc(store, family_id)
        if any(_DENOVO_CONFIG.search(wf["wombat_config"]) for wf in wombat_files)
        else None
    )
    held_back = denovo_qc is not None and bool(denovo_qc.gate)

    # Pre-load DataFrames to determine which configs have data
    config_dfs: Dict[str, pl.DataFrame] = {}
    held: Dict[str, int] = {}
    for key, wf in entries.items():
        if held_back and _DENOVO_CONFIG.search(wf["wombat_config"]):
            n = count_rows(wf["file_path"])
            if n:
                held[key] = n
            continue
        df = load_config_frame(wf["file_path"])
        if df is not None:
            config_dfs[key] = df

    def tab_label(key: str, n: int) -> str:
        if key != DENOVO_TAB:
            return f"{key} ({n})"
        if evidence is not None and "strict" in evidence.dnm.columns:
            strict = evidence.dnm.filter(pl.col("strict") == "yes").height
            return f"De novo ({strict} strict / {evidence.dnm.height})"
        return f"De novo ({n})"

    # Create subtabs — disable empty ones, add variant count badges
    with ui.tabs().classes("w-full").mark("wombat-subtabs") as wombat_subtabs:
        subtab_refs = {}
        for key, wf in entries.items():
            plain = "De novo" if key == DENOVO_TAB else key
            if key in config_dfs:
                tab = ui.tab(key, label=tab_label(key, len(config_dfs[key])))
            elif key in held:
                tab = ui.tab(key, label=f"{plain} ({held[key]})", icon="warning")
                tab.tooltip("Not loaded: Sample QC finds a wrong relationship")
            else:
                tab = ui.tab(key, label=plain).props("disable")
            if key == DENOVO_TAB:
                tab.tooltip(
                    f"Wombat {wf['wombat_config']}"
                    + (
                        f", with the denovo step's evidence ({evidence.label})"
                        if evidence is not None
                        else " (the denovo step has not run for this family)"
                    )
                )
            subtab_refs[key] = tab

    # Pick first enabled sub-tab as default, a loaded one before a held one
    first_active_name = next(
        (key for key in entries if key in config_dfs),
        next(iter(held), next(iter(entries))),
    )
    # A shared link names the config to show, when it has variants. An older
    # link names the de novo config itself.
    default_cfg = first_active_name
    linked_cfg = link.get("wcfg") if link is not None else None
    if source is not None and linked_cfg == source["wombat_config"]:
        linked_cfg = DENOVO_TAB
    if linked_cfg in config_dfs or linked_cfg in held:
        first_active_name = linked_cfg
    first_active = subtab_refs[first_active_name]
    tab = _Tab(
        store=store,
        family_id=family_id,
        cohort_name=cohort_name,
        selected_members=selected_members,
        data_table_refreshers=data_table_refreshers,
        available_genesets=available_genesets,
        family=family,
        on_open_qc=on_open_qc,
        link=_WombatLink(link, default_cfg, first_active_name),
        denovo_qc=denovo_qc,
        on_review_changed=on_review_changed,
        evidence=evidence,
        freq_version=freq_version,
    )

    # Each sub-tab is built the first time it is shown, as the family page's
    # tabs are: a config nobody opens costs nothing. Keyed by sub-tab name,
    # which is the tab name the "update:model-value" event reports.
    unbuilt_panels: Dict[str, tuple] = {}

    with (
        ui.tab_panels(wombat_subtabs, value=first_active)
        .props("keep-alive")
        .classes("w-full")
    ):
        for key, wf in entries.items():
            with ui.tab_panel(subtab_refs[key]):
                if key not in config_dfs and key not in held:
                    ui.label("No variants found").classes("text-gray-500 italic mt-4")
                    continue

                with ui.element("div").classes("w-full") as panel_slot:
                    with ui.column().classes("w-full items-center py-16"):
                        ui.spinner(size="xl", color="blue")

            def build_panel(wf=wf, key=key) -> None:
                if key in held:
                    _render_held_panel(tab, wf, held[key], key)
                else:
                    _render_config_panel(tab, wf, config_dfs[key], key)

            unbuilt_panels[key] = (panel_slot, build_panel)

    def build_subtab(key: str) -> None:
        entry = unbuilt_panels.pop(key, None)
        if entry is None:
            return
        panel_slot, build_panel = entry
        panel_slot.clear()
        with panel_slot:
            build_panel()

    def on_subtab_change(e) -> None:
        tab.link.show(e.args)
        if e.args in unbuilt_panels:
            ui.timer(0.1, lambda: build_subtab(e.args), once=True)

    wombat_subtabs.on("update:model-value", on_subtab_change)
    build_subtab(first_active_name)


@dataclass
class _Tab:
    """What every config's sub-tab of one family needs."""

    store: Any
    family_id: str
    cohort_name: str
    selected_members: Dict[str, List[str]]
    data_table_refreshers: List[Callable[[], None]]
    available_genesets: List[Any]
    family: Optional[Family]
    on_open_qc: Optional[Callable[[], None]]
    link: _WombatLink
    denovo_qc: Optional[_DenovoQC]
    #: Called after a validation or diagnostic is saved: the tab's badge.
    on_review_changed: Optional[Callable[[], None]] = None
    #: The denovo step's tables, for the De novo sub-tab.
    evidence: Optional[DenovoData] = None
    #: The cohort's frequencies (the freq step), when it has a version.
    freq_version: Optional[freq.FreqVersion] = None

    @property
    def with_freq(self) -> bool:
        """The cohort has a frequency version this app reads."""
        return self.freq_version is not None and self.freq_version.supported

    @property
    def presets(self) -> List[Dict[str, Any]]:
        """The view presets: with the cohort's frequencies in place of the
        carrier frequency, when it has a version this app reads."""
        if self.with_freq:
            return freq.presets_with_freq(VIEW_PRESETS)
        return VIEW_PRESETS

    def evidence_for(self, key: str) -> Optional[DenovoData]:
        return self.evidence if key == DENOVO_TAB else None


def _render_denovo_header(tab: _Tab, key: str) -> None:
    """Above the De novo table: the step's per-child summary, or its absence."""
    if key != DENOVO_TAB:
        return
    if tab.evidence is None:
        ui.label(
            "The denovo step has not run for this family: no evidence, flags or"
            " strict filter, only the Wombat de novo calls."
        ).classes("text-sm text-gray-500 italic").mark("denovo-not-run")
        return
    render_child_summary(tab.evidence, tab.selected_members["value"])


def _render_config_panel(
    tab: _Tab, wf: Dict[str, Any], df: pl.DataFrame, key: str
) -> None:
    """One config's sub-tab: the config card, the filters and the table."""
    if _DENOVO_CONFIG.search(wf["wombat_config"]) and tab.denovo_qc is not None:
        _render_denovo_qc_warning(tab.denovo_qc, tab.on_open_qc)
    _config_card(wf)
    render_freq_note(tab.freq_version, tab.family_id)
    _render_denovo_header(tab, key)
    try:
        prepared = _prepare(
            df,
            tab.store.data_dir,
            tab.family_id,
            tab.family,
            _count_scope(tab.store, tab.cohort_name),
            evidence=tab.evidence_for(key),
            freq_version=tab.freq_version,
        )
    except pl.exceptions.NoDataError:
        ui.label("No data available").classes("text-gray-500 italic mt-4")
        return
    except Exception as e:
        ui.label(f"Error reading file: {e}").classes("text-red-500 mt-4")
        return
    _render_prepared(tab, wf, prepared, key)


def _rows(n: int) -> str:
    return f"{n:,} row" + ("" if n == 1 else "s")


def _render_held_panel(tab: _Tab, wf: Dict[str, Any], n_rows: int, key: str) -> None:
    """A de novo config held back by Sample QC: the warning, and Load anyway."""
    assert tab.denovo_qc is not None
    _render_denovo_qc_warning(tab.denovo_qc, tab.on_open_qc)
    _config_card(wf)
    render_freq_note(tab.freq_version, tab.family_id)
    _render_denovo_header(tab, key)
    slot = ui.column().classes("w-full")
    with slot:
        with (
            ui.row()
            .classes(
                "w-full items-center gap-3 p-3 mt-2 rounded border border-gray-300"
                " bg-gray-50 no-wrap"
            )
            .mark("denovo-held")
        ):
            ui.icon("pause_circle", color="grey-8", size="sm")
            ui.label(
                f"Not loaded: {_rows(n_rows)}. Sample QC finds a wrong"
                " relationship in this family, so most of these calls are likely"
                " inherited variants read as de novo."
            ).classes("text-sm text-gray-800 flex-1 min-w-0")
            button = (
                ui.button("Load anyway", icon="download")
                .props("outline color=grey-9 size=sm no-caps")
                .mark("denovo-load-anyway")
            )

    async def load_anyway() -> None:
        button.disable()
        scorer = get_gene_scorer()
        scope = _count_scope(tab.store, tab.cohort_name)
        slot.clear()
        with slot:
            with ui.column().classes("w-full items-center py-16"):
                ui.spinner(size="xl", color="blue")
                ui.label(f"Loading {_rows(n_rows)}…").classes("text-gray-500")
        try:
            df = await asyncio.to_thread(load_config_frame, wf["file_path"])
            prepared = (
                await asyncio.to_thread(
                    _prepare,
                    df,
                    tab.store.data_dir,
                    tab.family_id,
                    tab.family,
                    scope,
                    scorer,
                    True,
                    tab.evidence_for(key),
                    tab.freq_version,
                )
                if df is not None
                else None
            )
        except Exception as e:
            logger.warning("Failed to load %s", wf["file_path"], exc_info=True)
            slot.clear()
            with slot:
                ui.label(f"Error reading file: {e}").classes("text-red-500 mt-4")
            return
        slot.clear()
        with slot:
            if prepared is None:
                ui.label("No variants found").classes("text-gray-500 italic mt-4")
            else:
                _render_prepared(tab, wf, prepared, key)

    button.on_click(load_anyway)


def _render_prepared(
    tab: _Tab, wf: Dict[str, Any], prepared: _Prepared, key: str
) -> None:
    """The filters and the table of a config whose rows are built.

    ``key`` is the sub-tab's: the config name, or :data:`DENOVO_TAB`.
    """
    config_name = wf["wombat_config"]
    wombat_link = tab.link
    notify_unknown_terms(prepared.unknown_consequences, prepared.unknown_clinvar)
    render_outside_note(prepared.outside, tab.freq_version, tab.family_id)
    with_denovo = tab.evidence_for(key) is not None

    all_columns = wombat_columns(prepared.df_columns)
    # Auto-select preset based on keywords, its columns that the data has
    initial_preset = (
        next((p for p in tab.presets if p["name"] == _DENOVO_PRESET), None)
        if with_denovo
        else None
    ) or select_preset_for_config(config_name, tab.presets)
    filters, table_state, denovo_filter = wombat_link.initial_state(
        key, exclusions=not with_denovo, with_denovo=with_denovo
    )
    view = _ConfigView(
        has_sample=prepared.has_sample,
        all_rows=prepared.rows,
        all_columns=all_columns,
        selected_cols={
            "value": [c for c in initial_preset.get("columns", []) if c in all_columns]
        },
        selected_preset={"name": initial_preset["name"]},
        filters=filters,
        table_state=table_state,
        family=tab.family,
        denovo=denovo_filter,
        presets=tab.presets,
    )
    wombat_link.register(key, view)

    # Capture the client context for use in callbacks
    from nicegui import context

    page_client = context.client

    with ui.column().classes("w-full"):

        def filters_changed() -> None:
            # A filter change shows the first page again
            view.table_state["page"] = 0
            render_data_table.refresh()
            wombat_link.changed(key)

        if view.denovo is not None:
            present = {
                f for r in view.all_rows for f in denovo.split_flags(r.get("dnm_flags"))
            }
            render_denovo_filter(view.denovo, present, on_change=filters_changed)
            if prepared.not_assessed:
                ui.label(
                    f"{prepared.not_assessed} candidate(s) have no evidence: the"
                    " denovo tables predate the Wombat de novo table. They are"
                    " marked Not assessed and shown in Strict view."
                ).classes("text-sm text-amber-800").mark("denovo-not-assessed")

        def show_all_candidates() -> None:
            if view.denovo is not None:
                view.denovo.mode["value"] = "all"
                view.denovo.hide["value"] = []
                view.denovo.only["value"] = []
            for state in (
                view.filters.exclude_lcr,
                view.filters.exclude_gnomad,
                view.filters.exclude_mnv,
            ):
                state["value"] = False
            view.filters.max_f_af["value"] = None
            view.filters.max_families["value"] = None
            filters_panel.refresh()
            filters_changed()

        @ui.refreshable
        def filters_panel() -> None:
            render_filter_panel(
                view.filters,
                tab.available_genesets,
                on_change=filters_changed,
                with_freq=tab.with_freq,
            )

        filters_panel()

        @ui.refreshable
        def render_data_table() -> None:
            _render_table(
                view,
                tab.store,
                tab.family_id,
                tab.cohort_name,
                wf,
                tab.selected_members,
                tab.available_genesets,
                on_curation_saved=refresh_curation,
                on_table_change=lambda: wombat_link.changed(key),
                on_show_all=show_all_candidates,
                is_denovo=key == DENOVO_TAB,
            )

        def refresh_curation() -> None:
            """Reload validation + diagnostic data for all rows and refresh table."""
            add_curation_status(view.all_rows, tab.store.data_dir, tab.family_id)
            with page_client:
                for rfn in tab.data_table_refreshers:
                    rfn()
                if tab.on_review_changed is not None:
                    tab.on_review_changed()

        tab.data_table_refreshers.append(render_data_table.refresh)
        render_data_table()


def _render_table(
    view: _ConfigView,
    store: Any,
    family_id: str,
    cohort_name: str,
    wf: Dict[str, Any],
    selected_members: Dict[str, List[str]],
    available_genesets: List[Any],
    on_curation_saved: Callable[[], None],
    on_table_change: Callable[[], None],
    on_show_all: Optional[Callable[[], None]] = None,
    is_denovo: bool = False,
) -> None:
    """The count, preset, Columns/Stats/Download row, then the table itself.

    On the De novo sub-tab a banner lists the curated de novo calls the
    filters hide, and the validated ones with no row at all.
    """
    config_name = wf["wombat_config"]

    # Filter rows by selected members
    if view.has_sample:
        rows = [
            r for r in view.all_rows if r.get("sample") in selected_members["value"]
        ]
    else:
        rows = view.all_rows
    total_before_filters = len(rows)
    member_rows = rows
    rows = apply_filters(rows, view.filters, available_genesets)
    if view.denovo is not None:
        rows = denovo.apply_denovo_filter(rows, view.denovo)
    if is_denovo:
        try:
            missing = [
                m
                for m in missing_validations(store.data_dir, family_id, view.all_rows)
                if m["sample"] in selected_members["value"]
            ]
        except Exception:
            logger.warning("Failed to read the validations", exc_info=True)
            missing = []
        render_curation_banner(
            denovo.hidden_curated(member_rows, rows), missing, on_show_all
        )
    columns = table_columns(view.all_columns)

    def _apply_col_visibility():
        """Push current column selection to JS table."""
        if view.table is not None:
            visible = ["actions"] + list(view.selected_cols["value"])
            view.table.set_column_visibility(visible)

    with ui.row().classes("items-center gap-4 mt-4 mb-2 w-full"):
        row_label = (
            f"Data ({len(rows)} / {total_before_filters} rows)"
            if len(rows) < total_before_filters
            else f"Data ({len(rows)} rows)"
        )
        ui.label(row_label).classes("text-lg font-semibold text-blue-700")

        # Preset selector dropdown
        preset_select = ui.select(
            options={p["name"]: p["name"] for p in view.presets},
            value=view.selected_preset["name"],
            label="Preset",
        ).classes("w-48")

        ui.space()  # Push remaining items to the right

        # Column selector dialog
        col_dialog, _sync_col_selector = build_column_selector(
            all_columns=view.all_columns,
            selected_cols=view.selected_cols,
            on_visibility_change=_apply_col_visibility,
            presets=view.presets,
        )
        ui.button(
            "Columns",
            icon="view_column",
            on_click=col_dialog.open,
        ).props("outline color=blue size=sm")

        def show_stats_dialog(current_rows=rows):
            show_wombat_stats_dialog(
                current_rows,
                selected_members["value"],
                cohort_wombat_file(
                    store.data_dir, cohort_name, wf["vep_config"], config_name
                ),
                store.cohorts.get(cohort_name),
                wf["file_path"],
            )

        ui.button(
            "Stats",
            icon="bar_chart",
            on_click=show_stats_dialog,
        ).props("outline color=blue size=sm")

        def export() -> str:
            """The rows as filtered and sorted, columns shown."""
            if view.table is None:
                return ""
            shown = [c for c in view.selected_cols["value"] if is_export_column(c)]
            return rows_to_tsv(view.table.rows, shown)

        download_button(
            [
                Download(
                    "variants",
                    "The variants shown, with the columns shown",
                    lambda: export_filename(family_id, "wombat", config_name),
                    export,
                )
            ],
            mark="download-wombat",
        )

    def on_row_action(e):
        action = e.get("action", "")
        row_data = e.get("row", {})
        sample_val = row_data.get("sample", "")
        key = variant_key(row_data)

        if action == "open_diagnostic":
            row = view.row_for(row_data)
            show_diagnostic_dialog(
                details=view.diagnostic_details(
                    row, f"Wombat {config_name} ({wf['vep_config']})"
                ),
                computed=acmg_auto.read(row),
                family_id=family_id,
                variant_key=key,
                gene=row_data.get("VEP_SYMBOL", ""),
                impact=row_data.get("VEP_Consequence", ""),
                sample=sample_val,
                variant_type="snv",
                diagnostic_file=store.data_dir / "diagnostics" / "snvs.tsv",
                on_save_callback=lambda s: on_curation_saved(),
            )
        else:
            # Default: open variant dialog
            show_variant_dialog(
                cohort_name=cohort_name,
                family_id=family_id,
                chrom=row_data.get("#CHROM", ""),
                pos=row_data.get("POS", ""),
                ref=row_data.get("REF", ""),
                alt=row_data.get("ALT", ""),
                sample=sample_val,
                variant_data=view.row_for(row_data),
                on_save_callback=lambda s: on_curation_saved(),
            )

    # Restore table state (sorting / page) across refreshes, the rows
    # pre-sorted so JS gets them in order
    saved_sorting = view.table_state.get("sorting", [])
    presort_rows(rows, saved_sorting, columns)

    view.table = DataTable(
        columns=columns,
        rows=rows,
        row_key="Variant",
        pagination={"rowsPerPage": 10},
        visible_columns=["actions"] + list(view.selected_cols["value"]),
        on_row_action=on_row_action,
        initial_sorting=saved_sorting,
        initial_page=view.table_state.get("page", 0),
        state_holder=view.table_state,
        on_state_change=on_table_change,
    )

    def on_preset_change(e):
        """Handle preset selection change."""
        preset_name = e.value
        preset = next((p for p in view.presets if p["name"] == preset_name), None)
        if not preset:
            return
        # Filter columns to only those available in the data
        view.selected_cols["value"] = [
            col for col in preset.get("columns", []) if col in view.all_columns
        ]
        view.selected_preset["name"] = preset_name
        _apply_col_visibility()
        _sync_col_selector()

    preset_select.on_value_change(on_preset_change)
