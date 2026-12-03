"""/GEM: SSC microarray LRR and BAF for a whole family, plus the CNV calls.

Temporary page (see ``ssc.py``). Link keys: ``fid`` (the family) and ``r``
(the region, ``chrom:start-end``).

**Public: no login.** Students of the GEM course open it without an account,
so it has its own header (the app name, no menu: every other page needs a
login) and tells search engines not to index it. It reads only the SSC
folder and never names a server path.
"""

from __future__ import annotations

import asyncio
import logging
from typing import Any, Dict, List, Optional

from fastapi import Request
from fastapi.responses import RedirectResponse
from nicegui import app, ui

from genetics_viz import __version__
from genetics_viz.components.page_link import PageLink
from genetics_viz.components.tanstack_table import DataTable
from genetics_viz.config_model import get_ssc_arrays_dir
from genetics_viz.pages.gem import ssc
from genetics_viz.pages.gem.plots import chart_height, family_option

log = logging.getLogger(__name__)

PATH = "/GEM"
#: Zoom steps of the buttons, and how far an arrow pans (a share of the window).
ZOOM_STEP = 3.0
PAN_STEP = 0.5
#: The plot reloads this long after the last zoom or pan (seconds).
ZOOM_SETTLE = 0.6
#: Wider than this, only protein-coding genes are drawn.
CODING_ONLY_SPAN = 2_000_000

#: Inheritance values listed first in the filter; others (``-`` on parents'
#: rows) follow as found.
_INHERITED = ["denovo", "father", "mother"]


def _columns(
    members: List[str], chroms: List[str], inherited: List[str]
) -> List[Dict[str, Any]]:
    num = {"sortable": True, "sorting": "numerical"}
    return [
        {
            "id": "actions",
            "header": "",
            "cellType": "action",
            "actionName": "show",
            "actionIcon": "visibility",
            "actionTooltip": "Show this call in its family",
            "sortable": False,
        },
        {
            "id": "FID",
            "header": "FID",
            "sortable": True,
            "filter": {"type": "text", "size": 8},
        },
        {
            "id": "IID",
            "header": "IID",
            "sortable": True,
            "filter": {"type": "text", "size": 9},
        },
        {
            "id": "member",
            "header": "Member",
            "sortable": True,
            "filter": {"type": "multiselect", "options": members},
        },
        {"id": "sex", "header": "Sex", "sortable": True},
        {
            "id": "chrom",
            "header": "Chr",
            "sortable": True,
            "filter": {"type": "select", "options": ["", *chroms]},
        },
        {"id": "start", "header": "Start", **num},
        {"id": "stop", "header": "End", **num},
        {"id": "size_kb", "header": "Size (kb)", **num},
        {"id": "type", "header": "Type", "sortable": True},
        {
            "id": "inherited",
            "header": "Inherited",
            "sortable": True,
            "filter": {"type": "multiselect", "options": inherited},
        },
        {
            "id": "gene",
            "header": "Gene",
            "sortable": True,
            "filter": {"type": "text", "size": 9},
        },
        {"id": "pLI", "header": "pLI", "sortable": True},
        {"id": "SPARK", "header": "SPARK", "sortable": True},
        {"id": "freq", "header": "Freq.", **num},
        {"id": "array", "header": "Array", "sortable": True},
    ]


def filter_rows(
    rows: List[Dict[str, Any]], filters: Dict[str, Any]
) -> List[Dict[str, Any]]:
    """The table's column filters, applied in Python."""
    out = rows
    for col, value in (filters or {}).items():
        if value in (None, "", []):
            continue
        if isinstance(value, list):
            wanted = set(value)
            out = [
                r
                for r in out
                if (r.get(col) if r.get(col) not in (None, "") else "(none)") in wanted
            ]
        elif col == "chrom":
            out = [r for r in out if r.get(col) == value]
        else:
            text = str(value).strip().lower()
            out = [r for r in out if text in str(r.get(col) or "").lower()]
    return out


def _call_text(c: Dict[str, Any]) -> str:
    size = f"{c['size_kb']:,} kb" if c.get("size_kb") is not None else ""
    bits = [c.get("member"), f"chr{c['chrom']}:{c['start']:,}", size, c.get("type")]
    bits += [c.get("inherited"), c.get("gene")]
    return " · ".join(str(b) for b in bits if b)


@app.get("/GEM/", include_in_schema=False)
@app.get("/gem", include_in_schema=False)
def gem_redirect(request: Request) -> RedirectResponse:
    query = f"?{request.url.query}" if request.url.query else ""
    return RedirectResponse(f"{PATH}{query}")


@ui.page(PATH)
def gem_page(request: Request) -> None:
    link = PageLink.from_request(request)
    ui.add_head_html('<meta name="robots" content="noindex, nofollow">')
    ui.page_title("SSC microarrays · Genetics-Viz")
    _public_header()
    root = get_ssc_arrays_dir()

    with ui.column().classes("w-full px-6 py-4 gap-3"):
        with ui.row().classes("items-baseline gap-3"):
            ui.label("SSC microarrays").classes("text-2xl font-bold text-blue-900")
            ui.label("GEM · Simons Simplex Collection · LRR and BAF · GRCh37").classes(
                "text-sm text-gray-500"
            )
        if root is None or not root.is_dir():
            # The page is public: the path goes to the log, not to the page.
            if root is not None:
                log.warning("GEM: the SSC array folder is not reachable: %s", root)
            ui.label(
                "The SSC array folder is not configured (ssc_arrays_dir)."
                if root is None
                else "The SSC array folder is not reachable."
            ).classes("text-amber-700").mark("gem-missing")
            return
        _render(root, link)


def _public_header() -> None:
    """The app's name only: no menu, user or data directory (all need a login)."""
    with ui.header().classes("bg-blue-700 text-white items-center").mark("gem-header"):
        with ui.column().classes("gap-0"):
            ui.label("🧬 Genetics-Viz").classes("text-xl font-bold leading-tight")
            ui.label(f"v{__version__}").classes("text-xs text-blue-200 leading-tight")


def _render(root: Any, link: PageLink) -> None:
    state: Dict[str, Any] = {
        "fid": None,
        "members": [],
        "calls": [],  # the open family's
        "region": None,
        "focus": None,
        "draw": 0,
        "zoom": 0,
        "all_rows": [],
        "chart": None,
    }

    # ---- CNV calls table --------------------------------------------------
    with (
        ui.expansion("CNV calls", icon="table_rows", value=True)
        .classes("w-full border rounded")
        .mark("gem-calls")
    ):
        calls_box = ui.column().classes("w-full gap-1")
        with calls_box:
            ui.spinner()

    # ---- Family and region ------------------------------------------------
    with ui.card().classes("w-full p-3 gap-2"):
        with ui.row().classes("items-end gap-2 w-full"):
            fid_input = (
                ui.input("SSC family ID", value=link.get("fid") or "")
                .props("dense outlined clearable")
                .classes("w-44")
                .mark("gem-fid")
            )
            ui.button(
                "Open", icon="family_restroom", on_click=lambda: open_family()
            ).props("unelevated").mark("gem-open")
            ui.separator().props("vertical")
            region_input = (
                ui.input(
                    "Region",
                    placeholder="chr2, chr2:50,000,000-51,500,000 or NRXN1",
                )
                .props("dense outlined")
                .classes("w-96")
                .mark("gem-region")
            )
            ui.button("Go", on_click=lambda: go()).props("unelevated").mark("gem-go")
            with ui.button_group().props("outline"):
                for icon, tip, action, mark in (
                    (
                        "zoom_in",
                        "Zoom in ×3",
                        lambda: step(zoom=1 / ZOOM_STEP),
                        "gem-zoom-in",
                    ),
                    (
                        "zoom_out",
                        "Zoom out ×3",
                        lambda: step(zoom=ZOOM_STEP),
                        "gem-zoom-out",
                    ),
                    (
                        "chevron_left",
                        "Move left",
                        lambda: step(pan=-PAN_STEP),
                        "gem-left",
                    ),
                    (
                        "chevron_right",
                        "Move right",
                        lambda: step(pan=PAN_STEP),
                        "gem-right",
                    ),
                    (
                        "open_in_full",
                        "Whole chromosome",
                        lambda: step(whole=True),
                        "gem-whole",
                    ),
                ):
                    ui.button(icon=icon, on_click=action).props("outline").tooltip(
                        tip
                    ).mark(mark)
        fid_input.on("keydown.enter", lambda: open_family())
        region_input.on("keydown.enter", lambda: go())
        note = ui.label("").classes("text-xs text-gray-600").mark("gem-note")
        family_box = ui.column().classes("w-full gap-1").mark("gem-family")
        ui.label(
            "Drag a plot to pan, Ctrl + wheel (or pinch) to zoom, or use the slider at the"
            " bottom: the probes are read again for the new window. Shading: the family's"
            " CNV calls (red de novo, blue from the father, pink from the mother); the"
            " orange line is the LRR running median."
        ).classes("text-xs text-gray-500")

    chart_box = ui.column().classes("w-full").mark("gem-plot")

    # ---- Actions ------------------------------------------------------------

    def set_note(text: str, warn: bool = False) -> None:
        note.text = text
        note.classes(
            replace="text-xs " + ("text-amber-700" if warn else "text-gray-600")
        )

    def render_family() -> None:
        family_box.clear()
        with family_box:
            with ui.row().classes("items-center gap-2"):
                ui.label(f"Family {state['fid']}").classes("font-semibold")
                for m in state["members"]:
                    n_calls = sum(1 for c in state["calls"] if c.get("IID") == m.iid)
                    text = f"{m.iid} · {m.role}" + (
                        f" · {n_calls} call" + ("s" if n_calls > 1 else "")
                        if n_calls
                        else ""
                    )
                    missing = [k for k in ("LRR", "BAF") if k not in m.tracks]
                    chip = ui.chip(
                        text + (f" (no {', '.join(missing)})" if missing else "")
                    ).props("dense square outline")
                    chip.mark(f"gem-member-{m.iid}")
            if state["calls"]:
                with ui.row().classes("items-center gap-1"):
                    ui.label("Calls:").classes("text-xs text-gray-600")
                    for c in sorted(
                        state["calls"], key=lambda c: (c["chrom"], c["start"])
                    ):

                        def make(c: Dict[str, Any]):
                            async def show() -> None:
                                await draw(
                                    ssc.padded(c["chrom"], c["start"], c["stop"]),
                                    focus=c["id"],
                                )

                            return show

                        ui.button(_call_text(c), on_click=make(c)).props(
                            "dense flat no-caps size=sm"
                        ).classes("text-xs").mark(f"gem-call-{c['id']}")

    async def open_family(
        region: Optional[ssc.Region] = None, focus: Optional[int] = None
    ) -> None:
        fid = (fid_input.value or "").strip()
        if not ssc.valid_fid(fid):
            set_note("An SSC family ID is a number, such as 11000.", warn=True)
            return
        members = await asyncio.to_thread(ssc.family_members, root, fid)
        if not members:
            set_note(f"No bedgraph for family {fid} in the SSC folder.", warn=True)
            family_box.clear()
            chart_box.clear()
            state.update(fid=None, members=[])
            return
        state["fid"], state["members"] = fid, members
        state["calls"] = [c for c in state["all_rows"] if c.get("FID") == fid]
        link.set("fid", fid)
        render_family()
        if region is None:
            region = state["region"] or (
                ssc.padded(
                    state["calls"][0]["chrom"],
                    state["calls"][0]["start"],
                    state["calls"][0]["stop"],
                )
                if state["calls"]
                else ssc.Region("1", 1, ssc.CHROM_LENGTHS["1"])
            )
        await draw(region, focus=focus)

    async def draw(region: ssc.Region, focus: Optional[int] = None) -> None:
        state["region"], state["focus"] = region, focus
        region_input.value = region.text()
        link.set("r", region.query())
        link.push()
        if not state["members"]:
            set_note("Open a family to plot it.")
            return
        state["draw"] += 1
        token = state["draw"]
        set_note(f"Reading {len(state['members'])} members…")
        coding = region.span > CODING_ONLY_SPAN

        def work():
            tracks = ssc.load_tracks(root, state["members"], region)
            genes = ssc.genes_in(region.chrom, region.start, region.end, coding)
            return tracks, genes

        tracks, genes = await asyncio.to_thread(work)
        if token != state["draw"]:
            return
        option = family_option(
            tracks, region, calls=state["calls"], genes=genes, focus=focus
        )
        chart_box.clear()
        with chart_box:
            chart = (
                ui.echart(option)
                .classes("w-full")
                .style(f"height: {chart_height(len(state['members']))}px")
                .mark("gem-chart")
            )
            chart.on("chart:datazoom", on_zoom)
        state["chart"] = chart
        set_note(
            f"chr{region.chrom}: {region.start:,}–{region.end:,} ({region.span / 1e6:.3g} Mb)"
        )

    async def go() -> None:
        region, text = ssc.parse_region(region_input.value or "")
        if region is None:
            set_note(text, warn=True)
            return
        if not state["members"] and (fid_input.value or "").strip():
            await open_family(region)
        else:
            await draw(region)
        if text:
            set_note(f"{note.text} · {text}")

    async def step(zoom: float = 1.0, pan: float = 0.0, whole: bool = False) -> None:
        region = state["region"]
        if region is None:
            return
        if whole:
            region = ssc.Region(region.chrom, 1, ssc.CHROM_LENGTHS[region.chrom])
        elif pan:
            region = ssc.shift(region, pan)
        else:
            region = ssc.zoom(region, zoom)
        await draw(region, focus=state["focus"])

    def on_zoom(e: Any) -> None:
        args = e.args or {}
        batch = args.get("batch") or [args]
        start = batch[0].get("start")
        end = batch[0].get("end")
        if start is None or end is None or state["region"] is None:
            return
        if start <= 0.01 and end >= 99.99:
            return
        state["zoom"] += 1
        token = state["zoom"]
        base = state["region"]

        async def settle() -> None:
            if token == state["zoom"] and state["region"] is base:
                await draw(ssc.sub_region(base, start, end), focus=state["focus"])

        ui.timer(ZOOM_SETTLE, settle, once=True)

    async def on_row_action(e: Dict[str, Any]) -> None:
        row = e.get("row") or {}
        if not row.get("FID"):
            return
        fid_input.value = row["FID"]
        state["region"] = None
        await open_family(
            ssc.padded(row["chrom"], row["start"], row["stop"]), focus=row.get("id")
        )
        ui.run_javascript(
            "document.querySelector('[data-gem-anchor]')?.scrollIntoView({behavior: 'smooth'})"
        )

    # Anchor for scrolling to the family (the card above the plot).
    family_box.props("data-gem-anchor")

    # ---- Load ---------------------------------------------------------------

    async def load() -> None:
        df = await asyncio.to_thread(ssc.load_cnvs, root)
        calls_box.clear()
        if df is None:
            with calls_box:
                ui.label(f"No {ssc.CNV_FILE} in the SSC folder.").classes(
                    "text-sm text-gray-500"
                )
        else:
            rows = ssc.cnv_rows(df)
            state["all_rows"] = rows
            members = sorted({r["member"] for r in rows if r.get("member")})
            found = {r.get("inherited") or "(none)" for r in rows}
            inherited = [v for v in _INHERITED if v in found] + sorted(
                found - set(_INHERITED)
            )
            chroms = sorted(
                {r["chrom"] for r in rows if r.get("chrom")},
                key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0, c),
            )
            with calls_box:
                ui.label(
                    f"{len(rows):,} calls from {ssc.CNV_FILE}. The eye opens the call in its family."
                ).classes("text-xs text-gray-500")
                table: Dict[str, Any] = {}

                def on_filter(e: Dict[str, Any]) -> None:
                    dt = table["dt"]
                    dt.update_data(
                        dt.sort_rows(filter_rows(rows, e.get("filters") or {}))
                    )

                table["dt"] = DataTable(
                    columns=_columns(members, chroms, inherited),
                    rows=rows,
                    row_key="id",
                    pagination={"rowsPerPage": 10},
                    on_row_action=on_row_action,
                    on_filter=on_filter,
                )
        region = None
        if link.get("r"):
            region, _ = ssc.parse_region(link.get("r") or "")
        if fid_input.value:
            await open_family(region)
        elif region:
            region_input.value = region.text()
            state["region"] = region

    ui.timer(0, load, once=True)
