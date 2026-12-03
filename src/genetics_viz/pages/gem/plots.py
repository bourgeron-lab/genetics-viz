"""ECharts option for the GEM page: the family's LRR and BAF, stacked.

One chart, so every panel shares the x axis and one zoom: an event and its
transmission read down the column. A pure function, tested on the dict.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence

from genetics_viz.pages.gem.ssc import Gene, Region, Track

LRR_HEIGHT = 96
BAF_HEIGHT = 64
PANEL_GAP = 8
MEMBER_GAP = 40
GENE_HEIGHT = 70
TOP = 30
BOTTOM = 56
LEFT = 64
RIGHT = 24

LRR_RANGE = (-2.5, 1.5)

#: Call shading by inheritance (the CNV list's ``inherited``).
CALL_COLORS = {
    "denovo": "rgba(220, 38, 38, 0.18)",
    "father": "rgba(37, 99, 235, 0.15)",
    "mother": "rgba(219, 39, 119, 0.15)",
}
CALL_DEFAULT = "rgba(107, 114, 128, 0.15)"
MEMBER_COLORS = {"P": "#b91c1c", "S": "#047857"}
PARENT_COLOR = "#1f2937"
#: Gene labels are drawn up to this many genes; the bars always.
MAX_GENE_LABELS = 60
MAX_GENES = 400


def chart_height(n_members: int) -> int:
    per = LRR_HEIGHT + PANEL_GAP + BAF_HEIGHT + MEMBER_GAP
    return TOP + n_members * per + GENE_HEIGHT + BOTTOM


def _mb_formatter(span: int) -> str:
    decimals = (
        4
        if span < 200_000
        else 3
        if span < 2_000_000
        else 2
        if span < 20_000_000
        else 1
    )
    return f"v => (v / 1e6).toFixed({decimals}) + ' Mb'"


def _member_color(code: str) -> str:
    return (
        MEMBER_COLORS.get(code[:1], PARENT_COLOR)
        if code not in ("FA", "MO")
        else PARENT_COLOR
    )


def _call_areas(
    calls: Sequence[Dict[str, Any]],
    iid: str,
    region: Region,
    focus: Optional[int],
    label: bool,
) -> List[Any]:
    areas = []
    for c in calls:
        if c.get("IID") != iid or c.get("chrom") != region.chrom:
            continue
        if c["stop"] < region.start or c["start"] > region.end:
            continue
        color = CALL_COLORS.get(str(c.get("inherited") or ""), CALL_DEFAULT)
        style: Dict[str, Any] = {"color": color}
        if focus is not None and c.get("id") == focus:
            style.update(
                {"borderColor": "#111827", "borderWidth": 1.5, "borderType": "dashed"}
            )
        text = " ".join(
            str(v) for v in (c.get("type"), c.get("inherited"), c.get("gene")) if v
        )
        areas.append(
            [
                {
                    "xAxis": c["start"],
                    "itemStyle": style,
                    "label": {
                        "show": label,
                        "position": "insideTop",
                        "fontSize": 10,
                        "color": "#374151",
                        "formatter": text,
                    },
                },
                {"xAxis": c["stop"]},
            ]
        )
    return areas


def _gene_rows(genes: Sequence[Gene], region: Region, labelled: bool) -> List[int]:
    """Greedy packing into rows, leaving room for each label."""
    # About 1,100 px of plot: a 7 px character is this many bp.
    bp_per_char = region.span / 1100 * 7
    ends: List[float] = []
    rows = []
    for g in genes:
        start = max(g.start, region.start)
        end = max(g.end, start)
        if labelled:
            end = max(end, (start + end) / 2 + (len(g.name) / 2 + 1) * bp_per_char)
        lead = start - ((len(g.name) / 2 + 1) * bp_per_char if labelled else 0)
        for i, last in enumerate(ends):
            if lead > last:
                ends[i] = end
                rows.append(i)
                break
        else:
            ends.append(end)
            rows.append(len(ends) - 1)
    return rows


def family_option(
    tracks: Sequence[Track],
    region: Region,
    *,
    calls: Sequence[Dict[str, Any]] = (),
    genes: Sequence[Gene] = (),
    focus: Optional[int] = None,
) -> Dict[str, Any]:
    """LRR then BAF per member, a gene row last, one shared zoom."""
    members = []
    for t in tracks:
        if t.member not in members:
            members.append(t.member)
    by_key = {(t.member.iid, t.kind): t for t in tracks}
    fmt = _mb_formatter(region.span)

    grids: List[Dict[str, Any]] = []
    x_axes: List[Dict[str, Any]] = []
    y_axes: List[Dict[str, Any]] = []
    titles: List[Dict[str, Any]] = []
    series: List[Dict[str, Any]] = []

    def x_axis(index: int, show_labels: bool) -> Dict[str, Any]:
        return {
            "type": "value",
            "gridIndex": index,
            "min": region.start,
            "max": region.end,
            "axisLabel": {"show": show_labels, ":formatter": fmt, "fontSize": 10},
            "axisTick": {"show": show_labels},
            "splitLine": {"show": False},
        }

    top = TOP
    for member in members:
        color = _member_color(member.code)
        lrr, baf = by_key.get((member.iid, "LRR")), by_key.get((member.iid, "BAF"))
        n = (lrr.n_probes if lrr else 0) or (baf.n_probes if baf else 0)
        shown = len(lrr.positions) if lrr else 0
        note = f"{n:,} probes" + (
            f", 1 in {round(n / shown)} drawn" if shown and shown < n else ""
        )
        errors = [f"{t.kind}: {t.error}" for t in (lrr, baf) if t and t.error]
        extra = "   ".join([note, *errors])
        titles.append(
            {
                "text": f"{member.iid}  ·  {member.role}   {{n|{extra}}}",
                "left": LEFT,
                "top": top - 22,
                "textStyle": {
                    "fontSize": 13,
                    "fontWeight": "bold",
                    "color": color,
                    "rich": {
                        "n": {
                            "fontSize": 10,
                            "fontWeight": "normal",
                            "color": "#b45309" if errors else "#6b7280",
                        }
                    },
                },
            }
        )
        for kind, height, track in (("LRR", LRR_HEIGHT, lrr), ("BAF", BAF_HEIGHT, baf)):
            i = len(grids)
            grids.append({"left": LEFT, "right": RIGHT, "top": top, "height": height})
            x_axes.append(x_axis(i, False))
            lo, hi = LRR_RANGE if kind == "LRR" else (0, 1)
            y_axes.append(
                {
                    "type": "value",
                    "gridIndex": i,
                    "min": lo,
                    "max": hi,
                    "interval": 1 if kind == "LRR" else 0.5,
                    "name": kind,
                    "nameLocation": "middle",
                    "nameGap": 34,
                    "nameTextStyle": {"fontSize": 10, "color": "#6b7280"},
                    "axisLabel": {"fontSize": 9},
                    "splitLine": {"lineStyle": {"color": "#f3f4f6"}},
                }
            )
            data = []
            if track:
                data = [
                    [p, min(max(v, lo), hi)]
                    for p, v in zip(track.positions, track.values)
                ]
            series.append(
                {
                    "type": "scatter",
                    "name": f"{member.iid} {kind}",
                    "xAxisIndex": i,
                    "yAxisIndex": i,
                    "symbolSize": 2.5 if len(data) > 2000 else 4,
                    "large": len(data) > 2000,
                    "largeThreshold": 2000,
                    "itemStyle": {"color": color, "opacity": 0.55},
                    "data": data,
                    "markArea": {
                        "silent": True,
                        "data": _call_areas(
                            calls, member.iid, region, focus, kind == "LRR"
                        ),
                    },
                    "markLine": {
                        "silent": True,
                        "symbol": "none",
                        "label": {"show": False},
                        "lineStyle": {"type": "dashed", "color": "#9ca3af", "width": 1},
                        "data": [{"yAxis": 0}] if kind == "LRR" else [{"yAxis": 0.5}],
                    },
                }
            )
            if kind == "LRR" and track and track.median:
                series.append(
                    {
                        "type": "line",
                        "name": f"{member.iid} LRR median",
                        "xAxisIndex": i,
                        "yAxisIndex": i,
                        "showSymbol": False,
                        "silent": True,
                        "lineStyle": {"color": "#f59e0b", "width": 1.5},
                        "data": [[p, min(max(v, lo), hi)] for p, v in track.median],
                    }
                )
            top += height + (PANEL_GAP if kind == "LRR" else MEMBER_GAP)

    # Gene row: protein-coding genes as bars, labelled when few.
    gi = len(grids)
    shown_genes = list(genes)[:MAX_GENES]
    labelled = len(shown_genes) <= MAX_GENE_LABELS
    rows = _gene_rows(shown_genes, region, labelled)
    n_rows = max(rows, default=0) + 1
    grids.append({"left": LEFT, "right": RIGHT, "top": top - 16, "height": GENE_HEIGHT})
    x_axes.append(x_axis(gi, True))
    y_axes.append(
        {
            "type": "value",
            "gridIndex": gi,
            "min": -0.8,
            "max": max(n_rows, 3) - 0.2,
            "inverse": True,
            "show": False,
        }
    )
    titles.append(
        {
            "text": "Genes (GRCh37)"
            + ("" if labelled else f" · {len(genes):,}, labels hidden: zoom in"),
            "left": 4,
            "top": top - 16,
            "textStyle": {"fontSize": 10, "fontWeight": "normal", "color": "#6b7280"},
        }
    )
    series.append(
        {
            "type": "lines",
            "name": "Genes",
            "coordinateSystem": "cartesian2d",
            "xAxisIndex": gi,
            "yAxisIndex": gi,
            "polyline": False,
            "lineStyle": {"color": "#1e3a8a", "width": 5, "opacity": 0.8},
            "data": [
                {
                    "name": g.name,
                    "coords": [
                        [max(g.start, region.start), r],
                        [min(g.end, region.end), r],
                    ],
                }
                for g, r in zip(shown_genes, rows)
            ],
        }
    )
    if labelled:
        series.append(
            {
                "type": "scatter",
                "name": "Gene names",
                "xAxisIndex": gi,
                "yAxisIndex": gi,
                "symbolSize": 0,
                "silent": True,
                "label": {
                    "show": True,
                    "position": "bottom",
                    "distance": 2,
                    "fontSize": 10,
                    "color": "#1e3a8a",
                    "formatter": "{b}",
                },
                "data": [
                    {
                        "name": g.name,
                        "value": [
                            (max(g.start, region.start) + min(g.end, region.end)) / 2,
                            r,
                        ],
                    }
                    for g, r in zip(shown_genes, rows)
                ],
            }
        )

    all_axes = list(range(len(x_axes)))
    return {
        "animation": False,
        "title": titles,
        "tooltip": {
            "trigger": "item",
            ":formatter": (
                "p => p.seriesType === 'lines' ? p.name"
                " : p.seriesName + '<br>' + Math.round(p.value[0]).toLocaleString()"
                " + ': ' + Number(p.value[1]).toFixed(3)"
            ),
        },
        "grid": grids,
        "xAxis": x_axes,
        "yAxis": y_axes,
        "dataZoom": [
            # Drag pans; Ctrl (or Cmd) + wheel zooms; the plain wheel scrolls the page.
            {
                "type": "inside",
                "xAxisIndex": all_axes,
                "filterMode": "none",
                "zoomOnMouseWheel": "ctrl",
                "moveOnMouseWheel": False,
                "moveOnMouseMove": True,
            },
            {
                "type": "slider",
                "xAxisIndex": all_axes,
                "filterMode": "none",
                "bottom": 8,
                "height": 18,
                ":labelFormatter": fmt,
            },
        ],
        "series": series,
    }
