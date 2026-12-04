"""The ghfc-ngs freq step on the family pages: the Wombat tab's note and the
variant dialog's breakdown by ancestry and platform group (utils/freq.py)."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Optional

from nicegui import ui

from genetics_viz.utils import freq

logger = logging.getLogger(__name__)

_HEAD = "text-xs font-semibold text-gray-500"


def _n(value: Any) -> str:
    if value is None or value == "":
        return "–"
    if isinstance(value, float):
        return f"{value:.4g}"
    return f"{value:,}" if isinstance(value, int) else str(value)


def render_freq_note(
    version: Optional[freq.FreqVersion], family_id: Optional[str] = None
) -> None:
    """Above a Wombat table: the version its cohort columns come from, and,
    for a family's table, whether the family is counted in it."""
    if version is None:
        return
    if not version.supported:
        ui.label(
            f"Cohort frequencies ({version.label} v{version.version}) are in format"
            f" {version.format}; this version of genetics-viz reads format {freq.FORMAT}."
        ).classes("text-sm text-gray-500 italic").mark("freq-unsupported")
        return
    with ui.row().classes("items-center gap-2 text-sm text-gray-600").mark("freq-note"):
        ui.icon("groups", size="xs")
        ui.label(f"Cohort frequencies: {version.summary()}").tooltip(
            "AC, AN and AF over the cohort's counted genomes (freq_*), and over its"
            " founders (freq_f_*); AN counts the alleles called with confidence at"
            " the position, for every variant shown"
        )
    if family_id is not None and family_id not in version.families:
        ui.label(
            f"Family {family_id} is not counted in v{version.version}: its own variants"
            " show the other families' counts, and AN leaves out its members."
        ).classes("text-sm text-amber-800").mark("freq-family-not-counted")


def render_outside_note(
    status: Optional[str], version: Optional[freq.FreqVersion], family_id: str
) -> None:
    """Above a family's table: when its own share could not be subtracted."""
    if version is None or status not in ("no_share", "no_masks"):
        return
    if status == "no_share":
        text = (
            f"The numbers outside family {family_id} are not shown: its share of"
            f" v{version.version} (families/…/freq/) is gone or has changed."
        )
    else:
        text = (
            f"AN outside family {family_id} is not shown: a member's callable mask"
            f" is gone or has changed since v{version.version}. AC and carrier"
            " families outside it are."
        )
    ui.label(text).classes("text-sm text-amber-800").mark("freq-outside-missing")


def _row_cells(row: freq.StratumRow) -> list[str]:
    a, f = row.all, row.fnd
    return [
        row.label,
        f"{row.samples:,} ({row.founders:,})",
        _n(a.ac), _n(a.an), _n(a.af), _n(a.n_hom), _n(a.n_hemi), _n(a.n_families),
        _n(f.ac), _n(f.an), _n(f.af), _n(f.n_families),
    ]  # fmt: skip


_HEADER = [
    "Group", "Genomes (founders)",
    "AC", "AN", "AF", "Hom", "Hemi", "Families",
    "Founders AC", "AN", "AF", "Families",
]  # fmt: skip


def render_freq_card(
    breakdown: freq.Breakdown, outside: Optional[freq.StratumRow] = None
) -> None:
    """The total and every group with genomes, all members and founders; the
    platform group of a skew highlighted. ``outside``: the total less the
    family the dialog was opened from, under the total."""
    version = breakdown.version
    skewed = {s.stratum for s in (breakdown.skew, breakdown.founder_skew) if s}
    with ui.card().classes("w-full mb-4").mark("freq-card"):
        with ui.column().classes("p-2 gap-2 w-full"):
            with ui.row().classes("items-center gap-2"):
                ui.label("Cohort frequency").classes("text-lg font-semibold")
                ui.label(version.summary()).classes("text-sm text-gray-500")
            if not breakdown.found:
                ui.label(
                    "No counted genome carries this variant: AC 0, and AN is the"
                    " alleles called with confidence at the position."
                ).classes("text-sm text-gray-600").mark("freq-no-site")
            for skew, who in (
                (breakdown.skew, ""),
                (breakdown.founder_skew, "founders, "),
            ):
                if skew is not None:
                    ui.label(
                        f"Platform skew ({who}a possible batch artefact): {skew.describe()}"
                    ).classes("text-sm font-medium px-2 py-1 rounded").style(
                        f"background:{freq.COLORS.get('skew_bg', '#fde68a')};"
                        f"color:{freq.COLORS.get('skew_text', '#92400e')}"
                    ).mark("freq-skew")
            rows = [r for r in breakdown.rows if r.partition == "total" or r.samples]
            if outside is not None:
                rows.insert(1, outside)
            with (
                ui.element("div")
                .classes("grid gap-y-0.5 text-sm")
                .style(f"grid-template-columns: repeat({len(_HEADER)}, max-content)")
                .mark("freq-breakdown")
            ):
                # Padding, not a column gap, so a highlighted row is one band
                for cell in _HEADER:
                    ui.label(cell).classes(_HEAD + " px-2")
                last = "total"
                for r in rows:
                    gap = " mt-2" if r.partition != last else ""
                    last = r.partition
                    style = (
                        f"background:{freq.COLORS.get('skew_bg', '#fde68a')}"
                        if r.key in skewed
                        else ""
                    )
                    for i, cell in enumerate(_row_cells(r)):
                        ui.label(cell).classes(
                            ("font-medium" if i == 0 else "text-right") + " px-2" + gap
                        ).style(style)
            empty = [
                r.label
                for r in breakdown.rows
                if r.partition != "total" and not r.samples
            ]
            if empty:
                ui.label(f"No genome in: {', '.join(empty)}.").classes(
                    "text-xs text-gray-500"
                )


def render_variant_freq(
    cohort: Any,
    chrom: str,
    pos: Any,
    ref: str,
    alt: str,
    data_dir: Optional[Path] = None,
    family_id: Optional[str] = None,
) -> bool:
    """The variant dialog's card, when the cohort has a version that counts
    the chromosome; with ``data_dir`` and ``family_id``, a row outside that
    family. Returns whether it was drawn."""
    outside = None
    try:
        version = freq.cohort_freq_version(cohort)
        if version is None or not version.supported:
            return False
        breakdown = freq.variant_breakdown(version, chrom, int(pos), ref, alt)
        if breakdown is not None and data_dir is not None and family_id:
            key = (chrom, int(pos), ref, alt)
            share = freq.family_share(version, Path(data_dir), family_id, [key])
            outside = freq.outside_row(breakdown, share, key)
    except Exception:
        logger.warning(
            "Cannot read the cohort frequencies of %s:%s", chrom, pos, exc_info=True
        )
        return False
    if breakdown is None:
        return False
    render_freq_card(breakdown, outside)
    return True
