"""The ghfc-ngs workflow parameters of a cohort, shown verbatim: its project's
file when the project has one, then its own."""

from __future__ import annotations

from pathlib import Path
from typing import Any, List

from nicegui import ui

from genetics_viz.utils.cohort_state import step_label
from genetics_viz.utils.pipeline_params import (
    find_project_params_file,
    get_requested_steps,
    load_params,
    read_params_text,
)


def render_params_panel(cohort: Any) -> None:
    """Render the cohort's parameters: the project's file, then the cohort's.

    Shown verbatim rather than re-serialised from the parsed mapping: these
    files carry a great deal of their meaning in comments — which reference
    bundle a panel name pins, why a depth threshold was lowered — and none of
    that survives a round trip through the parser.
    """
    params_file = getattr(cohort, "params_file", None)
    if params_file is None:
        ui.label("No workflow parameters file for this cohort").classes(
            "text-gray-500 italic"
        )
        return

    steps: List[str] = get_requested_steps(load_params(params_file))
    project_file = find_project_params_file(params_file)

    if steps:
        with ui.row().classes("items-center gap-1 flex-wrap"):
            ui.label("Requested steps:").classes("text-xs text-gray-500")
            for step in steps:
                ui.badge(step_label(step), color="blue").props("outline").classes(
                    "text-[10px]"
                )

    # The project's file first: the workflow reads it first, and the cohort's
    # over it. One card each, so each file keeps its own copy button and path.
    if project_file is not None:
        _render_file(
            "Project parameters",
            project_file,
            "What the cohorts of this project share: the workflow reads this "
            "file, then the cohort's own over it.",
        )
    _render_file(
        "Cohort parameters" if project_file is not None else "Workflow parameters",
        params_file,
        "",
    )


def _render_file(title: str, path: Path, caption: str) -> None:
    """One parameters file, verbatim, under its title and its path."""
    text = read_params_text(path)
    with ui.card().classes("w-full"):
        # ui.code brings its own copy button, so the header carries only the
        # provenance: which file on disk this is.
        with ui.column().classes("gap-0 min-w-0 w-full"):
            ui.label(title).classes("text-lg font-semibold")
            if caption:
                ui.label(caption).classes("text-xs text-gray-500")
            # w-full because ui.column sets align-items: flex-start, so a
            # child is sized by its content and a long path escapes the card.
            # break-all rather than truncate: the path is provenance, and a
            # path has no spaces to wrap at.
            ui.label(str(path)).classes(
                "text-xs text-gray-400 font-mono break-all w-full"
            )

        if not text:
            ui.label("The file could not be read.").classes(
                "text-sm text-red-500 italic"
            )
            return

        with ui.element("div").classes(
            "w-full max-h-[70vh] overflow-auto border border-gray-200 rounded"
        ):
            ui.code(text, language="yaml").classes("w-full text-xs")
