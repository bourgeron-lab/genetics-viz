"""The MT tabs' evidence controls: the Evidence columns' switch, the filters
and their cut-offs (annotation bundle, :mod:`genetics_viz.utils.mito_annotation`).

Drawn only when the table carries the bundle's columns; without them the tabs
are as before. Every cut-off is shown and editable: the step writes evidence
only, and the reading is the curator's.
"""

from typing import Any, Callable, List, Tuple

from nicegui import ui

from genetics_viz.utils.mito_annotation import DEFAULT_CUTOFFS, EvidenceFilter

#: Cut-off inputs: key, label, tooltip.
_CUTOFF_INPUTS: List[Tuple[str, str, str]] = [
    ("max_gnomad_af", "gnomAD AF <",
     "Rare: gnomAD v3.1 homoplasmic and heteroplasmic AF both under this"
     " (absent from gnomAD counts as rare). Default 0.005, the mtDNA ACMG"
     " specification's BS1 floor."),
    ("apogee2", "APOGEE 2 >", "Missense only. GREGoR's cut-off: 0.5"),
    ("hmtvar", "HmtVar ≥", "Missense only. GREGoR's cut-off: 0.35"),
    ("mitotip", "MitoTIP >", "tRNA variants. GREGoR's cut-off: 12.66"),
    ("mlc", "MLC ≥", "Mitochondrial local constraint. GREGoR's cut-off: 0.75"),
]  # fmt: skip


def render_evidence_controls(
    view: EvidenceFilter,
    on_change: Callable[[], None],
    *,
    hmtvar: bool,
    mark: str,
) -> None:
    """Switches (columns, listed, rare, predicted) and the cut-off inputs.

    ``on_change`` runs after any change; ``mark`` prefixes the markers
    (``<mark>-show``, ``-listed``, ``-rare``, ``-predicted``, ``-cutoff-<key>``).
    """

    def on_switch(attr: str) -> Callable[[Any], None]:
        def handler(e: Any) -> None:
            setattr(view, attr, bool(e.value))
            on_change()

        return handler

    def on_cutoff(key: str) -> Callable[[Any], None]:
        def handler(e: Any) -> None:
            try:
                value = float(e.value)
            except (TypeError, ValueError):
                value = DEFAULT_CUTOFFS[key]
            if view.cutoffs.get(key) == value:
                return
            view.cutoffs[key] = value
            if view.active:
                on_change()

        return handler

    with ui.row().classes("items-center gap-x-4 gap-y-1 flex-wrap").mark(mark):
        ui.switch(
            "Evidence columns", value=view.show, on_change=on_switch("show")
        ).props("dense").tooltip(
            "Consequence, gnomAD and HelixMTdb frequencies, MITOMAP, ClinVar,"
            " APOGEE 2, MitoTIP, MLC and links, from the step's annotation bundle"
        ).mark(f"{mark}-show")
        ui.switch(
            "Listed only", value=view.listed, on_change=on_switch("listed")
        ).props("dense").tooltip(
            "MITOMAP status Cfrm, or ClinVar Pathogenic or Likely pathogenic with"
            " 2 stars or more (GREGoR's list). Such alleles are shown at the LOW"
            " tier too."
        ).mark(f"{mark}-listed")
        ui.switch("Rare in gnomAD", value=view.rare, on_change=on_switch("rare")).props(
            "dense"
        ).tooltip("gnomAD AF (homoplasmic and heteroplasmic) under the cut-off").mark(
            f"{mark}-rare"
        )
        ui.switch(
            "Predictor past cut-off",
            value=view.predicted,
            on_change=on_switch("predicted"),
        ).props("dense").tooltip(
            "Any of: APOGEE 2 (missense)"
            + (" or HmtVar (missense)" if hmtvar else "")
            + ", MitoTIP, MLC past its cut-off"
        ).mark(f"{mark}-predicted")
    with ui.row().classes("items-center gap-2 flex-wrap"):
        ui.label("Cut-offs:").classes("text-xs text-gray-600")
        for key, label, tip in _CUTOFF_INPUTS:
            if key == "hmtvar" and not hmtvar:
                continue
            ui.number(
                label,
                value=view.cutoffs[key],
                step=0.001 if key == "max_gnomad_af" else 0.01,
                min=0,
                on_change=on_cutoff(key),
            ).props("dense outlined debounce=400").classes("w-28").tooltip(tip).mark(
                f"{mark}-cutoff-{key}"
            )
        ui.label(
            "Evidence only, not a classification: the filters are the app's."
        ).classes("text-xs text-gray-500")
