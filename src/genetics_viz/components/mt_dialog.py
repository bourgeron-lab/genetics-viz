"""MT variant review: one mtDNA allele of one member, opened from the MT tab.

The dialog shows what the ``mito`` step measured for the allele in every
member (tier, level, reads, transmission, flags), the reads on chrM in IGV
(the member, and the mother when she is sequenced; any other member on
demand), the validation (present, absent or uncertain, the maternal or de novo
origin, homoplasmic or heteroplasmic) and the diagnostic.

As the UPD and aneuploidy reviews, it hangs from an anchor outside the tab's
refreshable section: a save redraws that section, which would otherwise delete
the open dialog.
"""

import json
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence

from nicegui import ui

from genetics_viz.components.diagnostic_dialog import show_diagnostic_dialog
from genetics_viz.models import is_dummy_id
from genetics_viz.utils import mito_curation as mc
from genetics_viz.utils.auth import can_write, get_current_user
from genetics_viz.utils.data import get_static_prefix
from genetics_viz.utils import mito_annotation as ma
from genetics_viz.utils.mito import (
    MitoFamily,
    status_info,
    transmission_rows,
)
from genetics_viz.utils.sharding import get_sample_path, get_sample_url

#: Bases shown each side of the variant in IGV.
IGV_FLANK = 40
#: Height of one alignment track, in px.
TRACK_HEIGHT = 260

_EVIDENCE_COLUMNS = [
    ("sample", "Sample"),
    ("relation", "Member"),
    ("tier", "Tier"),
    ("level", "Level"),
    ("reads", "Alt/depth"),
    ("mother_level", "Mother"),
    ("shift", "Shift"),
    ("transmission", "Transmission"),
    ("gatk_filter", "Filter"),
    ("flags_text", "Flags"),
    ("status", "Sample status"),
    ("note", "Greyed"),
]


def _cram(data_dir: Path, sample: str) -> Optional[Dict[str, str]]:
    """The sample's CRAM and index URLs, when the CRAM is there."""
    if not sample or is_dummy_id(sample):
        return None
    name = f"{sample}.GRCh38_GIABv3.cram"
    if not (get_sample_path(data_dir, sample) / "sequences" / name).exists():
        return None
    base = f"{get_static_prefix()}/{get_sample_url(data_dir, sample)}/sequences"
    return {"url": f"{base}/{name}", "indexURL": f"{base}/{name}.crai"}


def _parents(family: MitoFamily, sample: str) -> Dict[str, str]:
    """``{"father": ..., "mother": ...}`` from the step's tables (genotyped only)."""
    for rows in (family.transmission, family.lineage):
        for r in rows:
            if r.get("sample") == sample:
                return {
                    "father": r.get("father") or "",
                    "mother": r.get("mother") or "",
                }
    return {"father": "", "mother": ""}


def _relation(sample: str, carrier: str, parents: Dict[str, str]) -> str:
    if sample == carrier:
        return "reviewed"
    if sample == parents.get("mother"):
        return "mother"
    if sample == parents.get("father"):
        return "father"
    return ""


def allele_rows(
    family: MitoFamily, pos: int, ref: str, alt: str
) -> List[Dict[str, Any]]:
    """Every member's row for the allele, LOW included."""
    rows = [
        r
        for r in family.transmission
        if r.get("pos") == pos and r.get("ref") == ref and r.get("alt") == alt
    ]
    return transmission_rows(rows, show_low=True)


def suggested_origin(row: Optional[Dict[str, Any]]) -> str:
    """The form's origin from the step's class: inherited is maternal."""
    code = (row or {}).get("_transmission") or ""
    return {"inherited": "maternal", "de_novo": "de novo"}.get(code, "unknown")


def suggested_heteroplasmy(row: Optional[Dict[str, Any]]) -> str:
    tier = (row or {}).get("_tier") or ""
    if tier == "HOM":
        return "homoplasmic"
    if tier in ("HET", "LOW", "below_floor"):
        return "heteroplasmic"
    return ""


def snapshot(
    rows: Sequence[Dict[str, Any]], sample: str, parents: Dict[str, str]
) -> Dict[str, str]:
    """The diagnostic's snapshot: what the step measured, for the report."""
    own = next((r for r in rows if r["sample"] == sample), None)
    if own is None:
        return {"Source": "mito step"}
    segregation = []
    if own.get("mother_level"):
        segregation.append(f"mother {own['mother_level']}")
    if own.get("father_level"):
        segregation.append(f"father {own['father_level']}")
    if own.get("transmission"):
        segregation.append(own["transmission"])
    carriers = [
        f"{r['sample']} {r['level'] or r['tier']}"
        for r in rows
        if r.get("level") and r["sample"] != sample
    ]
    return {
        "Source": "mito step",
        "Zygosity": " ".join(p for p in (own.get("tier"), own.get("level")) if p),
        "Segregation": ", ".join(segregation),
        "Carriers": "; ".join(carriers),
    }


def show_mt_dialog(
    anchor: ui.element,
    data_dir: Path,
    family_id: str,
    family: MitoFamily,
    sample: str,
    pos: int,
    ref: str,
    alt: str,
    *,
    on_saved: Optional[Callable[[], None]] = None,
) -> None:
    """Open the review of ``sample``'s ``m.<pos><ref>><alt>``."""
    curator = can_write()
    key = mc.mt_key(pos, ref, alt)
    rows = allele_rows(family, pos, ref, alt)
    own = next((r for r in rows if r["sample"] == sample), None)
    parents = _parents(family, sample)
    for r in rows:
        r["relation"] = _relation(r["sample"], sample, parents)
        r["flags_text"] = ", ".join(b["label"] for b in r.get("flags_badges", []))
    changed = {"value": False}

    def on_close(e: Any) -> None:
        if not e.value and changed["value"] and on_saved is not None:
            changed["value"] = False
            on_saved()

    anchor.clear()  # the previous review's dialog
    with anchor:
        dialog = ui.dialog().props("maximized")
    with dialog, ui.card().classes("w-full h-full").mark("mt-dialog"):
        dialog.on_value_change(on_close)
        with ui.column().classes("w-full p-4 gap-2"):
            with ui.row().classes("items-center w-full"):
                gene = (own or {}).get("gene") or ""
                ui.label(
                    f"{mc.mt_name(key)}"
                    + (f" · {gene}" if gene else "")
                    + f" — {sample}"
                ).classes("text-xl font-bold text-blue-900")
                if own and own.get("status"):
                    ui.label(own["status"]).classes(
                        "text-xs text-white rounded px-2 py-0.5"
                    ).style(
                        f"background-color: {status_info(own.get('_status_code'))['color']}"
                    )
                ui.space()
                ui.button(icon="close", on_click=dialog.close).props("flat round").mark(
                    "mt-dialog-close"
                )

            ui.label("What the mito step measured").classes(
                "text-base font-semibold text-blue-700"
            )
            _render_evidence(rows)
            _render_annotation(family, pos, ref, alt)
            _render_igv(data_dir, family, sample, pos, parents)
            _render_validation(
                data_dir, family_id, family.label, sample, pos, ref, alt, own,
                changed, curator,
            )  # fmt: skip
            _render_diagnostic(
                data_dir, family_id, sample, key, own, rows, parents, changed
            )
    dialog.open()


def _render_evidence(rows: List[Dict[str, Any]]) -> None:
    if not rows:
        ui.label("The step's family table has no row for this allele.").classes(
            "text-sm text-gray-500 italic"
        )
        return
    ui.table(
        columns=[
            {"name": f, "label": label, "field": f, "align": "left"}
            for f, label in _EVIDENCE_COLUMNS
        ],
        rows=[{**r, "id": i} for i, r in enumerate(rows)],
        row_key="id",
    ).props("dense flat").classes("w-full").mark("mt-evidence")
    ui.label(
        "Levels are allele fractions on chrM; a member with no call has its level"
        " read from the allele counts (not called)."
    ).classes("text-xs text-gray-500")


def _render_annotation(family: MitoFamily, pos: int, ref: str, alt: str) -> None:
    """The annotation bundle's evidence for the allele, and links out.

    The links (MITOMAP, ClinVar by ``clinvar_id``, gnomAD) are shown whether or
    not the table is annotated; the evidence only when it is. Values as the
    step wrote them: no classification.
    """
    raw = next(
        (
            r
            for r in family.transmission
            if r.get("pos") == pos and r.get("ref") == ref and r.get("alt") == alt
        ),
        {"pos": pos, "ref": ref, "alt": alt},
    )
    pairs = ma.summary(raw)
    with ui.column().classes("w-full gap-1").mark("mt-annotation-card"):
        ui.label("Evidence from the annotation bundle").classes(
            "text-base font-semibold text-blue-700 mt-2"
        )
        if pairs:
            with ui.grid(columns="auto 1fr").classes("gap-x-4 gap-y-0 text-sm"):
                for label, value in pairs:
                    ui.label(label).classes("text-gray-600")
                    ui.label(value)
        else:
            ui.label(
                "The step's tables carry no annotation (the project parameter"
                " mito_annotation is not set for this run)."
            ).classes("text-sm text-gray-500 italic")
        with ui.row().classes("items-center gap-3"):
            for link in ma.links(pos, ref, alt, raw):
                slug = link["label"].split()[0].lower()
                ui.link(link["label"], link["href"], new_tab=True).classes(
                    "text-sm"
                ).mark(f"mt-link-{slug}")
        ui.label(
            "Evidence only, not a classification. MITOMAP opens its allele search"
            " at the position."
        ).classes("text-xs text-gray-500")


def _render_igv(
    data_dir: Path,
    family: MitoFamily,
    sample: str,
    pos: int,
    parents: Dict[str, str],
) -> None:
    ui.label("Reads on chrM").classes("text-base font-semibold text-blue-700 mt-2")
    members = sorted(
        {r.get("sample") for r in family.lineage if r.get("sample")}
        | set(family.samples)
    )
    crams = {m: _cram(data_dir, m) for m in members + [sample]}
    if crams.get(sample) is None:
        ui.label(f"No CRAM for {sample}.").classes("text-sm text-gray-500 italic")
        return
    # The member and the mother at first; anyone else on demand.
    shown: List[str] = [sample]
    mother = parents.get("mother")
    if mother and crams.get(mother):
        shown.append(mother)
    others = [m for m in members if m != sample and crams.get(m)]

    def label_of(m: str) -> str:
        role = _relation(m, sample, parents)
        return f"{m} ({role})" if role else m

    def tracks() -> List[Dict[str, Any]]:
        out = []
        for m in shown:
            cram = crams.get(m)
            if cram:
                out.append(
                    {
                        "name": label_of(m),
                        "type": "alignment",
                        "format": "cram",
                        **cram,
                        "height": TRACK_HEIGHT,
                        "displayMode": "SQUISHED",
                    }
                )
        return out

    # No height of its own: igv.js sizes the box to its tracks.
    box = ui.element("div").classes("w-full").mark("mt-igv")
    igv_id = f"igv-mt-{id(box)}"
    box._props["id"] = igv_id
    browser_var = f"igvMt_{id(box)}"

    def reload() -> None:
        ui.run_javascript(
            f"""
            if (window.{browser_var}) {{
                window.{browser_var}.removeAllTracks();
                for (const t of {json.dumps(tracks())}) window.{browser_var}.loadTrack(t);
            }}
            """
        )

    if others:
        with ui.row().classes("items-center gap-3"):
            ui.label("Tracks:").classes("text-xs text-gray-600")
            for m in others:

                def make_handler(member: str) -> Callable[[Any], None]:
                    def handler(e: Any) -> None:
                        if e.value and member not in shown:
                            shown.append(member)
                        elif not e.value and member in shown:
                            shown.remove(member)
                        reload()

                    return handler

                ui.checkbox(
                    label_of(m), value=m in shown, on_change=make_handler(m)
                ).props("dense").mark(f"mt-igv-track-{m}")

    config = {
        "genome": "hg38",
        "locus": f"chrM:{max(1, pos - IGV_FLANK)}-{pos + IGV_FLANK}",
        "tracks": tracks(),
    }

    def init() -> None:
        ui.run_javascript(
            f"""
            var div = document.getElementById("{igv_id}");
            if (div && typeof igv !== 'undefined') {{
                igv.createBrowser(div, {json.dumps(config)})
                    .then(function(b) {{ window.{browser_var} = b; }})
                    .catch(function(err) {{ console.error("IGV:", err); }});
            }}
            """
        )

    ui.timer(0.5, init, once=True)
    ui.label(
        "The genome's own alignment, not the step's chrM realignment: reads from"
        " nuclear copies (NUMTs) are among them."
    ).classes("text-xs text-gray-500")


def _render_validation(
    data_dir: Path,
    family_id: str,
    label: str,
    sample: str,
    pos: int,
    ref: str,
    alt: str,
    own: Optional[Dict[str, Any]],
    changed: Dict[str, bool],
    curator: bool,
) -> None:
    key = mc.mt_key(pos, ref, alt)
    ui.label("Validation").classes("text-base font-semibold text-blue-700 mt-2")

    @ui.refreshable
    def history() -> None:
        rows = [
            r
            for r in mc.read_mt_validations(data_dir, family_id, key)
            if r.get("Sample") == sample
        ]
        if not rows:
            ui.label("No validation recorded for this variant.").classes(
                "text-sm text-gray-500 italic"
            )
            return
        fields = [
            ("Validation", "Validation"),
            ("Inheritance", "Origin"),
            ("Heteroplasmy", "State"),
            ("Level", "Level"),
            ("User", "User"),
            ("Comment", "Comment"),
            ("Date", "Date"),
        ]
        ui.table(
            columns=[
                {"name": f, "label": text, "field": f, "align": "left"}
                for f, text in fields
            ],
            rows=[
                {
                    **r,
                    "Date": (r.get("Timestamp") or "")[:10],
                    "Validation": r.get("Validation", "")
                    + (" (ignored)" if r.get("Ignore") == "1" else ""),
                    "id": i,
                }
                for i, r in enumerate(rows)
            ],
            row_key="id",
        ).props("dense flat").classes("w-full").mark("mt-validation-history")

    history()

    if not curator:
        ui.label("Curators and administrators can record validations.").classes(
            "text-xs text-gray-500"
        )
        return

    with ui.row().classes("items-end gap-3 w-full flex-wrap mt-1"):
        validation = (
            ui.select(mc.VALIDATIONS, value="present", label="Validation")
            .props("outlined dense")
            .classes("w-36")
            .mark("mt-validation")
        )
        origin = (
            ui.select(mc.ORIGINS, value=suggested_origin(own), label="Origin")
            .props("outlined dense")
            .classes("w-36")
            .tooltip(
                "mtDNA comes from the mother: maternal when she carries it, de novo"
                " when she does not (a new germline or somatic heteroplasmy)"
            )
            .mark("mt-origin")
        )
        state = (
            ui.select(
                {h: h or "—" for h in mc.HETEROPLASMY},
                value=suggested_heteroplasmy(own),
                label="State",
            )
            .props("outlined dense")
            .classes("w-40")
            .mark("mt-heteroplasmy")
        )
        comment = (
            ui.input("Comment")
            .props("outlined dense")
            .classes("flex-1 min-w-48")
            .mark("mt-comment")
        )

        def save() -> None:
            try:
                mc.save_mt_validation(
                    data_dir,
                    family_id=family_id,
                    sample=sample,
                    pos=pos,
                    ref=ref,
                    alt=alt,
                    user=get_current_user() or "",
                    validation=validation.value,
                    origin=origin.value,
                    heteroplasmy=state.value or "",
                    level=(own or {}).get("level") or "",
                    label=label or "",
                    comment=(comment.value or "").strip(),
                )
            except (PermissionError, ValueError) as ex:
                ui.notify(str(ex), type="negative")
                return
            except OSError as ex:
                ui.notify(f"Could not save the validation: {ex}", type="negative")
                return
            ui.notify(
                f"MT validation saved: {sample} {mc.mt_name(key)} {validation.value}",
                type="positive",
            )
            comment.value = ""
            changed["value"] = True
            history.refresh()

        ui.button("Save validation", icon="save", on_click=save).props(
            "color=primary"
        ).mark("mt-validation-save")


def _render_diagnostic(
    data_dir: Path,
    family_id: str,
    sample: str,
    key: str,
    own: Optional[Dict[str, Any]],
    rows: Sequence[Dict[str, Any]],
    parents: Dict[str, str],
    changed: Dict[str, bool],
) -> None:
    ui.label("Diagnostic").classes("text-base font-semibold text-blue-700 mt-2")
    # Outside the refreshable section, as the validation dialogs' anchors.
    anchor = ui.element("div")

    def open_review() -> None:
        with anchor:
            show_diagnostic_dialog(
                family_id=family_id,
                variant_key=key,
                gene=(own or {}).get("gene") or "",
                impact=(own or {}).get("transmission") or (own or {}).get("tier") or "",
                sample=sample,
                variant_type="mt",
                diagnostic_file=mc.diagnostic_file(data_dir),
                on_save_callback=on_change,
                details=snapshot(rows, sample, parents),
            )

    @ui.refreshable
    def section() -> None:
        verdict = mc.standing_diagnostics(data_dir, family_id).get(
            (family_id, sample, key), ""
        )
        with ui.row().classes("items-center gap-2"):
            for badge in mc.diagnostic_badge(verdict):
                ui.label(badge["label"]).classes(
                    "text-xs text-white rounded px-1"
                ).style(f"background-color: {badge['color']}").tooltip(
                    badge["tooltip"]
                ).mark("mt-diagnostic-verdict")
            if not verdict:
                ui.label("none").classes("text-xs text-gray-400 italic")
            ui.button("Diagnostic review", icon="biotech", on_click=open_review).props(
                "flat dense no-caps"
            ).mark("mt-diagnostic-open")

    def on_change(_action: str) -> None:
        changed["value"] = True
        section.refresh()

    section()
