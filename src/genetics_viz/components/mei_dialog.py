"""MEI review: one mobile element insertion of one member, opened from an MEI table.

The dialog shows what the ``mei`` step wrote for the insertion (element,
gene, frequencies, call, transmission, ClinVar sites), the other members'
calls at the site, the reads around it in IGV (the carrier and its sequenced
parents; any other member on demand, soft clips shown: MEGAnE finds an
insertion by its clipped reads and discordant mates), the validation and the
diagnostic.

As the MT review, it hangs from an anchor outside the tab's refreshable
section: a save redraws that section, which would otherwise delete the open
dialog.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence

from nicegui import ui

from genetics_viz.components.diagnostic_dialog import show_diagnostic_dialog
from genetics_viz.components.diagnostic_loader import (
    add_diagnostic_status_to_row,
    load_diagnostic_map,
)
from genetics_viz.utils import mei
from genetics_viz.utils import mei_curation as mc
from genetics_viz.utils.auth import can_write, get_current_user
from genetics_viz.utils.data_availability import cram_urls
from genetics_viz.utils.diagnostic_badges import (
    verdict_color,
    verdict_label,
    verdict_symbol,
)

#: Bases shown each side of the insertion in IGV.
IGV_FLANK = 150
#: Height of one alignment track, in px.
TRACK_HEIGHT = 300
#: A member's call within this many bases, of the same class, is the same site.
SITE_WINDOW = 50

_MEMBER_COLUMNS = [
    ("sample", "Sample"),
    ("relation", "Member"),
    ("call", "Call"),
    ("gt", "GT"),
    ("pos", "Position"),
    ("subfamily", "Subfamily"),
    ("transmission", "Transmission"),
]


def member_calls(
    rows: Sequence[Dict[str, Any]],
    members: Sequence[str],
    relation_of: Dict[str, str],
    chrom: str,
    pos: int,
    mei_class: str,
) -> List[Dict[str, Any]]:
    """Each member's nearest call of the class within :data:`SITE_WINDOW`."""
    out = []
    for m in members:
        near = [
            r
            for r in rows
            if r.get("sample") == m
            and r.get("chrom") == chrom
            and r.get("mei_class") == mei_class
            and abs((r.get("pos") or 0) - pos) <= SITE_WINDOW
        ]
        best = min(near, key=lambda r: abs(r["pos"] - pos)) if near else None
        out.append(
            {
                "sample": m,
                "relation": relation_of.get(m, ""),
                "call": "called" if best else "no PASS call",
                "gt": (best or {}).get("gt") or "",
                "pos": (best or {}).get("pos") or "",
                "subfamily": (best or {}).get("subfamily") or "",
                "transmission": mei.transmission_info((best or {}).get("transmission"))[
                    "label"
                ]
                if (best or {}).get("transmission")
                else "",
            }
        )
    return out


def facts(row: Dict[str, Any]) -> List[tuple]:
    """(label, value) pairs of what the step wrote, missing values left out."""

    def join(*parts: Any) -> str:
        return " · ".join(str(p) for p in parts if p not in (None, ""))

    age = row.get("subfamily_age")
    cons = row.get("consequence")
    worst = row.get("worst_consequence")
    pairs = [
        (
            "Element",
            join(
                mei.class_info(row.get("mei_class"))["label"],
                row.get("subfamily"),
                mei.age_info(age)["label"] if age else "",
            ),
        ),
        (
            "Gene",
            join(
                row.get("gene_symbol") or row.get("gene"),
                row.get("transcript"),
            ),
        ),
        (
            "Consequence",
            join(
                mei.consequence_info(cons)["label"] if cons else "",
                row.get("location"),
                f"{row['splice_distance']} bp from the exon"
                if row.get("splice_distance") is not None
                else "",
                f"{mei.consequence_info(worst)['label']} on another transcript"
                if worst and worst != cons
                else "",
            ),
        ),
        (
            "Strand",
            join(
                f"element {row['me_strand']}" if row.get("me_strand") else "",
                row.get("orientation") and f"{row['orientation']} to the transcript",
            ),
        ),
        (
            "Inserted",
            join(
                f"consensus {row['element_span']}" if row.get("element_span") else "",
                f"{row['element_length']} bp" if row.get("element_length") else "",
                {"yes": "full length", "no": "5' truncated"}.get(
                    row.get("full_length") or "", ""
                ),
                f"TSD {row['tsd_length']} bp" if row.get("tsd_length") else "",
                {"yes": "poly(A) tail", "no": "no poly(A) tail"}.get(
                    row.get("polya") or "", ""
                ),
            ),
        ),
        (
            "Frequency",
            join(
                f"gnomAD-SV {mei.af_text(row.get('gnomad_af'))}",
                f"long-read {mei.af_text(row.get('longread_af'))}",
                f"cohort {mei.af_text(row.get('internal_af'))}",
            ),
        ),
        (
            "Call",
            join(
                f"GT {row['gt']}" if row.get("gt") else "",
                f"CN confidence {row['cn_conf']}" if row.get("cn_conf") else "",
                row.get("filter"),
                f"rescued by {row['rescue']}" if row.get("rescue") else "",
            ),
        ),
        (
            "Transmission",
            mei.transmission_info(row.get("transmission"))["label"]
            if row.get("transmission")
            else "",
        ),
        (
            "Masked",
            "in a centromere or an acrocentric arm: calls there are unreliable"
            if row.get("masked") == 1
            else "",
        ),
        ("Known pathogenic", row.get("known_pathogenic") or ""),
        (
            "Library",
            mei.sample_flag_info(row["sample_flag"])["meaning"]
            if row.get("sample_flag")
            else "",
        ),
        (
            "Pipeline score",
            f"{row['composite_score']:g}" if row.get("composite_score") else "",
        ),
    ]
    return [(label, value) for label, value in pairs if value]


def snapshot(row: Dict[str, Any], calls: Sequence[Dict[str, Any]]) -> Dict[str, str]:
    """The diagnostic's snapshot, for the report."""
    carriers = [
        f"{c['sample']} {c['gt']}".strip()
        for c in calls
        if c["call"] == "called" and c["sample"] != row.get("sample")
    ]
    return {
        "Source": "mei step (MEGAnE)",
        "Zygosity": row.get("gt") or "",
        "Segregation": mei.transmission_info(row.get("transmission"))["label"]
        if row.get("transmission")
        else "",
        "Carriers": "; ".join(carriers),
        "Frequency": f"gnomAD-SV {mei.af_text(row.get('gnomad_af'))}, long-read"
        f" {mei.af_text(row.get('longread_af'))}, cohort"
        f" {mei.af_text(row.get('internal_af'))}",
    }


def show_mei_dialog(
    anchor: ui.element,
    data_dir: Path,
    family_id: str,
    row: Dict[str, Any],
    *,
    label: str,
    members: Sequence[str],
    relation_of: Dict[str, str],
    family_rows: Sequence[Dict[str, Any]],
    on_saved: Optional[Callable[[], None]] = None,
    on_closed: Optional[Callable[[], None]] = None,
) -> None:
    """Open the review of ``row`` (a table row of :func:`mei.table_rows`).

    ``on_closed`` runs on every close, after ``on_saved``.
    """
    curator = can_write()
    sample = row["sample"]
    key = row["_variant_key"]
    calls = member_calls(
        family_rows, members, relation_of, row["chrom"], row["pos"], row["mei_class"]
    )
    changed = {"value": False}

    def on_close(e: Any) -> None:
        if e.value:
            return
        if changed["value"] and on_saved is not None:
            changed["value"] = False
            on_saved()
        if on_closed is not None:
            on_closed()

    anchor.clear()  # the previous review's dialog
    with anchor:
        dialog = ui.dialog().props("maximized")
    with dialog, ui.card().classes("w-full h-full").mark("mei-dialog"):
        dialog.on_value_change(on_close)
        with ui.column().classes("w-full p-4 gap-2"):
            with ui.row().classes("items-center w-full"):
                gene = row.get("gene_symbol") or ""
                ui.label(
                    mc.mei_name(key) + (f" · {gene}" if gene else "") + f" — {sample}"
                ).classes("text-xl font-bold text-blue-900")
                ui.space()
                ui.button(icon="close", on_click=dialog.close).props("flat round").mark(
                    "mei-dialog-close"
                )

            ui.label("What the mei step wrote").classes(
                "text-base font-semibold text-blue-700"
            )
            with (
                ui.grid(columns="auto 1fr")
                .classes("gap-x-4 gap-y-0 text-sm")
                .mark("mei-facts")
            ):
                for name, value in facts(row):
                    ui.label(name).classes("text-gray-600")
                    ui.label(value)
            _render_links(row)

            ui.label("The family's calls at this site").classes(
                "text-base font-semibold text-blue-700 mt-2"
            )
            ui.table(
                columns=[
                    {"name": f, "label": text, "field": f, "align": "left"}
                    for f, text in _MEMBER_COLUMNS
                ],
                rows=[{**c, "id": i} for i, c in enumerate(calls)],
                row_key="id",
            ).props("dense flat").classes("w-full").mark("mei-members")
            ui.label(
                f"PASS calls of the same class within {SITE_WINDOW} bp; a member with"
                " none may still carry it (missed, or filtered)."
            ).classes("text-xs text-gray-500")

            _render_igv(data_dir, row, members, relation_of)
            _render_validation(data_dir, family_id, label, row, changed, curator)
            _render_diagnostic(data_dir, family_id, row, calls, changed)
    dialog.open()


def _render_links(row: Dict[str, Any]) -> None:
    chrom, pos = row["chrom"], row["pos"]
    links = [
        (
            "UCSC",
            "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38"
            f"&position={chrom}:{max(1, pos - 500)}-{pos + 500}",
        ),
        (
            "gnomAD SVs",
            f"https://gnomad.broadinstitute.org/region/{chrom.removeprefix('chr')}"
            f"-{max(1, pos - 500)}-{pos + 500}?dataset=gnomad_sv_r4",
        ),
    ]
    for vcv in (row.get("known_pathogenic") or "").split(","):
        if vcv:
            number = vcv.removeprefix("VCV").lstrip("0")
            links.append(
                (
                    f"ClinVar {vcv}",
                    f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{number}/",
                )
            )
    with ui.row().classes("items-center gap-3"):
        for text, href in links:
            ui.link(text, href, new_tab=True).classes("text-sm").mark(
                f"mei-link-{text.split()[0].lower()}"
            )


def _render_igv(
    data_dir: Path,
    row: Dict[str, Any],
    members: Sequence[str],
    relation_of: Dict[str, str],
) -> None:
    sample = row["sample"]
    ui.label("Reads at the insertion").classes(
        "text-base font-semibold text-blue-700 mt-2"
    )
    crams = {m: cram_urls(data_dir, m) for m in {*members, sample}}
    if crams.get(sample) is None:
        ui.label(f"No CRAM for {sample}.").classes("text-sm text-gray-500 italic")
        return
    # The carrier and its parents at first; anyone else on demand.
    shown: List[str] = [sample] + [
        m
        for m in members
        if m != sample and relation_of.get(m) in ("father", "mother") and crams.get(m)
    ]
    others = [m for m in members if m not in shown and crams.get(m)]

    def label_of(m: str) -> str:
        role = "carrier" if m == sample else relation_of.get(m, "")
        return f"{m} ({role})" if role else m

    def tracks() -> List[Dict[str, Any]]:
        return [
            {
                "name": label_of(m),
                "type": "alignment",
                "format": "cram",
                **crams[m],
                "height": TRACK_HEIGHT,
                "displayMode": "SQUISHED",
                "showSoftClips": True,
                "viewAsPairs": False,
            }
            for m in shown
            if crams.get(m)
        ]

    box = ui.element("div").classes("w-full").mark("mei-igv")
    igv_id = f"igv-mei-{id(box)}"
    box._props["id"] = igv_id
    browser_var = f"igvMei_{id(box)}"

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

                ui.checkbox(label_of(m), value=False, on_change=make_handler(m)).props(
                    "dense"
                ).mark(f"mei-igv-track-{m}")

    pos = row["pos"]
    config = {
        "genome": "hg38",
        "locus": f"{row['chrom']}:{max(1, pos - IGV_FLANK)}-{pos + IGV_FLANK}",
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
        "An insertion is not in the reference: look for reads clipped at the same"
        " base on both sides, and mates mapped elsewhere (to copies of the element)."
    ).classes("text-xs text-gray-500")


def _render_validation(
    data_dir: Path,
    family_id: str,
    label: str,
    row: Dict[str, Any],
    changed: Dict[str, bool],
    curator: bool,
) -> None:
    sample, key = row["sample"], row["_variant_key"]
    ui.label("Validation").classes("text-base font-semibold text-blue-700 mt-2")

    @ui.refreshable
    def history() -> None:
        rows = mc.read_mei_validations(data_dir, family_id, key, sample)
        if not rows:
            ui.label("No validation recorded for this insertion.").classes(
                "text-sm text-gray-500 italic"
            )
            return
        fields = [
            ("Validation", "Validation"),
            ("Inheritance", "Inheritance"),
            ("Subfamily", "Subfamily"),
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
        ).props("dense flat").classes("w-full").mark("mei-validation-history")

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
            .mark("mei-validation")
        )
        inheritance = (
            ui.select(
                mc.INHERITANCES,
                value=mc.suggested_inheritance(row.get("transmission"), row.get("gt")),
                label="Inheritance",
            )
            .props("outlined dense")
            .classes("w-40")
            .mark("mei-inheritance")
        )
        comment = (
            ui.input("Comment")
            .props("outlined dense")
            .classes("flex-1 min-w-48")
            .mark("mei-comment")
        )

        def save() -> None:
            try:
                mc.save_mei_validation(
                    data_dir,
                    family_id=family_id,
                    sample=sample,
                    key=key,
                    user=get_current_user() or "",
                    validation=validation.value,
                    inheritance=inheritance.value,
                    mei_class=row.get("mei_class") or "",
                    subfamily=row.get("subfamily") or "",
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
                f"MEI validation saved: {sample} {mc.mei_name(key)} {validation.value}",
                type="positive",
            )
            comment.value = ""
            changed["value"] = True
            history.refresh()

        ui.button("Save validation", icon="save", on_click=save).props(
            "color=primary"
        ).mark("mei-validation-save")


def _render_diagnostic(
    data_dir: Path,
    family_id: str,
    row: Dict[str, Any],
    calls: Sequence[Dict[str, Any]],
    changed: Dict[str, bool],
) -> None:
    sample, key = row["sample"], row["_variant_key"]
    ui.label("Diagnostic").classes("text-base font-semibold text-blue-700 mt-2")
    anchor = ui.element("div")

    def open_review() -> None:
        with anchor:
            show_diagnostic_dialog(
                family_id=family_id,
                variant_key=key,
                gene=row.get("gene_symbol") or row.get("gene") or "",
                impact=mc.impact_text(row),
                sample=sample,
                variant_type="mei",
                diagnostic_file=mc.diagnostic_file(data_dir),
                on_save_callback=on_change,
                details=snapshot(row, calls),
            )

    @ui.refreshable
    def section() -> None:
        status: Dict[str, Any] = {}
        add_diagnostic_status_to_row(
            status,
            load_diagnostic_map(mc.diagnostic_file(data_dir), family_id),
            key,
            sample,
        )
        verdict = status.get("Diagnostic") or ""
        with ui.row().classes("items-center gap-2"):
            if verdict:
                ui.label(verdict_symbol(verdict) or verdict).classes(
                    "text-xs text-white rounded px-1"
                ).style(f"background-color: {verdict_color(verdict)}").tooltip(
                    verdict_label(verdict)
                ).mark("mei-diagnostic-verdict")
            else:
                ui.label("none").classes("text-xs text-gray-400 italic")
            ui.button("Diagnostic review", icon="biotech", on_click=open_review).props(
                "flat dense no-caps"
            ).mark("mei-diagnostic-open")

    def on_change(_action: str) -> None:
        changed["value"] = True
        section.refresh()

    section()
