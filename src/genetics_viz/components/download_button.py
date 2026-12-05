"""The Download button of the cohort and family tabs.

One export gives a plain button; several give a menu with one entry per file
(a TSV, an HTML document, or a ready file such as a zip) plus, optionally,
"All tables (.zip)", which leaves out the entries marked ``in_zip=False``. Each
export is built when it is clicked, from the tab's state at that moment, off
the event loop: a builder must not touch ``app.storage`` (resolve the user's role before, at render).

The content always reaches ``ui.download`` as bytes. NiceGUI's test client
takes a ``str`` for a URL and fetches it.

A student gets no button at all, and the senders check again.
"""

import asyncio
import logging
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Union

from nicegui import ui

from genetics_viz.utils.auth import can_download
from genetics_viz.utils.export import zip_texts

logger = logging.getLogger(__name__)

_TSV = "text/tab-separated-values"


@dataclass
class Download:
    """One TSV a tab offers."""

    #: Short id, used in the menu entry's test mark.
    key: str
    label: str
    filename: Callable[[], str]
    #: The TSV text; ``None``, ``""`` or a header alone when there is nothing
    #: to export. Bytes are a ready file, sent as they are (``b""``: nothing).
    build: Callable[[], Union[str, bytes, None]]
    #: Another format (an HTML document, a zip): its builder returns ``""``
    #: (or ``b""``) when there is nothing to export.
    media_type: str = _TSV
    #: Part of "All tables (.zip)". A ready file that is not one of the tab's
    #: tables (the QC bundle) is offered after it, apart.
    in_zip: bool = True


def _has_rows(text: Union[str, bytes, None]) -> bool:
    if isinstance(text, bytes):
        return bool(text)
    return bool(text) and text.count("\n") > 1


async def _build(download: Download) -> Union[str, bytes, None]:
    try:
        return await asyncio.to_thread(download.build)
    except Exception:
        logger.warning("Failed to build export %s", download.key, exc_info=True)
        ui.notify(f"Could not build {download.label}", type="negative")
        return None


def _refused() -> bool:
    if can_download():
        return False
    ui.notify("Downloads are not open to your account", type="negative")
    return True


async def _send(download: Download) -> None:
    if _refused():
        return
    content = await _build(download)
    if not _has_rows(content):
        ui.notify("Nothing to download", type="info")
        return
    if isinstance(content, str):
        content = content.encode("utf-8")
    ui.download(content, download.filename(), media_type=download.media_type)


async def _send_zip(downloads: List[Download], filename: Callable[[], str]) -> None:
    if _refused():
        return
    files: Dict[str, str] = {}
    for download in downloads:
        if not download.in_zip:
            continue
        text = await _build(download)
        if isinstance(text, str) and _has_rows(text):
            files[download.filename()] = text
    if not files:
        ui.notify("Nothing to download", type="info")
        return
    ui.download(zip_texts(files), filename(), media_type="application/zip")


def download_button(
    downloads: List[Download],
    mark: str,
    zip_filename: Optional[Callable[[], str]] = None,
) -> Optional[ui.button]:
    """``Download``, a button for one export or a menu for several.

    ``mark`` tags the button; menu entries are tagged ``<mark>-<key>`` and the
    zip entry ``<mark>-zip``. ``None``, and nothing drawn, for a student.
    """
    if not can_download():
        return None
    props = "outline color=blue size=sm"
    if len(downloads) == 1:
        only = downloads[0]
        return (
            ui.button("Download", icon="download", on_click=lambda: _send(only))
            .props(props)
            .tooltip(only.label)
            .mark(mark)
        )

    def entry(download: Download) -> Callable:
        async def handler() -> None:
            await _send(download)

        return handler

    with ui.button("Download", icon="download").props(props).mark(mark) as button:
        with ui.menu():
            for download in downloads:
                if download.in_zip:
                    ui.menu_item(download.label, on_click=entry(download)).mark(
                        f"{mark}-{download.key}"
                    )
            if zip_filename is not None:
                ui.separator()
                ui.menu_item(
                    "All tables (.zip)",
                    on_click=lambda: _send_zip(downloads, zip_filename),
                ).mark(f"{mark}-zip")
            apart = [d for d in downloads if not d.in_zip]
            if apart:
                ui.separator()
            for download in apart:
                ui.menu_item(download.label, on_click=entry(download)).mark(
                    f"{mark}-{download.key}"
                )
    return button
