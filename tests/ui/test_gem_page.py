"""/GEM: the SSC calls table, a family's LRR/BAF plot, the region box and zoom.

The page is public (students open it without an account), so these tests run
without logging in.
"""

import asyncio
from pathlib import Path

import pytest
import yaml
from nicegui import background_tasks, ui
from ui_helpers import capture_tables, login

import datagen


@pytest.fixture
def config_file(config_file: Path, tmp_path: Path) -> Path:
    config = yaml.safe_load(config_file.read_text())
    config["ssc_arrays_dir"] = str(datagen.build_ssc_arrays(tmp_path))
    config_file.write_text(yaml.safe_dump(config))
    return config_file


def _series(chart: ui.echart) -> dict:
    return {s["name"]: s for s in chart.options["series"]}


async def _chart_for(user, iid: str, start: int, end: int) -> ui.echart:
    """The plot once it shows ``iid`` over ``start``-``end`` (it loads off-thread)."""
    for _ in range(200):
        charts = [e for e in user.client.elements.values() if isinstance(e, ui.echart)]
        for chart in charts:
            axis = chart.options["xAxis"][0]
            if f"{iid} LRR" in _series(chart) and (axis["min"], axis["max"]) == (
                start,
                end,
            ):
                return chart
        await asyncio.sleep(0.05)
    raise AssertionError(f"no chart of {iid} over {start}-{end}")


async def test_calls_table_opens_the_family_at_the_call(user, monkeypatch):
    tables = capture_tables(monkeypatch)
    await user.open("/GEM")
    await user.should_see("4 calls from 0c_SSC_CNVs_byVariant.txt", retries=50)
    table = next(t for t in tables if "inherited" in t["columns"])
    assert [r["IID"] for r in table["rows"]] == [
        "11000P1",
        "11000S1",
        "11000MO",
        "12000P1",
    ]

    # The eye of the S1 call (inherited from the mother) opens family 11000 there.
    row = table["rows"][1]

    async def click_eye() -> None:
        # As NiceGUI runs an async handler: in the client's slot.
        with user.client:
            await table["on_row_action"]({"action": "show", "row": row})

    background_tasks.create(click_eye())
    region = ssc_padded("X", 22_672_011, 23_063_857)
    chart = await _chart_for(user, "11000S1", *region)
    series = _series(chart)
    assert ["11000FA LRR", "11000MO LRR", "11000P1 LRR", "11000S1 LRR"] == [
        n for n in series if n.endswith(" LRR")
    ]
    focus = series["11000S1 LRR"]["markArea"]["data"][0][0]["itemStyle"]
    assert focus.get("borderWidth")
    await user.should_see("Family 11000")
    await user.should_see("11000S1 · Sibling 1 · 1 call")
    assert user.find(marker="gem-region").elements.pop().value == (
        f"chrX:{region[0]:,}-{region[1]:,}"
    )


async def test_region_box_gene_and_zoom_buttons(user):
    await user.open("/GEM?fid=12000&r=16:29000000-31000000")
    await _chart_for(user, "12000P1", 29_000_000, 31_000_000)
    await user.should_see("Family 12000")

    user.find(marker="gem-region").clear().type("NRXN1")
    user.find(marker="gem-go").click()
    await _chart_for(user, "12000P1", 49_588_628, 51_816_689)
    await user.should_see("NRXN1 (ENSG00000179915)")

    user.find(marker="gem-zoom-in").click()
    from genetics_viz.pages.gem import ssc

    zoomed = ssc.zoom(ssc.Region("2", 49_588_628, 51_816_689), 1 / 3)
    chart = await _chart_for(user, "12000P1", zoomed.start, zoomed.end)
    assert _series(chart)["12000P1 LRR"]["data"]

    # A zoom in the chart (slider, drag, Ctrl + wheel) reads that window again.
    user.find(marker="gem-chart").trigger(
        "chart:datazoom", {"batch": [{"start": 25, "end": 50}]}
    )
    part = ssc.sub_region(zoomed, 25, 50)
    await _chart_for(user, "12000P1", part.start, part.end)

    user.find(marker="gem-whole").click()
    await _chart_for(user, "12000P1", 1, 243_199_373)


async def test_unknown_family_and_bad_region(user):
    await user.open("/GEM")
    await user.should_see("4 calls", retries=50)
    user.find(marker="gem-fid").type("99999")
    user.find(marker="gem-open").click()
    await user.should_see("No bedgraph for family 99999 in the SSC folder.")
    user.find(marker="gem-fid").clear().type("11000FA")
    user.find(marker="gem-open").click()
    await user.should_see("An SSC family ID is a number, such as 11000.")
    user.find(marker="gem-region").type("NOTAGENE")
    user.find(marker="gem-go").click()
    await user.should_see("No chromosome, region or GRCh37 gene matches “NOTAGENE”.")


async def test_trailing_slash_redirects(user):
    await user.open("/GEM/")
    await user.should_see("SSC microarrays")


async def test_public_page_has_no_menu_and_the_rest_stays_locked(user):
    await user.open("/GEM")
    await user.should_see("SSC microarrays")
    await user.should_see(marker="gem-header")
    await user.should_see("Genetics-Viz")
    for menu in ("Home", "Validation", "Diagnostic", "Search"):
        await user.should_not_see(menu)
    # Every other page still asks for a login.
    await user.open("/")
    await user.should_see("Sign in to continue")


async def test_logged_in_users_see_the_same_page(user):
    await login(user, "curator")
    await user.open("/GEM")
    await user.should_see("4 calls from 0c_SSC_CNVs_byVariant.txt", retries=50)
    await user.should_not_see("Validation")


async def test_unreachable_folder_names_no_path(user, config_file, tmp_path, caplog):
    import shutil

    shutil.rmtree(tmp_path / "ssc_bedgraphs")
    await user.open("/GEM")
    await user.should_see("The SSC array folder is not reachable.")
    await user.should_not_see("ssc_bedgraphs")
    assert any("ssc_bedgraphs" in r.getMessage() for r in caplog.records)


def ssc_padded(chrom, start, end):
    from genetics_viz.pages.gem import ssc

    region = ssc.padded(chrom, start, end)
    return region.start, region.end
