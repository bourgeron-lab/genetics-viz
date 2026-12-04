"""The freq step's cohort frequencies on the family SNVs/Indels tab and the
variant dialog (utils/freq.py, components/freq_card.py)."""

import asyncio
import json

import datagen
from ui_helpers import capture_tables, login

DEFAULT = "/cohort/DEMO/family/1001?tab=snvs&wcfg=default"


async def _table(tables, tries=100):
    for _ in range(tries):
        if tables:
            return tables[-1]
        await asyncio.sleep(0.05)
    raise AssertionError("no table built")


def _by_variant(table):
    return {r["Variant"]: r for r in table["rows"]}


async def test_family_tab_shows_the_cohort_frequencies(user, data_dir, monkeypatch):
    datagen.add_freq(data_dir)
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(DEFAULT)
    await user.should_see(
        "Cohort frequencies: freq_v1 v2: 7 families, 18 genomes (12 founders)",
        retries=30,
    )
    await user.should_not_see(marker="freq-family-not-counted")
    table = await _table(tables)
    assert "freq_af" in table["columns"] and "freq_plat_skew" in table["columns"]
    rows = _by_variant(table)
    skewed = rows["chr7:32100000:A:G"]
    assert (skewed["freq_ac"], skewed["freq_an"], skewed["freq_n_families"]) == (
        7,
        36,
        2,
    )
    assert skewed["freq_plat_skew"] == "NovaSeq 6000"
    # In 1001's table only: no counted genome carries it, AN from the arrays
    private = rows["chr2:2000:G:T"]
    assert (private["freq_ac"], private["freq_an"], private["freq_f_an"]) == (0, 34, 22)
    # Standard View: the founders' AF and the carrier families, not the carrier freq.
    assert {"freq_f_af", "freq_n_families", "freq_grpmax_af"} <= set(table["visible"])
    assert "cohort_freq" not in table["visible"]


async def test_without_the_step_nothing_changes(user, data_dir, monkeypatch):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(DEFAULT)
    await user.should_see("Wombat Configuration: default", retries=30)
    table = await _table(tables)
    assert not [c for c in table["columns"] if c.startswith("freq_")]
    assert "cohort_freq" in table["visible"]
    await user.should_not_see(marker="freq-note")


async def test_a_family_not_counted_is_said(user, data_dir, monkeypatch):
    label_dir = datagen.add_freq(data_dir)
    manifest = label_dir / "v2" / "manifest.tsv"
    lines = manifest.read_text().splitlines(keepends=True)
    manifest.write_text("".join(x for x in lines if not x.startswith("1001\t")))
    await login(user, "reader")
    await user.open(DEFAULT)
    await user.should_see(marker="freq-family-not-counted", retries=30)
    await user.should_see("Family 1001 is not counted in v2", retries=5)


async def test_another_format_is_not_read(user, data_dir, monkeypatch):
    label_dir = datagen.add_freq(data_dir)
    info_path = label_dir / "v2" / "freq.json"
    info_path.write_text(json.dumps({**json.loads(info_path.read_text()), "format": 3}))
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(DEFAULT)
    await user.should_see(marker="freq-unsupported", retries=30)
    table = await _table(tables)
    assert not [c for c in table["columns"] if c.startswith("freq_")]
    assert "cohort_freq" in table["visible"]


async def _open_dialog(user, table, variant):
    row = dict(_by_variant(table)[variant])
    sent = {k: v for k, v in row.items() if not k.startswith("_")}
    with user.client:
        table["on_row_action"]({"action": "view_variant", "row": sent})


async def test_variant_dialog_breakdown_and_skew(user, data_dir, monkeypatch):
    datagen.add_freq(data_dir)
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(DEFAULT)
    table = await _table(tables)
    await _open_dialog(user, table, "chr7:32100000:A:G")
    await user.should_see(marker="freq-card", retries=20)
    await user.should_see(marker="freq-skew")
    await user.should_see("Admixed American")
    await user.should_see("NovaSeq 6000")
    await user.should_not_see(marker="freq-no-site")


async def test_variant_dialog_without_a_site(user, data_dir, monkeypatch):
    datagen.add_freq(data_dir)
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(DEFAULT)
    table = await _table(tables)
    await _open_dialog(user, table, "chr2:2000:G:T")
    await user.should_see(marker="freq-no-site", retries=20)
    await user.should_not_see(marker="freq-skew")
