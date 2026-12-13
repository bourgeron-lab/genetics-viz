"""The MEI views (ghfc-ngs mei step): the SVs tab's MEI sub-tab, its review
dialog and validations, and the cohort MEI tab."""

import asyncio
import csv
import sys

import datagen
import pytest
from nicegui import ui
from ui_helpers import capture_tables, login

from genetics_viz.utils import mei


@pytest.fixture
def data_dir(tmp_path):
    """The synthetic data with the cohort's MEI table."""
    data = datagen.build_data_dir(tmp_path)
    datagen.add_mei(data)
    return data


async def _rows_table(tables, n_before=0, column="locus"):
    """The newest table with ``column`` built after the first ``n_before``."""
    for _ in range(200):
        found = [t for t in tables[n_before:] if column in t["columns"]]
        if found:
            return found[-1]
        await asyncio.sleep(0.05)
    raise AssertionError("no MEI table built")


def _keys(table):
    return sorted((r["sample"], r["pos"]) for r in table["rows"])


def _tab_disabled(user, marker, label):
    bar = user.find(marker=marker).elements.pop()
    tab = next(
        t
        for t in bar.descendants()
        if isinstance(t, ui.tab) and t.props["name"] == label
    )
    return "disable" in tab.props


@pytest.mark.parametrize("path", ["/cohort/DEMO/family/1001", "/family/1001"])
async def test_family_mei_subtab_opens_on_rare_exonic_insertions(
    user, monkeypatch, data_dir, path
):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open(f"{path}?tab=svs&svtab=mei")
    await user.should_see("Mobile element insertions (MEGAnE)", retries=60)
    table = await _rows_table(tables, column="locus")
    # Rare, at an exon: S3's de novo SHANK3 Alu and S1's UTR Alu at a ClinVar
    # site; not the common L1, not the masked SVA, not other families'.
    assert _keys(table) == [("S1", 5000), ("S3", 51150000)]
    # A known pathogenic site first, then the tiered gene.
    assert table["rows"][0]["known_pathogenic"] == "VCV000012345"
    assert table["rows"][1]["gene_symbol"] == "SHANK3"
    assert {"locus", "gene", "transmission", "Validation"} <= set(table["columns"])
    # No member of 1001 is flagged
    await user.should_not_see(marker="mei-noisy")

    n = len(tables)
    user.find(marker="mei-preset-all").click()
    assert len((await _rows_table(tables, n, column="locus"))["rows"]) == 5
    n = len(tables)
    user.find(marker="mei-preset-de_novo").click()
    assert _keys(await _rows_table(tables, n, column="locus")) == [("S3", 51150000)]
    # Near an exon: the intronic L1 is 2,100 bp away, so still left out.
    n = len(tables)
    user.find(marker="mei-preset-near_exon").click()
    near = await _rows_table(tables, n, column="locus")
    assert ("S3", 51150000) in _keys(near)
    assert all(r["consequence"] != "intron" for r in near["rows"])
    await user.should_see(marker="mei-max-splice-distance")
    await user.should_see(marker="mei-max-loeuf")
    # The truncated L1 (S3's, inherited): the switch leaves it out, the Alu stays.
    user.find(marker="mei-preset-all").click()
    n = len(tables)
    user.find(marker="mei-hide-truncated-l1").click()
    kept = _keys(await _rows_table(tables, n, column="locus"))
    assert ("S3", 1000000) not in kept and ("S3", 51150000) in kept


async def test_the_review_tells_full_length_tsd_and_poly_a(user, monkeypatch, data_dir):
    await login(user, "reader")
    await user.open(
        "/cohort/DEMO/family/1001?tab=svs&svtab=mei&meiv=S3:chr2:1000000:LINE1"
    )
    await user.should_see(marker="mei-dialog", retries=60)
    await user.should_see("5' truncated", retries=10)
    await user.should_see("TSD 12 bp")
    await user.should_see("poly(A) tail")
    # Intronic on the MANE transcript, in a minor transcript's 5' UTR
    await user.should_see(
        mei.consequence_info("utr5")["label"] + " on another transcript"
    )


async def test_review_from_the_link_and_a_curator_validation(
    user, monkeypatch, data_dir
):
    await login(user, "curator")
    await user.open(
        "/cohort/DEMO/family/1001?tab=svs&svtab=mei&meiv=S3:chr22:51150000:ALU"
    )
    await user.should_see(marker="mei-dialog", retries=60)
    await user.should_see("Alu insertion at chr22:51150000 · SHANK3 — S3", retries=10)
    await user.should_see(marker="mei-members")
    # The step said absent in parents: the form proposes de novo.
    inheritance = user.find(marker="mei-inheritance").elements.pop()
    assert inheritance.value == "de novo"
    user.find(marker="mei-comment").type("clipped reads both sides")
    user.find(marker="mei-validation-save").click()
    await user.should_see("MEI validation saved", retries=20)

    path = data_dir / "validations" / "meis.tsv"
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    row = rows[0]
    assert (row["FID"], row["Sample"], row["Variant"]) == (
        "1001",
        "S3",
        "chr22:51150000:INS:ALU",
    )
    assert (row["Inheritance"], row["Validation"], row["MeiLabel"]) == (
        "de novo",
        "present",
        datagen.MEI_LABEL,
    )


async def test_readers_cannot_validate(user, monkeypatch, data_dir):
    await login(user, "reader")
    await user.open(
        "/cohort/DEMO/family/1001?tab=svs&svtab=mei&meiv=S3:chr22:51150000:ALU"
    )
    await user.should_see(marker="mei-dialog", retries=60)
    await user.should_see("Curators and administrators can record validations")
    await user.should_not_see(marker="mei-validation-save")


async def test_closing_the_review_drops_it_from_the_link(user, monkeypatch, data_dir):
    pushed = []
    page_link = sys.modules["genetics_viz.components.page_link"].PageLink
    monkeypatch.setattr(page_link, "push", lambda self: pushed.append(self.url()))
    await login(user, "reader")
    await user.open(
        "/cohort/DEMO/family/1001?tab=svs&svtab=mei&meiv=S3:chr22:51150000:ALU"
    )
    await user.should_see(marker="mei-dialog", retries=60)
    dialog = next(d for d in user.find(kind=ui.dialog).elements if d.value)
    dialog.value = False
    for _ in range(100):
        if pushed and "meiv=" not in pushed[-1]:
            break
        await asyncio.sleep(0.05)
    assert pushed and "meiv=" not in pushed[-1]
    assert "svtab=mei" in pushed[-1]


async def test_cohort_mei_tab(user, monkeypatch, data_dir):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO?tab=mei")
    await user.should_see("Genes hit in two or more families", retries=60)
    genes = await _rows_table(tables, column="n_families")
    assert [g["gene"] for g in genes["rows"]] == [datagen.SHANK3_ENSG]
    assert genes["rows"][0]["gene_badges"][0]["label"] == "SHANK3"
    insertions = await _rows_table(tables, column="FID")
    assert _keys(insertions) == [("S1", 5000), ("S3", 51150000), ("S4", 51150010)]
    assert {r["FID"] for r in insertions["rows"]} == {"1001", "1002"}
    await user.should_see(marker="cohort-mei-note")
    # S5's library is flagged: a warning with its counts
    await user.should_see("560 of its 2,300 insertions")


async def test_a_noisy_library_is_named_on_its_family(user, monkeypatch, data_dir):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/AU-X-1?tab=svs&svtab=mei&mpre=all")
    await user.should_see("Mobile element insertions (MEGAnE)", retries=60)
    await user.should_see(marker="mei-noisy")
    table = await _rows_table(tables, column="locus")
    assert table["rows"][0]["sample_flag_badges"][0]["label"] == "noisy library"
    assert "sample_flag" in table["columns"]


async def test_without_a_table_the_subtab_is_disabled(user, monkeypatch, data_dir):
    import shutil

    shutil.rmtree(data_dir / "cohorts" / "DEMO" / "mei")
    await login(user, "reader")
    await user.open("/cohort/DEMO/family/1001?tab=svs")
    await user.should_see("WisecondorX Aberrations", retries=30)
    assert _tab_disabled(user, "svs-subtabs", "MEI")


async def test_diagnostics_panel_reads_an_mei(user, monkeypatch, data_dir):
    diagnostics = data_dir / "diagnostics"
    diagnostics.mkdir(exist_ok=True)
    (diagnostics / "meis.tsv").write_text(
        "FID\tVariant\tGene\tImpact\tSample\tUser\tTimestamp\tComment\tIgnore"
        "\tDiagnostic\n"
        "1001\tchr22:51150000:INS:ALU\tSHANK3\tcoding\tS3\tcurator"
        "\t2026-12-10T10:00:00\t\t0\tpathogenic\n"
    )
    await login(user, "reader")
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see(marker="diagnostic-mei", retries=30)
    await user.should_see("Alu insertion at chr22:51150000 · SHANK3")
    await user.should_not_see("chr22:51150000:INS:ALU")
