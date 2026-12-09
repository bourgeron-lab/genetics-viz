"""The MT tabs (ghfc-ngs mito step) on the family and cohort pages."""

import asyncio

import datagen
import pytest
from nicegui import ui
from ui_helpers import capture_tables, login, open_tab


@pytest.fixture
def data_dir(tmp_path):
    """The synthetic data with the mito tables, before the app boots: family
    MTQ is added to DEMO's pedigree, which the app reads at start."""
    data = datagen.build_data_dir(tmp_path)
    datagen.add_mito(data)
    return data


async def _latest(tables, column, after=0):
    """The newest table with ``column`` built after the first ``after`` tables."""
    for _ in range(100):
        found = [t for t in tables[after:] if column in t["columns"]]
        if found:
            return found[-1]
        await asyncio.sleep(0.05)
    raise AssertionError(f"no table with {column}")


def _row(table, variant, sample=None):
    return next(
        r
        for r in table["rows"]
        if r["variant"] == variant and (sample is None or r["sample"] == sample)
    )


def _tab_disabled(user, marker, label):
    bar = user.find(marker=marker).elements.pop()
    tab = next(
        t
        for t in bar.descendants()
        if isinstance(t, ui.tab) and t.props["name"] == label
    )
    return "disable" in tab.props


@pytest.mark.parametrize("path", ["/cohort/DEMO/family/1001", "/family/1001"])
async def test_family_mt_tab(user, monkeypatch, data_dir, path):
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open(path)
    await user.should_see("Family: 1001", retries=10)
    open_tab(user, "family-tabs", "MT")
    await user.should_see("Maternal line consistent (H1c3)", retries=50)
    await user.should_see(marker="mt-member-S1")
    await user.should_see("Cell line")
    await user.should_see("Haplogroup J1c2 (0.93)")

    table = await _latest(tables, "transmission")
    # The header filters open on the coding region and PASS (or not called):
    # the 302 length heteroplasmy and S2's filtered 9477 call are left out.
    variants = {(r["variant"], r["sample"]) for r in table["rows"]}
    assert ("m.302A>AC", "S3") not in variants
    assert ("m.9477G>A", "S2") not in variants
    assert ("m.9477G>A", "S3") in variants  # not called: the counts' level
    await user.should_see(marker="mt-count")

    # Cleared, every row is back. LOW hidden by default; greying as the rules say.
    with user.client:
        table["on_filter"]({"filters": {}})
    rows = {"rows": table["table"].rows}
    assert not [r for r in rows["rows"] if r["_tier"] == "LOW"]
    assert _row(rows, "m.4216T>C", "S1")["_muted"]
    assert _row(rows, "m.9477G>A", "S2")["_muted"]
    assert _row(rows, "m.12684G>A", "S3")["_muted"]
    child = _row(rows, "m.302A>AC", "S3")
    assert (child["level"], child["mother_level"]) == ("45.0%", "30.0%")
    assert not child["_muted"]

    built = len(tables)
    switch = user.find(marker="mt-show-low").elements.pop()
    with user.client:
        switch.set_value(True)
    table = await _latest(tables, "transmission", built)
    assert _row(table, "m.16129G>A", "S3")["_tier"] == "LOW"


async def test_uncertain_classes_greyed_on_the_family_tab(user, monkeypatch, data_dir):
    """ghfc-ngs#103: doubtful_call, sample_not_ok and mother_not_ok grey a row."""
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/MTQ")
    await user.should_see("Family: MTQ", retries=10)
    open_tab(user, "family-tabs", "MT")
    await user.should_see(marker="mt-member-MQ4", retries=50)
    await user.should_see("Low depth")
    table = await _latest(tables, "transmission")
    for sample in ("MQ3", "MQ4"):
        row = _row(table, "m.13708G>A", sample)
        assert row["transmission"] == "uncertain" and row["_muted"]
    labels = {b["label"] for b in _row(table, "m.13708G>A", "MQ4")["flags_badges"]}
    assert labels == {"sample not OK", "mother not OK"}


async def test_family_without_mito_has_the_tab_disabled(user, data_dir):
    await login(user, "reader")
    await user.open("/cohort/DEMO/family/1002")
    await user.should_see("Family: 1002", retries=10)
    assert _tab_disabled(user, "family-tabs", "MT")


async def test_cohort_mt_tab(user, monkeypatch, data_dir):
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO?tab=mt")
    await user.should_see(marker="cohort-mt-statuses", retries=50)
    await user.should_see("10 samples:")
    await user.should_see("1 Hypermutated")

    samples = await _latest(tables, "haplogroup")
    assert "n_low" not in samples["columns"]
    by_sample = {r["sample"]: r for r in samples["rows"]}
    assert by_sample["S5"]["_muted"] and by_sample["S5"]["status"] == "Hypermutated"
    assert by_sample["S2"]["haplogroup"] == "H1c3" and not by_sample["S2"]["_muted"]

    sites = await _latest(tables, "max_het_level")
    variants = {r["variant"] for r in sites["rows"]}
    # Opens on the heteroplasmic sites of the coding region.
    assert "m.263A>G" not in variants and "m.302A>AC" not in variants
    assert "m.4216T>C" in variants
    assert "m.16129G>A" not in variants and "low_ac" not in sites["columns"]
    assert _row(sites, "m.8860A>G")["_muted"]
    assert len((await _latest(tables, "numt_rho"))["rows"]) == 2

    built = len(tables)
    with user.client:
        user.find(marker="cohort-mt-region").elements.pop().set_value("")
        user.find(marker="cohort-mt-het-only").elements.pop().set_value(False)
    sites = await _latest(tables, "max_het_level", built)
    assert {"m.263A>G", "m.302A>AC"} <= {r["variant"] for r in sites["rows"]}

    built = len(tables)
    with user.client:
        user.find(marker="cohort-mt-show-low").elements.pop().set_value(True)
    sites = await _latest(tables, "max_het_level", built)
    assert "low_ac" in sites["columns"]
    assert "m.16129G>A" in {r["variant"] for r in sites["rows"]}

    built = len(tables)
    with user.client:
        user.find(marker="cohort-mt-hide-greyed").elements.pop().set_value(True)
    sites = await _latest(tables, "max_het_level", built)
    assert sites["rows"] and not [r for r in sites["rows"] if r["_muted"]]


async def test_cohort_without_mito_has_the_tab_disabled(user):
    await login(user, "reader")
    await user.open("/cohort/NOHEAD")
    await user.should_see(marker="cohort-tabs", retries=10)
    assert _tab_disabled(user, "cohort-tabs", "MT")


def _touch_crams(data_dir, *samples):
    for sid in samples:
        path = (
            datagen.sample_dir(data_dir, sid)
            / "sequences"
            / f"{sid}.GRCh38_GIABv3.cram"
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()


async def _open_review(user, tables, variant, sample):
    table = await _latest(tables, "transmission")
    with user.client:
        table["on_filter"]({"filters": {}})
    row = _row({"rows": table["table"].rows}, variant, sample)
    with user.client:
        table["on_row_action"]({"action": "review_mt", "row": row})
    await user.should_see(marker="mt-dialog", retries=20)
    return table


async def test_review_shows_the_mother_and_saves_a_validation(
    user, monkeypatch, data_dir
):
    _touch_crams(data_dir, "S1", "S2")
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001?tab=mt")
    await user.should_see(marker="mt-members", retries=50)
    await _open_review(user, tables, "m.4216T>C", "S3")
    await user.should_see("m.4216T>C · MT-ND1 — S3")
    await user.should_see(marker="mt-evidence")
    await user.should_see(marker="mt-igv")
    # The mother's reads are shown at first, the father's on demand.
    mother = user.find(marker="mt-igv-track-S2").elements.pop()
    father = user.find(marker="mt-igv-track-S1").elements.pop()
    assert mother.value is True and father.value is False
    # The step's class prefills the origin: de novo.
    assert user.find(marker="mt-origin").elements.pop().value == "de novo"
    assert user.find(marker="mt-heteroplasmy").elements.pop().value == "heteroplasmic"

    user.find(marker="mt-validation-save").click()
    await user.should_see("MT validation saved")
    rows = (data_dir / "validations" / "mito.tsv").read_text().splitlines()
    header, last = rows[0].split("\t"), rows[-1].split("\t")
    record = dict(zip(header, last))
    assert record["Variant"] == "chrM:4216:T:C" and record["Sample"] == "S3"
    assert (record["Inheritance"], record["Validation"]) == ("de novo", "present")
    assert (record["Heteroplasmy"], record["Level"]) == ("heteroplasmic", "6.0%")
    assert record["User"] == "curator" and record["MitoLabel"] == "mt_v1"
    await user.should_see(marker="mt-validation-history")
    await user.should_see(marker="mt-diagnostic-open")

    # Closed, the table shows the validation.
    built = len(tables)
    with user.client:
        user.find(marker="mt-dialog-close").click()
    table = await _latest(tables, "transmission", built)
    with user.client:
        table["on_filter"]({"filters": {}})
    row = _row({"rows": table["table"].rows}, "m.4216T>C", "S3")
    assert row["validation"] == "present"
    assert row["validation_badges"][0]["label"] == "present · de novo"


async def test_a_reader_reviews_without_a_form(user, monkeypatch, data_dir):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001?tab=mt")
    await user.should_see(marker="mt-members", retries=50)
    await _open_review(user, tables, "m.5460G>A", "S3")
    await user.should_see("Curators and administrators can record validations.")
    await user.should_not_see(marker="mt-validation-save")


async def test_a_link_opens_the_review(user, data_dir):
    await login(user, "curator")
    await user.open("/cohort/DEMO/family/1001?tab=mt&mtv=S3:5460:G:A")
    await user.should_see(marker="mt-dialog", retries=50)
    await user.should_see("m.5460G>A · MT-ND2 — S3")


async def test_cohort_lists_the_de_novo_heteroplasmies(user, monkeypatch, data_dir):
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO?tab=mt")
    await user.should_see(marker="cohort-mt-denovo", retries=50)
    table = await _latest(tables, "mother_level")
    assert {(r["FID"], r["sample"], r["variant"]) for r in table["rows"]} == {
        ("1001", "S3", "m.4216T>C"),
        ("1001", "S3", "m.5460G>A"),
    }
    row = _row(table, "m.4216T>C")
    assert row["_href"] == "/cohort/DEMO/family/1001?tab=mt&mtv=S3:4216:T:C"
    assert "father carrier" in {b["label"] for b in row["flags_badges"]}

    built = len(tables)
    with user.client:
        user.find(marker="cohort-mt-denovo-uncertain").elements.pop().set_value(True)
    table = await _latest(tables, "mother_level", built)
    uncertain = {
        (r["FID"], r["sample"])
        for r in table["rows"]
        if r["transmission"] == "uncertain"
    }
    assert ("MTQ", "MQ4") in uncertain and ("1001", "S3") in uncertain


def _mt_curation(data_dir):
    from genetics_viz.utils.tsv import append_tsv_row

    append_tsv_row(
        data_dir / "diagnostics" / "mito.tsv",
        ["FID", "Variant", "Gene", "Impact", "Sample", "User", "Diagnostic",
         "Comment", "Ignore", "Timestamp"],
        ["1001", "chrM:4216:T:C", "MT-ND1", "de novo", "S3", "curator",
         "likely pathogenic", "", "0", "2026-12-08T10:00:00"],
    )  # fmt: skip
    append_tsv_row(
        data_dir / "validations" / "mito.tsv",
        ["FID", "Variant", "Sample", "User", "Inheritance", "Validation",
         "Comment", "Ignore", "Timestamp", "Heteroplasmy", "Level", "MitoLabel"],
        ["1001", "chrM:4216:T:C", "S3", "curator", "de novo", "present", "",
         "0", "2026-12-08T10:00:00", "heteroplasmic", "6.0%", "mt_v1"],
    )  # fmt: skip


async def test_mt_curation_in_the_panel_and_the_pages(user, monkeypatch, data_dir):
    _mt_curation(data_dir)
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see("m.4216T>C · MT-ND1", retries=20)
    for path in ("/validation/all", "/diagnostic/all"):
        built = len(tables)
        await user.open(path)
        for _ in range(100):
            rows = [r for t in tables[built:] for r in t["rows"]]
            if rows:
                break
            await asyncio.sleep(0.05)
        assert any(
            r.get("Variant") == "chrM:4216:T:C" and r.get("Type") == "MT" for r in rows
        ), path


async def test_without_annotation_nothing_is_drawn(user, monkeypatch, data_dir):
    """The plain tables: no controls, no Evidence columns; the dialog still links."""
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001?tab=mt")
    await user.should_see(marker="mt-members", retries=50)
    await user.should_not_see(marker="mt-annotation")
    table = await _latest(tables, "transmission")
    assert not [r for r in table["rows"] if r["variant"] == "m.3243A>G"]
    await _open_review(user, tables, "m.5460G>A", "S3")
    await user.should_see("The step's tables carry no annotation")
    await user.should_see(marker="mt-link-gnomad")
    await user.should_not_see(marker="mt-link-clinvar")
