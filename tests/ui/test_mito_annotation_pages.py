"""The MT tabs with the annotation bundle's columns (ghfc-ngs#117): the
Evidence group, the evidence filters and cut-offs, the LOW exception, the
dialog's evidence and links. Without the columns nothing of it is drawn."""

import datagen
import pytest
from test_mito_pages import _latest, _open_review, _row
from ui_helpers import capture_tables, login, open_tab


@pytest.fixture
def data_dir(tmp_path):
    data = datagen.build_data_dir(tmp_path)
    datagen.add_mito(data, annotation=True)
    return data


def _set(user, marker, value):
    with user.client:
        user.find(marker=marker).elements.pop().set_value(value)


async def test_family_tab_evidence(user, monkeypatch, data_dir):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see("Family: 1001", retries=10)
    open_tab(user, "family-tabs", "MT")
    await user.should_see(marker="mt-annotation", retries=50)
    await user.should_see(marker="mt-annotation-cutoff-mitotip")
    # No HmtVar column in this bundle: no HmtVar cut-off.
    await user.should_not_see(marker="mt-annotation-cutoff-hmtvar")

    table = await _latest(tables, "transmission")
    assert "consequence" not in table["columns"]
    # The listed LOW call is shown with the LOW toggle off; the other is not.
    variants = {(r["variant"], r["sample"]) for r in table["rows"]}
    assert ("m.3243A>G", "S3") in variants
    assert not [r for r in table["rows"] if r["variant"] == "m.16129G>A"]

    built = len(tables)
    _set(user, "mt-annotation-show", True)
    table = await _latest(tables, "consequence", built)
    assert {"gnomad_hom", "clinvar", "mitotip", "mlc", "links"} <= set(table["columns"])
    assert table["columns"][-1] == "links"

    built = len(tables)
    _set(user, "mt-annotation-listed", True)
    table = await _latest(tables, "consequence", built)
    assert {r["variant"] for r in table["rows"]} == {"m.3243A>G"}
    await user.should_see("evidence filters on")

    built = len(tables)
    _set(user, "mt-annotation-listed", False)
    _set(user, "mt-annotation-predicted", True)
    table = await _latest(tables, "consequence", built)
    assert {r["variant"] for r in table["rows"]} == {"m.3243A>G", "m.5460G>A"}

    # A stricter APOGEE 2 cut-off drops the missense.
    built = len(tables)
    _set(user, "mt-annotation-cutoff-apogee2", 0.7)
    table = await _latest(tables, "consequence", built)
    assert {r["variant"] for r in table["rows"]} == {"m.3243A>G"}


async def test_review_shows_the_evidence_and_links(user, monkeypatch, data_dir):
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001?tab=mt")
    await user.should_see(marker="mt-members", retries=50)
    await _open_review(user, tables, "m.3243A>G", "S3")
    await user.should_see(marker="mt-annotation-card")
    await user.should_see("Cfrm · Invented disease A")
    await user.should_see("MitoTIP 16.2 > 12.66, MLC 0.9 ≥ 0.75")
    link = user.find(marker="mt-link-clinvar").elements.pop()
    assert (
        link.props["href"] == "https://www.ncbi.nlm.nih.gov/clinvar/variation/900001/"
    )
    await user.should_see(marker="mt-link-mitomap")
    await user.should_see(marker="mt-link-gnomad")
    table = await _latest(tables, "transmission")
    assert _row({"rows": table["table"].rows}, "m.3243A>G", "S3")["_listed"]


async def test_cohort_tab_evidence(user, monkeypatch, data_dir):
    await login(user, "reader")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO?tab=mt")
    await user.should_see(marker="cohort-mt-annotation", retries=50)
    sites = await _latest(tables, "max_het_level")
    variants = {r["variant"] for r in sites["rows"]}
    # Heteroplasmic sites of the coding region; the listed LOW-only site too.
    assert "m.3243A>G" in variants and "m.16129G>A" not in variants
    assert "consequence" not in sites["columns"]

    built = len(tables)
    _set(user, "cohort-mt-annotation-show", True)
    sites = await _latest(tables, "max_het_level", built)
    assert "clinvar" in sites["columns"]

    built = len(tables)
    _set(user, "cohort-mt-annotation-rare", True)
    sites = await _latest(tables, "max_het_level", built)
    rare = {r["variant"] for r in sites["rows"]}
    assert "m.4216T>C" not in rare and "m.5460G>A" in rare

    built = len(tables)
    _set(user, "cohort-mt-annotation-cutoff-max_gnomad_af", 0.1)
    sites = await _latest(tables, "max_het_level", built)
    assert "m.4216T>C" in {r["variant"] for r in sites["rows"]}
