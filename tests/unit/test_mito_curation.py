"""MT validations and diagnostics, the family table's header filters and the
cohort's de novo heteroplasmies."""

from types import SimpleNamespace

import datagen
import pytest

from genetics_viz.utils import mito
from genetics_viz.utils import mito_curation as mc
from genetics_viz.utils.tsv import append_tsv_row


@pytest.fixture
def family(data_dir):
    datagen.add_mito(data_dir)
    return mito.load_family_mito(data_dir, "1001")


@pytest.fixture
def curator(monkeypatch):
    monkeypatch.setattr(mc, "can_write", lambda: True)


def _save(data_dir, **kw):
    args = dict(family_id="1001", sample="S3", pos=4216, ref="T", alt="C",
                user="ana", validation="present")  # fmt: skip
    args.update(kw)
    mc.save_mt_validation(data_dir, **args)


def test_keys_and_links():
    assert mc.mt_key(3243, "A", "G") == "chrM:3243:A:G"
    assert mc.parse_mt_key("chrM:3243:A:G") == (3243, "A", "G")
    assert mc.parse_mt_key("chr1:3243:A:G") is None
    assert mc.mt_name("chrM:302:A:AC") == "m.302A>AC"
    assert mc.parse_review_link("S3:4216:T:C") == ("S3", 4216, "T", "C")
    assert mc.parse_review_link("AU-X:1:4216:T:C") == ("AU-X:1", 4216, "T", "C")
    assert mc.parse_review_link("S3:x:T:C") is None
    assert mc.review_link_for_key("S3", "chrM:4216:T:C") == "S3:4216:T:C"


def test_save_and_read(data_dir, curator):
    _save(data_dir, origin="de novo", heteroplasmy="heteroplasmic", level="6.0%",
          label="mt_v1", comment="seen  in\tIGV")  # fmt: skip
    _save(data_dir, validation="absent", user="bo")
    rows = mc.read_mt_validations(data_dir, "1001", "chrM:4216:T:C")
    assert [r["Validation"] for r in rows] == ["present", "absent"]
    assert rows[0]["Inheritance"] == "de novo" and rows[0]["Comment"] == "seen in IGV"
    assert mc.standing(rows)[("S3", "chrM:4216:T:C")]["Validation"] == "absent"
    by_family = mc.standing_by_family(mc.read_mt_validations(data_dir))
    assert by_family[("1001", "S3", "chrM:4216:T:C")]["User"] == "bo"


def test_the_validation_file_reads_as_any_kind(data_dir, curator):
    from genetics_viz.components.validation_loader import load_validation_map

    _save(data_dir, origin="maternal")
    found = load_validation_map(mc.validation_file(data_dir), "1001")
    assert ("chrM:4216:T:C", "S3") in found


@pytest.mark.parametrize(
    "bad",
    [{"validation": "maybe"}, {"origin": "paternal"}, {"heteroplasmy": "mixed"},
     {"user": ""}, {"ref": ""}],
)  # fmt: skip
def test_unknown_values_are_refused(data_dir, curator, bad):
    with pytest.raises(ValueError):
        _save(data_dir, **bad)


def test_viewers_cannot_save(data_dir, monkeypatch):
    monkeypatch.setattr(mc, "can_write", lambda: False)
    with pytest.raises(PermissionError):
        _save(data_dir)
    assert not mc.validation_file(data_dir).exists()


def test_diagnostics_settle_per_sample(data_dir):
    path = mc.diagnostic_file(data_dir)
    header = ["FID", "Variant", "Gene", "Impact", "Sample", "User", "Diagnostic",
              "Comment", "Ignore", "Timestamp"]  # fmt: skip
    for user, verdict, ignore in (("ana", "pathogenic", "0"),
                                  ("bo", "uncertain", "0"),
                                  ("cy", "benign", "1")):  # fmt: skip
        append_tsv_row(path, header, ["1001", "chrM:4216:T:C", "MT-ND1", "de novo",
                                      "S3", user, verdict, "", ignore, "t"])  # fmt: skip
    verdicts = mc.standing_diagnostics(data_dir, "1001")
    assert verdicts[("1001", "S3", "chrM:4216:T:C")] == "conflicting"
    assert mc.describe({"Variant": "chrM:4216:T:C", "Gene": "MT-ND1"}) == (
        "m.4216T>C · MT-ND1"
    )


def test_registered_as_a_kind(data_dir):
    from genetics_viz.utils.diagnostic_files import DIAGNOSTIC_TYPES
    from genetics_viz.utils.validation_files import VALIDATION_TYPES

    assert "MT" in VALIDATION_TYPES and "MT" in DIAGNOSTIC_TYPES
    assert mc.validation_file(data_dir).name == "mito.tsv"


# ---------------------------------------------------------------------------
# The family table's header filters
# ---------------------------------------------------------------------------


def test_default_filters_keep_coding_pass_and_not_called(family):
    rows = mito.transmission_rows(family.transmission)
    kept = mito.apply_filters(rows, mito.DEFAULT_FAMILY_FILTERS)
    assert kept and all(r["region"] == "coding" for r in kept)
    assert {r["gatk_filter"] for r in kept} <= {"PASS", mito.NOT_CALLED}
    variants = {(r["variant"], r["sample"]) for r in kept}
    assert ("m.302A>AC", "S3") not in variants  # control region
    assert ("m.9477G>A", "S2") not in variants  # strand_bias
    assert ("m.9477G>A", "S3") in variants  # the counts' level
    assert mito.apply_filters(rows, {}) == rows


def test_category_filters(family):
    rows = mito.transmission_rows(family.transmission)
    assert "father carrier" in mito.filter_options(rows, "flags")
    assert mito.filter_options(rows, "flags")[-1] == mito.NONE_VALUE
    carriers = mito.apply_filters(rows, {"flags": ["father carrier"]})
    assert [(r["variant"], r["sample"]) for r in carriers] == [("m.4216T>C", "S3")]
    de_novo = mito.apply_filters(rows, {"transmission": ["de novo"]})
    assert {r["sample"] for r in de_novo} == {"S3"}
    assert mito.apply_filters(rows, {"gene": "nd2"}) and all(
        r["gene"] == "MT-ND2" for r in mito.apply_filters(rows, {"gene": "nd2"})
    )
    unvalidated = mito.apply_filters(rows, {"validation": [mito.NONE_VALUE]})
    assert len(unvalidated) == len(rows)


def test_rows_carry_the_curation(family):
    key = ("S3", "chrM:4216:T:C")
    rows = mito.transmission_rows(
        family.transmission,
        validations={key: {"Validation": "present", "Inheritance": "de novo"}},
        diagnostics={key: "likely pathogenic"},
    )
    row = next(r for r in rows if (r["sample"], r["_mt_key"]) == key)
    assert row["validation_badges"][0]["label"] == "present · de novo"
    assert row["diagnostic_badges"][0]["label"] == "LP"


# ---------------------------------------------------------------------------
# The cohort's de novo heteroplasmies
# ---------------------------------------------------------------------------


@pytest.fixture
def transmission(data_dir):
    datagen.add_mito(data_dir)
    cohort = SimpleNamespace(
        path=data_dir / "cohorts" / "DEMO",
        name="DEMO",
        params_file=None,
        families={"1001": None, "1002": None, "MTQ": None},
    )
    return mito.load_cohort_transmission(data_dir, cohort)


def test_cohort_de_novo_rows(transmission):
    rows = mito.cohort_denovo_rows(transmission, None, "DEMO")
    assert [(r["FID"], r["sample"], r["variant"]) for r in rows] == [
        ("1001", "S3", "m.4216T>C"),
        ("1001", "S3", "m.5460G>A"),
    ]
    assert rows[0]["key"].startswith("1001|S3|")
    # The individuals filter, and the uncertain classes behind their switch.
    assert mito.cohort_denovo_rows(transmission, {("1002", "S4")}, "DEMO") == []
    uncertain = mito.cohort_denovo_rows(
        transmission, None, "DEMO", include_uncertain=True
    )
    assert {r["FID"] for r in uncertain} == {"1001", "MTQ"}
    assert all(r["_muted"] for r in uncertain if r["transmission"] == "uncertain")
    # LOW only with the toggle (16129 in S3 is a LOW uncertain call).
    with_low = mito.cohort_denovo_rows(
        transmission, None, "DEMO", show_low=True, include_uncertain=True
    )
    assert len(with_low) > len(uncertain)


def test_cohort_rows_carry_the_curation(transmission):
    key = ("1001", "S3", "chrM:5460:G:A")
    rows = mito.cohort_denovo_rows(
        transmission, None, "DEMO",
        validations={key: {"Validation": "absent"}}, diagnostics={key: "benign"},
    )  # fmt: skip
    row = next(r for r in rows if r["variant"] == "m.5460G>A")
    assert row["validation"] == "absent" and row["diagnostic"] == "benign"


def _write_diagnostic(data_dir, verdict="likely pathogenic"):
    header = ["FID", "Variant", "Gene", "Impact", "Sample", "User", "Diagnostic",
              "Comment", "Ignore", "Timestamp"]  # fmt: skip
    append_tsv_row(
        mc.diagnostic_file(data_dir), header,
        ["1001", "chrM:4216:T:C", "MT-ND1", "de novo", "S3", "ana", verdict, "",
         "0", "2026-12-08T10:00:00"],
    )  # fmt: skip


def test_report_words_an_mt_diagnostic(data_dir, curator):
    from genetics_viz.models import DataStore
    from genetics_viz.utils.family_report import build_family_report

    datagen.add_mito(data_dir)
    _write_diagnostic(data_dir)
    _save(data_dir, origin="de novo")
    store = DataStore(data_dir)
    store.load()
    cohort = store.cohorts["DEMO"]
    report = build_family_report(
        data_dir, "1001", cohort.families["1001"], cohort, "curator"
    )
    section = next(s for s in report.sections if s.key == "diagnostics")
    text = repr(section.rows)
    assert "mtDNA m.4216T>C · MT-ND1" in text
