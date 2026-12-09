"""The mito step's annotation columns (utils/mito_annotation.py) and their use
in the MT rows: evidence fields, the listed test, the filters, the LOW exception."""

from types import SimpleNamespace

import datagen
import pytest

from genetics_viz.utils import mito
from genetics_viz.utils import mito_annotation as ma


@pytest.fixture
def demo(data_dir):
    datagen.add_mito(data_dir, annotation=True)
    return SimpleNamespace(
        path=data_dir / "cohorts" / "DEMO", name="DEMO", params_file=None
    )


@pytest.fixture
def family(data_dir, demo):
    return mito.load_family_mito(data_dir, "1001")


def _by(rows, variant, sample=None):
    return next(
        r
        for r in rows
        if r["variant"] == variant and (sample is None or r["sample"] == sample)
    )


def _variants(rows):
    return {r["variant"] for r in rows}


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def test_the_bundle_columns_are_read_by_name(family, demo):
    assert ma.has_annotation(family.transmission)
    assert not ma.has_hmtvar(family.transmission)
    row = next(r for r in family.transmission if r["pos"] == 3243)
    # Identifiers stay strings, '.' is null.
    assert row["clinvar_id"] == "900001" and row["codon_change"] is None
    sites = mito.load_cohort_mito(demo).sites
    assert ma.has_annotation(sites)


def test_without_the_bundle_nothing_changes(data_dir):
    datagen.add_mito(data_dir)
    family = mito.load_family_mito(data_dir, "1001")
    assert not ma.has_annotation(family.transmission)
    rows = mito.transmission_rows(family.transmission)
    assert "consequence" not in rows[0] and "_listed" not in rows[0]
    # The LOW-only allele stays hidden.
    assert "m.3243A>G" not in _variants(rows)
    # An evidence filter keeps nothing it cannot read.
    assert ma.EvidenceFilter().apply(rows) == rows
    assert ma.EvidenceFilter(listed=True).apply(rows) == []


def test_an_unknown_later_column_is_kept(tmp_path):
    path = tmp_path / "F.mt_v1.transmission.tsv"
    header = mito.TRANSMISSION_COLUMNS + ma.ANNOTATION_COLUMNS + ["hmtvar_score"]
    values = {c: "." for c in header}
    values.update(
        family_id="F", pos="5460", ref="G", alt="A", sample="C", tier="HET",
        level="0.2", consequence="missense_variant", apogee2_score="0.1",
        hmtvar_score="0.4",
    )  # fmt: skip
    path.write_text(
        "\t".join(header) + "\n" + "\t".join(values[c] for c in header) + "\n"
    )
    (row,) = mito.read_rows(path, "transmission")
    assert ma.has_hmtvar([row])
    (built,) = mito.transmission_rows([row])
    assert built["hmtvar"] == "0.4"
    assert ma.predictors_above(row) == ["HmtVar 0.4 ≥ 0.35"]
    assert "hmtvar" in [c["id"] for c in ma.evidence_columns(hmtvar=True)]
    assert "hmtvar" not in [c["id"] for c in ma.evidence_columns()]


# ---------------------------------------------------------------------------
# The listed test and the predictors
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "values, listed",
    [
        ({"mitomap_status": "Cfrm"}, True),
        ({"mitomap_status": "Reported ; Cfrm"}, True),
        ({"mitomap_status": "Reported"}, False),
        ({"clinvar_sig": "Pathogenic", "clinvar_stars": "2"}, True),
        ({"clinvar_sig": "Likely_pathogenic", "clinvar_stars": "3"}, True),
        ({"clinvar_sig": "Pathogenic/Likely_pathogenic", "clinvar_stars": "2"}, True),
        ({"clinvar_sig": "Pathogenic", "clinvar_stars": "1"}, False),
        ({"clinvar_sig": "Pathogenic", "clinvar_stars": None}, False),
        (
            {
                "clinvar_sig": "Conflicting_classifications_of_pathogenicity",
                "clinvar_stars": "2",
            },
            False,
        ),
        ({"clinvar_sig": "Benign", "clinvar_stars": "2"}, False),
        ({}, False),
    ],
)
def test_listed(values, listed):
    assert ma.is_listed({"consequence": None, **values}) is listed


def test_predictors_follow_the_cutoffs():
    missense = {"consequence": "missense_variant", "apogee2_score": "0.62"}
    assert ma.predictors_above(missense) == ["APOGEE 2 0.62 > 0.5"]
    assert ma.predictors_above(missense, {"apogee2": 0.7}) == []
    # APOGEE 2 counts for a missense only, an overlap pair included.
    assert ma.predictors_above({"consequence": "synonymous_variant",
                                "apogee2_score": "0.9"}) == []  # fmt: skip
    assert ma.predictors_above(
        {"consequence": "missense_variant,synonymous_variant", "apogee2_score": "0.9"}
    )
    # MitoTIP is strictly over 12.66, MLC at 0.75 or more.
    assert ma.predictors_above({"mitotip_score": "12.66"}) == []
    assert ma.predictors_above({"mitotip_score": "12.7"}) == ["MitoTIP 12.7 > 12.66"]
    assert ma.predictors_above({"mlc_score": "0.75"}) == ["MLC 0.75 ≥ 0.75"]


def test_the_links():
    links = ma.links(3243, "A", "G", {"clinvar_id": "900001"})
    assert [link["label"] for link in links] == ["MITOMAP", "ClinVar", "gnomAD"]
    assert links[0]["href"].endswith("search_allele?starting=3243&ending=3243")
    assert links[1]["href"] == "https://www.ncbi.nlm.nih.gov/clinvar/variation/900001/"
    assert links[2]["href"].startswith(
        "https://gnomad.broadinstitute.org/variant/M-3243-A-G"
    )
    two = ma.links(9477, "G", "A", {"clinvar_id": "1 ; 2"})
    assert [link["label"] for link in two] == [
        "MITOMAP",
        "ClinVar 1",
        "ClinVar 2",
        "gnomAD",
    ]
    assert [link["label"] for link in ma.links(1, "A", "G", {})] == [
        "MITOMAP",
        "gnomAD",
    ]


# ---------------------------------------------------------------------------
# Rows
# ---------------------------------------------------------------------------


def test_evidence_fields_on_the_rows(family):
    rows = mito.transmission_rows(family.transmission, show_low=True)
    tl1 = _by(rows, "m.3243A>G", "S3")
    assert tl1["_listed"] and tl1["clinvar"] == "Pathogenic ★★"
    assert tl1["mitomap_status"] == "Cfrm" and tl1["mitotip"] == "16.2 (Q1)"
    assert [b["label"] for b in tl1["links_badges"]] == ["MITOMAP", "ClinVar", "gnomAD"]
    nd2 = _by(rows, "m.5460G>A", "S3")
    assert nd2["consequence"] == "missense" and nd2["aa_change"] == "A331T"
    assert nd2["apogee2"] == "0.62 (VUS+)" and not nd2["_listed"]
    co3 = _by(rows, "m.9477G>A", "S3")
    assert co3["mitomap_status"] == "Reported ; Reported"
    assert co3["clinvar"] == "Likely pathogenic ★" and not co3["_listed"]
    # A variant with no evidence row is not in gnomAD: rare.
    assert _by(rows, "m.302A>AC", "S3")["_gnomad_af"] is None


def test_a_listed_allele_is_shown_at_the_low_tier(family):
    rows = mito.transmission_rows(family.transmission)
    assert "m.16129G>A" not in _variants(rows)
    tl1 = _by(rows, "m.3243A>G", "S3")
    assert (
        tl1["_tier"] == "LOW" and "Shown though LOW" in tl1["tier_badges"][0]["tooltip"]
    )
    # The mother's row of the allele comes with it.
    assert _by(rows, "m.3243A>G", "S2")["_tier"] == "not_called"
    # With the toggle on, no special tooltip.
    shown = mito.transmission_rows(family.transmission, show_low=True)
    assert "Shown though" not in _by(shown, "m.3243A>G", "S3")["tier_badges"][0].get(
        "tooltip", ""
    )


def test_sites_listed_at_low_and_filters(demo):
    sites = mito.load_cohort_mito(demo).sites
    rows = mito.site_rows(sites, heteroplasmic_only=True)
    assert "m.3243A>G" in _variants(rows) and "m.16129G>A" not in _variants(rows)

    every = mito.site_rows(sites)
    listed = ma.EvidenceFilter(listed=True).apply(every)
    assert _variants(listed) == {"m.3243A>G"}
    rare = ma.EvidenceFilter(rare=True).apply(every)
    assert "m.4216T>C" not in _variants(rare) and "m.5460G>A" in _variants(rare)
    # A site the bundle has no value for (absent from gnomAD) is rare.
    assert "m.13708G>A" in _variants(rare)
    looser = ma.EvidenceFilter(rare=True)
    looser.cutoffs["max_gnomad_af"] = 0.1
    assert "m.4216T>C" in _variants(looser.apply(every))
    predicted = ma.EvidenceFilter(predicted=True).apply(every)
    assert _variants(predicted) == {"m.3243A>G", "m.5460G>A"}
    both = ma.EvidenceFilter(rare=True, predicted=True, listed=True).apply(every)
    assert _variants(both) == {"m.3243A>G"}


def test_cohort_de_novo_keeps_a_listed_low_call(data_dir, demo):
    cohort = SimpleNamespace(**vars(demo), families={"1001": None, "MTQ": None})
    transmission = mito.load_cohort_transmission(data_dir, cohort)
    rows = mito.cohort_denovo_rows(transmission, None, "DEMO", include_uncertain=True)
    assert "m.3243A>G" in _variants(rows) and "m.16129G>A" not in _variants(rows)


def test_summary_for_the_dialog(family):
    raw = next(r for r in family.transmission if r["pos"] == 3243)
    pairs = dict(ma.summary(raw))
    assert pairs["MITOMAP"] == "Cfrm · Invented disease A"
    assert pairs["Listed (MITOMAP Cfrm or ClinVar P/LP ≥ 2★)"] == "yes"
    assert pairs["Predictors past their cut-off"] == (
        "MitoTIP 16.2 > 12.66, MLC 0.9 ≥ 0.75"
    )
    assert ma.summary({"pos": 1}) == []
