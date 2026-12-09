"""pywombat's ACMG evidence on a Wombat row (utils/acmg_auto.py)."""

import polars as pl

from genetics_viz.pages.cohort.components.wombat_rows import (
    table_columns,
    wombat_columns,
)
from genetics_viz.utils import acmg, acmg_auto
from genetics_viz.utils.wombat import aggregate_by_variant

RULESET = "acmg-svi-2024.1/pywombat-1.9.1"


def _row(**columns):
    return {"acmg_ruleset": RULESET, **columns}


def test_a_row_without_the_columns_has_no_evidence():
    computed = acmg_auto.read({"VEP_SYMBOL": "SHANK3"})
    assert not computed.available
    assert computed.criteria == [] and computed.hints == []
    assert acmg_auto.badges(computed) == []


def test_scored_criteria_are_computed_and_keep_their_strength():
    computed = acmg_auto.read(
        _row(
            acmg_criteria="PP3_Moderate;BP7",
            acmg_pp3_bp4="PP3_Moderate:REVEL=0.81",
            acmg_freq="rare",
        )
    )
    assert [str(a) for a in computed.criteria] == [
        "PP3_Moderate:computed",
        "BP7:computed",
    ]
    assert computed.points == 2 - 1
    assert computed.details == {"PP3": "REVEL = 0.81"}
    assert computed.hints == []


def test_candidates_are_hints_never_applied():
    computed = acmg_auto.read(
        _row(
            acmg_criteria="PVS1_candidate;de_novo",
            acmg_pvs1="PVS1_candidate:exon=2/8",
            acmg_freq="absent",
            acmg_denovo="de_novo",
            acmg_partners="chr7:1:A:G(trans);chr7:2:C:T(cis);chr7:3:G:A(unknown)",
        )
    )
    # Absent from gnomAD is PM2 at Supporting; the rest is for the curator
    assert [str(a) for a in computed.criteria] == ["PM2_Supporting:computed"]
    assert computed.points == 1
    # In the checklist's order
    assert [h.code for h in computed.hints] == ["PVS1", "PS2", "PM3"]
    assert "exon = 2/8" in computed.hint("PVS1").reason
    # A partner in cis is no reason to look at PM3
    pm3 = computed.hint("PM3").reason
    assert "chr7:1:A:G (trans)" in pm3 and "chr7:3:G:A (unknown)" in pm3
    assert "chr7:2:C:T" not in pm3
    assert [p.phase for p in computed.partners] == ["trans", "cis", "unknown"]
    assert computed.summary() == "PM2_Supporting; PVS1?; PS2?; PM3?"


def test_pm2_needs_a_variant_absent_with_enough_alleles_counted():
    for freq in ("absent_low_coverage", "rare", "BA1", ""):
        computed = acmg_auto.read(_row(acmg_freq=freq))
        assert "PM2" not in [a.code for a in computed.criteria], freq
        assert computed.hint("PM2") is None


def test_a_validated_de_novo_call_applies_ps2():
    row = _row(acmg_criteria="de_novo", acmg_denovo="de_novo", acmg_freq="rare")
    assert [h.code for h in acmg_auto.read(row).hints] == ["PS2"]
    row.update(Validation="present", ValidationInheritance="de novo")
    computed = acmg_auto.read(row)
    assert [str(a) for a in computed.criteria] == ["PS2:computed"]
    assert computed.hints == [] and computed.points == 4
    assert "validated" in computed.details["PS2"]


def test_only_a_standing_present_de_novo_validation_counts():
    for validation, inheritance in (
        ("present", "paternal"),
        ("present", ""),
        ("absent", ""),
        ("uncertain", ""),
        ("conflicting", ""),
    ):
        row = _row(
            acmg_criteria="de_novo",
            Validation=validation,
            ValidationInheritance=inheritance,
        )
        assert acmg_auto.read(row).criteria == [], (validation, inheritance)


def test_a_validated_de_novo_call_needs_no_pipeline_evidence():
    computed = acmg_auto.read(
        {"Validation": "in phase MNV", "ValidationInheritance": "de novo"}
    )
    assert computed.available and not computed.ruleset
    assert [a.code for a in computed.criteria] == ["PS2"]


def test_an_unknown_token_is_left_out():
    computed = acmg_auto.read(
        _row(acmg_criteria="PP3_Strong;XX9;ZZ1_candidate;PP3_Bogus")
    )
    assert [a.name for a in computed.criteria] == ["PP3_Strong"]
    assert computed.hints == []


def test_ba1_is_scored_and_makes_the_variant_benign():
    computed = acmg_auto.read(_row(acmg_criteria="BA1", acmg_freq="BA1"))
    assert [a.code for a in computed.criteria] == ["BA1"]
    assert acmg.classify(computed.criteria) == "benign"


def test_badges_tell_scored_from_hints():
    row = _row(
        acmg_criteria="PP3_Moderate;PVS1_candidate",
        acmg_pp3_bp4="PP3_Moderate:REVEL=0.81",
        acmg_pvs1="PVS1_candidate",
    )
    acmg_auto.add_acmg_badges(row)
    scored, hint = row["AcmgBadges"]
    assert scored["label"] == "PP3_Moderate" and "REVEL = 0.81" in scored["tooltip"]
    assert hint["label"] == "PVS1?" and "Not applied" in hint["tooltip"]
    assert scored["color"] != hint["color"]
    assert row["ACMG"] == "PP3_Moderate; PVS1?"
    # Sorted by scored points, then by hints
    assert row["_acmg_points"] == 21


def test_a_row_of_a_table_without_ruleset_sorts_last():
    row = {"acmg_criteria": None, "acmg_ruleset": None}
    acmg_auto.add_acmg_badges(row)
    assert row["AcmgBadges"] == [] and row["ACMG"] == ""
    assert row["_acmg_points"] is None


def test_the_columns_come_from_one_transcript():
    """PP3 on the MANE transcript and BP4 on another are not one variant's."""
    base = {"#CHROM": "chr1", "POS": 10, "REF": "A", "ALT": "T", "sample": "S3"}
    df = pl.DataFrame(
        [
            {
                **base,
                "VEP_Feature": "ENST2",
                "VEP_HGVSc": "ENST2:c.5A>T",
                "VEP_MANE_SELECT": None,
                "acmg_criteria": "BP4_Supporting",
                "acmg_points_auto": -1,
                "acmg_pvs1": None,
            },
            {
                **base,
                "VEP_Feature": "ENST1",
                "VEP_HGVSc": "ENST1:c.9A>T",
                "VEP_MANE_SELECT": "NM_1.1",
                "acmg_criteria": "PP3_Moderate",
                "acmg_points_auto": 2,
                "acmg_pvs1": None,
            },
        ]
    )
    out = aggregate_by_variant(df).to_dicts()
    assert len(out) == 1
    assert out[0]["acmg_criteria"] == "PP3_Moderate"
    assert out[0]["acmg_points_auto"] == "2"
    assert out[0]["acmg_pvs1"] is None
    # The other columns are still joined
    assert out[0]["VEP_Feature"] == "ENST2,ENST1"


def test_without_a_mane_transcript_the_first_row_is_taken():
    base = {"#CHROM": "chr1", "POS": 10, "REF": "A", "ALT": "T", "sample": "S3"}
    df = pl.DataFrame(
        [
            {**base, "VEP_Consequence": "missense_variant", "acmg_criteria": "BP7"},
            {**base, "VEP_Consequence": "intron_variant", "acmg_criteria": "BP4"},
        ]
    )
    assert aggregate_by_variant(df).to_dicts()[0]["acmg_criteria"] == "BP7"


def test_the_summary_column_is_there_only_with_the_evidence():
    plain = wombat_columns(["#CHROM", "POS", "REF", "ALT", "sample", "VEP_SYMBOL"])
    assert "ACMG" not in plain
    cols = wombat_columns(
        ["#CHROM", "POS", "REF", "ALT", "sample", "acmg_criteria", "acmg_ruleset"]
    )
    assert cols.index("ACMG") == cols.index("MOI") + 1
    definition = next(c for c in table_columns(cols) if c["id"] == "ACMG")
    assert definition["cellType"] == "badge_list"
    assert definition["badgesField"] == "AcmgBadges"
    assert definition["sortField"] == "_acmg_points"
