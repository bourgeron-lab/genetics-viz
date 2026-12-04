"""The ghfc-ngs freq step's reader (utils/freq.py), on the freq_tables fixture.

The expected values follow from the fixture's design (``fixtures/freq/build.py``):
18 genomes (9 XY), 12 founders, everyone callable everywhere but S4 (AFR, a
founder) around chr2:2000.
"""

import json
import math
import os
from pathlib import Path

import numpy as np
import pytest

import datagen
from genetics_viz.utils import freq


@pytest.fixture
def cohort_dir(tmp_path: Path) -> Path:
    cohort = tmp_path / "cohorts" / "DEMO"
    cohort.mkdir(parents=True)
    return cohort


@pytest.fixture
def version(tmp_path: Path, cohort_dir: Path) -> freq.FreqVersion:
    datagen.add_freq(tmp_path)
    v = freq.find_freq_version(cohort_dir)
    assert v is not None
    return v


# ---------------------------------------------------------------------------
# Which version
# ---------------------------------------------------------------------------


def test_no_freq_directory(cohort_dir: Path) -> None:
    assert freq.find_freq_labels(cohort_dir) == []
    assert freq.find_freq_version(cohort_dir) is None


def test_current_names_the_version(version: freq.FreqVersion) -> None:
    assert (version.label, version.version, version.path.name) == ("freq_v1", 2, "v2")
    assert version.supported
    assert version.summary() == "freq_v1 v2: 7 families, 18 genomes (12 founders)"
    assert {"1001", "1002", "AU-X-1"} <= version.families


def test_current_followed_even_to_an_older_version(
    tmp_path: Path, cohort_dir: Path
) -> None:
    datagen.add_freq(tmp_path, current="v1")
    assert freq.find_freq_version(cohort_dir).version == 1


def test_without_current_the_highest_complete_version(
    tmp_path: Path, cohort_dir: Path
) -> None:
    # v3 has no freq.json (a killed run's copy): not a version
    datagen.add_freq(tmp_path, current=None)
    assert freq.find_freq_version(cohort_dir).version == 2


def test_current_naming_an_incomplete_version_falls_back(
    tmp_path: Path, cohort_dir: Path
) -> None:
    datagen.add_freq(tmp_path, current="v3")
    assert freq.find_freq_version(cohort_dir).version == 2


def test_a_new_current_is_read_again(tmp_path: Path, cohort_dir: Path) -> None:
    label_dir = datagen.add_freq(tmp_path)
    assert freq.find_freq_version(cohort_dir).version == 2
    (label_dir / "current").write_text("v1\n")
    os.utime(label_dir / "current", (1, 1))
    assert freq.find_freq_version(cohort_dir).version == 1


def test_label_choice(tmp_path: Path, cohort_dir: Path) -> None:
    datagen.add_freq(tmp_path)
    other = cohort_dir / "freq" / "older"
    (other / "v1").mkdir(parents=True)
    (other / "v1" / "freq.json").write_text(json.dumps({"format": 2, "version": 1}))
    (other / "current").write_text("v1\n")
    past = 1_000_000_000
    os.utime(other / "current", (past, past))
    os.utime(other / "v1" / "freq.json", (past, past))
    assert freq.find_freq_labels(cohort_dir) == ["freq_v1", "older"]
    assert freq.find_freq_version(cohort_dir).label == "freq_v1"
    assert freq.find_freq_version(cohort_dir, "older").label == "older"
    # A label with no output yet: the newest one
    assert freq.find_freq_version(cohort_dir, "freq_v9").label == "freq_v1"


def test_cohort_params_label(tmp_path: Path, cohort_dir: Path) -> None:
    from types import SimpleNamespace

    datagen.add_freq(tmp_path)
    params = cohort_dir / "DEMO.params.yml"
    params.write_text("freq_label: freq_v1\n")
    cohort = SimpleNamespace(path=cohort_dir, params_file=params)
    assert freq.cohort_freq_version(cohort).label == "freq_v1"
    assert freq.cohort_freq_version(None) is None


def test_another_format_is_not_supported(tmp_path: Path, cohort_dir: Path) -> None:
    label_dir = datagen.add_freq(tmp_path)
    info_path = label_dir / "v2" / "freq.json"
    info_path.write_text(json.dumps({**json.loads(info_path.read_text()), "format": 1}))
    v = freq.find_freq_version(cohort_dir)
    assert v is not None and not v.supported


# ---------------------------------------------------------------------------
# AN arrays
# ---------------------------------------------------------------------------


def test_an_at_positions(version: freq.FreqVersion) -> None:
    # S4 has a gap at chr2:1501-2500 (1-based)
    an = freq.an_at(version, "chr2", [1500, 1501, 2000, 2500, 2501])
    assert an.tolist() == [36, 34, 34, 34, 36]
    assert freq.an_at(version, "chr2", [2000], founders=True).tolist() == [22]
    assert freq.an_at(version, "chr2", [2000], stratum="anc_afr").tolist() == [0]
    assert freq.an_at(version, "chr2", [1000], stratum="anc_afr").tolist() == [2]


def test_an_on_chrx_follows_ploidy(version: freq.FreqVersion) -> None:
    # 9 XY (1 allele outside the PARs, 2 inside) and 9 XX
    assert freq.an_at(version, "chrX", [70_000_000, 100_000]).tolist() == [27, 36]


def test_an_across_frames(version: freq.FreqVersion) -> None:
    an = freq.an_at(version, "chr7", [1, 999_999, 1_000_000, 1_000_001, 32_100_000])
    assert an.tolist() == [36] * 5


def test_an_of_an_empty_set_reads_zeros(version: freq.FreqVersion) -> None:
    # anc_maghreb has one member, S6, a child: its founders' set is empty
    assert (
        version.path / "an" / "chr1.anc_maghreb.founders.u16.zst"
    ).stat().st_size == 0
    an = freq.an_at(version, "chr1", [10, 4000], founders=True, stratum="anc_maghreb")
    assert an.tolist() == [0, 0]
    assert freq.an_at(version, "chr1", [10], stratum="anc_maghreb").tolist() == [2]


def test_an_past_the_chromosome_or_not_counted(version: freq.FreqVersion) -> None:
    assert freq.an_at(version, "chr1", [5000, 2_000_000]).tolist() == [36, 0]
    assert freq.an_at(version, "chrY", [100]) is None
    assert freq.an_at(version, "chr1", [100], stratum="anc_nowhere") is None


# ---------------------------------------------------------------------------
# Wombat rows
# ---------------------------------------------------------------------------


def test_lookup_a_site(version: freq.FreqVersion) -> None:
    got = freq.lookup_variants(version, ["chr7:32100000:A:G"])["chr7:32100000:A:G"]
    assert set(got) == set(freq.FREQ_COLUMNS)
    assert (got["freq_ac"], got["freq_an"], got["freq_n_families"]) == (7, 36, 2)
    assert (got["freq_f_ac"], got["freq_f_an"]) == (4, 24)
    assert got["freq_af"] == round(7 / 36, 6)
    assert (got["freq_grpmax"], got["freq_grpmax_af"]) == ("AMR", round(5 / 6, 6))
    assert got["freq_plat_skew"] == "NovaSeq 6000"


def test_lookup_a_variant_the_cohort_has_no_alt_at(version: freq.FreqVersion) -> None:
    # Private to 1001's Wombat table, in no rare split: AN from the arrays
    got = freq.lookup_variants(version, ["chr2:2000:G:T"])["chr2:2000:G:T"]
    assert (got["freq_ac"], got["freq_an"], got["freq_af"], got["freq_n_families"]) == (
        0,
        34,
        0.0,
        0,
    )
    assert (got["freq_f_ac"], got["freq_f_an"]) == (0, 22)
    assert (got["freq_grpmax"], got["freq_grpmax_af"], got["freq_plat_skew"]) == (
        None,
        0.0,
        None,
    )


def test_lookup_another_allele_at_a_site_is_not_the_site(
    version: freq.FreqVersion,
) -> None:
    got = freq.lookup_variants(version, ["chr7:32100000:A:T"])["chr7:32100000:A:T"]
    assert (got["freq_ac"], got["freq_an"]) == (0, 36)


def test_lookup_an_indel_and_chrx(version: freq.FreqVersion) -> None:
    got = freq.lookup_variants(version, ["chr1:2000:AT:A", "chrX:70000000:T:C"])
    assert (got["chr1:2000:AT:A"]["freq_ac"], got["chr1:2000:AT:A"]["freq_an"]) == (
        2,
        36,
    )
    x = got["chrX:70000000:T:C"]
    assert (x["freq_ac"], x["freq_an"], x["freq_n_families"]) == (3, 27, 2)


def test_lookup_uncounted_or_unparsable(version: freq.FreqVersion) -> None:
    got = freq.lookup_variants(version, ["chrY:100:A:C", "chrM:5:A:G", "nonsense"])
    assert got["chrY:100:A:C"] == dict.fromkeys(freq.FREQ_COLUMNS)
    assert got["chrM:5:A:G"]["freq_an"] is None
    assert "nonsense" not in got


def test_lookup_every_wombat_variant(version: freq.FreqVersion) -> None:
    variants = [f"{r[0]}:{r[1]}:{r[2]}:{r[3]}" for r in datagen.WOMBAT_ROWS]
    got = freq.lookup_variants(version, variants)
    assert set(got) == set(variants)
    assert got["chr22:50674000:G:A"]["freq_ac"] == 1
    assert got["chr1:1000:A:C"]["freq_grpmax"] == "EUR"  # FX03's CSA is anc_other


# ---------------------------------------------------------------------------
# Platform skew
# ---------------------------------------------------------------------------


def test_fisher_greater_matches_the_hypergeometric() -> None:
    # 7 ALT alleles, all among the group's 12 of 34
    want = math.comb(7, 7) * math.comb(27, 5) / math.comb(34, 12)
    assert freq.fisher_greater(7, 12, 7, 34) == pytest.approx(want)
    assert freq.fisher_greater(0, 12, 7, 34) == pytest.approx(1.0)
    assert freq.fisher_greater(1, 0, 1, 10) == 1.0


def test_platform_skew_rules() -> None:
    counts = {"plat_a": (7, 12), "plat_b": (0, 12), "plat_c": (0, 10)}
    skew = freq.platform_skew(counts)
    assert skew is not None and skew.stratum == "plat_a"
    assert skew.other_af == 0.0 and skew.p < 0.001
    # Too few ALT alleles
    assert freq.platform_skew({"plat_a": (2, 4), "plat_b": (0, 400)}) is None
    # AF not 10 times the others'
    assert freq.platform_skew({"plat_a": (40, 400), "plat_b": (50, 2000)}) is None
    assert (
        freq.platform_skew({"plat_a": (40, 400), "plat_b": (2, 2000)}).stratum
        == "plat_a"
    )
    # Not significant
    assert freq.platform_skew({"plat_a": (3, 6), "plat_b": (0, 6)}) is None
    # Nobody else labelled
    assert freq.platform_skew({"plat_a": (30, 60)}) is None
    assert (
        freq.platform_skew({"plat_a": (3, 6), "plat_b": (0, 6)}, {"max_p": 0.5})
        is not None
    )


# ---------------------------------------------------------------------------
# One variant's breakdown
# ---------------------------------------------------------------------------


def test_breakdown_of_a_site(version: freq.FreqVersion) -> None:
    b = freq.variant_breakdown(version, "chr7", 32100000, "A", "G")
    assert b.found
    by_key = {r.key: r for r in b.rows}
    assert list(by_key) == ["total", *version.strata]
    total = by_key["total"]
    assert (
        total.samples,
        total.founders,
        total.all.ac,
        total.all.an,
        total.fnd.ac,
    ) == (18, 12, 7, 36, 4)
    amr = by_key["anc_amr"]
    assert (amr.label, amr.partition, amr.all.ac, amr.all.an, amr.all.n_hom) == (
        "Admixed American",
        "ancestry",
        5,
        6,
        2,
    )
    assert by_key["plat_novaseq_6000"].partition == "platform"
    assert b.skew.stratum == "plat_novaseq_6000"
    assert "NovaSeq 6000" in b.skew.describe()
    # Founders only: 4 of 8 against 0 of 18, p above 0.001
    assert b.founder_skew is None


def test_breakdown_without_a_site(version: freq.FreqVersion) -> None:
    b = freq.variant_breakdown(version, "chr2", 2000, "G", "T")
    assert not b.found and b.skew is None
    by_key = {r.key: r for r in b.rows}
    assert (by_key["total"].all.ac, by_key["total"].all.an, by_key["total"].fnd.an) == (
        0,
        34,
        22,
    )
    assert (by_key["anc_afr"].all.an, by_key["anc_afr"].all.af) == (0, None)
    assert by_key["anc_eur"].all.an == 20
    # The empty founders' set of anc_maghreb
    assert (by_key["anc_maghreb"].fnd.an, by_key["anc_maghreb"].fnd.af) == (0, None)


def test_breakdown_not_counted(version: freq.FreqVersion) -> None:
    assert freq.variant_breakdown(version, "chrY", 100, "A", "C") is None


def test_frames_are_cached(version: freq.FreqVersion) -> None:
    freq.an_at(version, "chr7", [5])
    before = freq._frame.cache_info().hits
    freq.an_at(version, "chr7", [6])
    assert freq._frame.cache_info().hits == before + 1
    assert isinstance(freq.an_at(version, "chr7", [6]), np.ndarray)


def test_presets_with_freq() -> None:
    presets = [
        {
            "name": "Standard View",
            "columns": ["Variant", "cohort_freq", "seen_families"],
        }
    ]
    got = freq.presets_with_freq(presets)
    assert got[0]["columns"] == [
        "Variant", "freq_f_af", "freq_n_families", "freq_grpmax_af", "seen_families",
    ]  # fmt: skip
    assert presets[0]["columns"] == ["Variant", "cohort_freq", "seen_families"]


def test_config_covers_the_fixture(version: freq.FreqVersion) -> None:
    import re

    from genetics_viz.utils.column_names import COLUMN_NAMES

    assert set(version.strata) <= set(freq.STRATUM_LABELS)
    assert all(re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in freq.COLORS.values())
    replaced = {c for cols in freq.PRESET_REPLACES.values() for c in cols}
    assert replaced <= set(freq.FREQ_COLUMNS)
    assert set(freq.FREQ_COLUMNS) <= set(COLUMN_NAMES)
    assert set(freq.GRPMAX_STRATA) == set(version.info["grpmax_strata"])


def test_add_freq_columns(version: freq.FreqVersion) -> None:
    rows = [
        {"Variant": "chr7:32100000:A:G"},
        {"Variant": None},
        {"Variant": "chrY:5:A:C"},
    ]
    assert freq.add_freq_columns(version, rows)
    assert rows[0]["freq_ac"] == 7
    assert rows[1] == {"Variant": None, **dict.fromkeys(freq.FREQ_COLUMNS)}
    assert rows[2]["freq_an"] is None
    untouched = [{"Variant": "chr7:32100000:A:G"}]
    assert not freq.add_freq_columns(None, untouched)
    assert untouched == [{"Variant": "chr7:32100000:A:G"}]


def test_freq_rows_per_cohort(tmp_path: Path, cohort_dir: Path) -> None:
    from types import SimpleNamespace

    from genetics_viz.utils.gene_rows import DirInfo, freq_rows

    datagen.add_freq(tmp_path)
    other = tmp_path / "cohorts" / "OTHER"
    other.mkdir()
    store = SimpleNamespace(
        cohorts={
            "DEMO": SimpleNamespace(path=cohort_dir, params_file=None),
            "OTHER": SimpleNamespace(path=other, params_file=None),
        }
    )
    dirs = {str(tmp_path): DirInfo(str(tmp_path), "0", "synthetic")}
    rows = freq_rows(dirs, {str(tmp_path): store}, "chr2", 2000, "G", "T")
    assert [(r["Cohort"], r["freq_ac"], r["freq_an"]) for r in rows] == [
        ("DEMO", 0, 34)
    ]
    assert freq_rows(dirs, {str(tmp_path): store}, "chrY", 5, "A", "C") == []


# ---------------------------------------------------------------------------
# The cohort-frequency filter (utils/variant_rows.py, utils/search_rows.py)
# ---------------------------------------------------------------------------


def test_freq_passes_bounds_and_missing_values():
    from genetics_viz.utils.variant_rows import freq_passes

    row = {"freq_f_af": 0.02, "freq_n_families": 3}
    assert freq_passes(row)
    assert freq_passes(row, max_af=0.02, max_families=3)
    assert not freq_passes(row, max_af=0.01)
    assert not freq_passes(row, max_families=2)
    # No version, or a chromosome it does not count: kept
    assert freq_passes({}, max_af=0.0, max_families=0)
    assert freq_passes({"freq_f_af": None, "freq_n_families": None}, 0.0, 0)


def test_freq_bound_reads_numbers_of_at_least_zero():
    from genetics_viz.utils.variant_rows import freq_bound

    assert freq_bound("0.01") == 0.01
    assert freq_bound(0) == 0.0
    assert freq_bound(2.9, integer=True) == 2
    for junk in (None, "", "x", -1, float("nan"), True):
        assert freq_bound(junk) is None


def test_search_components_apply_their_own_bounds():
    from genetics_viz.utils import search_rows as sr

    loose = sr.new_wombat_component("w/a")
    strict = sr.new_wombat_component("w/a")
    strict["max_families"]["value"] = 1
    common = {"Validation": None, "freq_f_af": 0.1, "freq_n_families": 2}
    assert not sr.uses_freq_bounds([loose])
    assert sr.uses_freq_bounds([loose, strict])
    assert not sr.wombat_row_passes(common, [strict])
    # A row passes if ANY component keeps it
    assert sr.wombat_row_passes(common, [strict, loose])
    # Before the join (no freq_* yet) the bounds keep every row
    assert sr.wombat_row_passes({"Validation": None}, [strict])


# ---------------------------------------------------------------------------
# Outside one family: the cohort less its share and its members' masks
# ---------------------------------------------------------------------------

_OUTSIDE = ["chr7:32100000:A:G", "chr2:2000:G:T", "chrX:70000000:T:C", "chrY:100:A:C"]


def _outside(version: freq.FreqVersion, data: Path, family: str = "1001"):
    rows = [{"Variant": v} for v in _OUTSIDE]
    freq.add_freq_columns(version, rows)
    share = freq.add_outside_columns(version, data, family, rows)
    out = {
        r["Variant"]: {c[len("freq_out_") :]: r[c] for c in freq.OUT_COLUMNS}
        for r in rows
    }
    return share, out


def test_outside_the_family(tmp_path: Path, version: freq.FreqVersion) -> None:
    share, out = _outside(version, tmp_path)
    assert (share.status, share.samples, share.founders) == ("ok", 3, 2)
    # FX01 alone carries it outside 1001 (5 alleles); 1001's 3 genomes: AN 36 - 6
    assert out["chr7:32100000:A:G"] == {
        "ac": 5, "an": 30, "af": 0.166667, "n_families": 1,
        "f_ac": 3, "f_an": 20, "f_af": 0.15, "f_n_families": 1,
    }  # fmt: skip
    # No site, no share row: AN less the members' masks
    assert out["chr2:2000:G:T"]["an"] == 34 - 6
    assert out["chr2:2000:G:T"]["f_an"] == 22 - 4
    # chrX outside the PARs: S1 and S3 (XY) 1 allele each, S2 (XX) 2
    assert (out["chrX:70000000:T:C"]["ac"], out["chrX:70000000:T:C"]["an"]) == (1, 23)
    assert out["chrX:70000000:T:C"]["f_an"] == 18 - 3
    assert set(out["chrY:100:A:C"].values()) == {None}


def test_outside_a_family_not_counted(
    tmp_path: Path, version: freq.FreqVersion
) -> None:
    rows = [{"Variant": "chr7:32100000:A:G"}]
    freq.add_freq_columns(version, rows)
    share = freq.add_outside_columns(version, tmp_path, "NOT-COUNTED", rows)
    assert share.status == "not_counted"
    assert (rows[0]["freq_out_ac"], rows[0]["freq_out_an"]) == (7, 36)


def test_outside_without_the_share(tmp_path: Path, version: freq.FreqVersion) -> None:
    for f in (tmp_path / "families" / "1001" / "freq").glob("*.parquet"):
        f.unlink()
    share, out = _outside(version, tmp_path)
    assert share.status == "no_share"
    assert set(out["chr7:32100000:A:G"].values()) == {None}


def test_outside_with_a_changed_mask(tmp_path: Path, version: freq.FreqVersion) -> None:
    mask = tmp_path / "samples" / "S2" / "deepvariant" / "S2.callable_gq20dp10.bed.gz"
    mask.write_bytes(
        mask.read_bytes() + b"\0"
    )  # newer than the version, not its checksum
    later = (version.path / "freq.json").stat().st_mtime + 60
    os.utime(mask, (later, later))
    share, out = _outside(version, tmp_path)
    assert share.status == "no_masks"
    got = out["chr7:32100000:A:G"]
    assert (got["ac"], got["n_families"], got["an"], got["af"]) == (5, 1, None, None)


def test_member_ploidy_in_and_outside_the_pars() -> None:
    xy = freq.Member("S", "m", "x", px=1, ppar=2, founder=True)
    unknown = freq.Member("S", "m", "x", px=0, ppar=0, founder=True)
    assert xy.ploidy("chr1", 5) == 2
    assert xy.ploidy("chrX", 10_001) == 2  # PAR1 starts at 10,001
    assert xy.ploidy("chrX", 10_000) == 1
    assert xy.ploidy("chrX", 70_000_000) == 1
    assert unknown.ploidy("chrX", 70_000_000) == 0 and unknown.ploidy("chr2", 1) == 2


def test_outside_row_of_the_dialog(tmp_path: Path, version: freq.FreqVersion) -> None:
    key = ("chr7", 32100000, "A", "G")
    breakdown = freq.variant_breakdown(version, *key)
    share = freq.family_share(version, tmp_path, "1001", [key])
    row = freq.outside_row(breakdown, share, key)
    assert row.label == "Outside family 1001"
    assert (row.samples, row.founders) == (15, 10)
    assert (row.all.ac, row.all.an, row.all.n_families) == (5, 30, 1)
    assert (row.fnd.ac, row.fnd.an) == (3, 20)
    missing = freq.family_share(version, tmp_path, "NOT-COUNTED", [key])
    assert freq.outside_row(breakdown, missing, key) is None
