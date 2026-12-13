"""The mei step's candidates table: discovery, reading, rows, filters, curation."""

import os
import time
from types import SimpleNamespace

import datagen
import pytest

from genetics_viz.utils import mei
from genetics_viz.utils import mei_curation as mc


def _cohort(data_dir, params=None):
    path = data_dir / "cohorts" / "DEMO"
    params_file = None
    if params is not None:
        params_file = path / "DEMO.params.yml"
        params_file.write_text(params)
    return SimpleNamespace(name="DEMO", path=path, params_file=params_file)


@pytest.fixture
def cohort(data_dir):
    datagen.add_mei(data_dir)
    return _cohort(data_dir)


@pytest.fixture
def curator(monkeypatch):
    monkeypatch.setattr(mc, "can_write", lambda: True)


class Scorer:
    """Resolves SHANK3's Ensembl ID, ranks it in tier 1."""

    def resolve(self, ident):
        return {"ENSG00000251322": "SHANK3", "ENSG00000138688": "BLTP1"}.get(ident)

    def rank(self, ident):
        return 5 if self.resolve(ident) == "SHANK3" else 0

    def color(self, ident):
        return "#000000"

    def tooltip(self, ident):
        return ""

    def url(self, ident):
        return ""


def _rows(cohort, scorer=None):
    raw = mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL))
    family_of = {"S1": "1001", "S2": "1001", "S3": "1001", "S4": "1002", "S5": "AU-X-1"}
    rows = mei.table_rows(raw, family_of, {"S1": "father", "S3": "child"})
    mei.add_gene_badges(rows, scorer or Scorer())
    return rows


def test_discovery_prefers_the_params_label(data_dir, cohort):
    assert mei.probe_cohort_mei(cohort)
    datagen.add_mei(data_dir, label="older")
    old = mei.candidates_path(cohort, "older")
    past = time.time() - 3600
    os.utime(old, (past, past))
    assert mei.find_labels(cohort) == [datagen.MEI_LABEL, "older"]
    assert mei.pick_label(cohort) == datagen.MEI_LABEL
    pinned = _cohort(data_dir, "mei_label: older\n")
    assert mei.pick_label(pinned) == "older"
    assert not mei.probe_cohort_mei(SimpleNamespace(name="X", path=data_dir / "nope"))


def test_reading_types_values_and_dots(cohort):
    raw = mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL))
    assert len(raw) == len(datagen.MEI_ROWS)
    first = raw[0]
    assert (first["pos"], first["masked"], first["internal_af"]) == (
        51150000,
        0,
        0.166667,
    )
    assert first["splice_distance"] is None and first["known_pathogenic"] is None
    assert raw[1]["splice_distance"] == 2100
    assert (first["full_length"], first["tsd_length"], first["polya"]) == (
        None,
        15,
        "yes",
    )
    assert (raw[1]["full_length"], raw[2]["tsd_length"], raw[2]["polya"]) == (
        "no",
        0,
        None,
    )


def test_a_table_before_the_l1_columns_reads_them_as_missing(tmp_path):
    cols = [
        c
        for c in datagen.MEI_COLUMNS
        if c not in ("full_length", "tsd_length", "polya", "worst_consequence")
    ]
    row = [v for c, v in zip(datagen.MEI_COLUMNS, datagen.MEI_ROWS[1]) if c in cols]
    path = datagen.write_tsv(tmp_path / "old.tsv.gz", cols, [row], gz=True)
    (old,) = mei.read_candidates(path)
    assert old["element_length"] == 932
    assert (old["full_length"], old["tsd_length"], old["polya"]) == (None, None, None)
    assert old["worst_consequence"] is None
    assert mei.worse_elsewhere(old) == []


def test_a_worse_consequence_on_another_transcript_gets_a_badge(cohort):
    rows = _rows(cohort)
    l1 = next(r for r in rows if r["mei_class"] == "LINE1")
    assert (l1["consequence"], l1["worst_consequence"]) == ("intron", "utr5")
    (badge,) = l1["other_transcript_badges"]
    assert l1["other_transcript"] == badge["label"]
    assert badge["label"] == mei.consequence_info("utr5")["label"]
    assert "another transcript" in badge["tooltip"]
    # The same consequence on the reported transcript: nothing to show
    coding = next(r for r in rows if r["consequence"] == "coding")
    assert coding["worst_consequence"] == "coding"
    assert (coding["other_transcript"], coding["other_transcript_badges"]) == ("", [])


def test_hiding_truncated_l1_keeps_other_classes_and_unknowns(cohort):
    rows = _rows(cohort)
    l1 = next(r for r in rows if r["mei_class"] == "LINE1")
    alu = next(r for r in rows if r["mei_class"] == "ALU")
    full = {**l1, "full_length": "yes"}
    unknown = {**l1, "full_length": None}
    kept = mei.apply_filters(
        [l1, full, unknown, alu], mei.MeiFilters(hide_truncated_l1=True)
    )
    assert kept == [full, unknown, alu]
    assert len(mei.apply_filters([l1, full], mei.MeiFilters())) == 2


def test_a_table_missing_a_required_column_is_refused(tmp_path):
    path = datagen.write_tsv(
        tmp_path / "x.tsv.gz", ["chrom", "pos"], [["chr1", 1]], gz=True
    )
    with pytest.raises(ValueError, match="sample"):
        mei.read_candidates(path)


def test_table_rows(cohort):
    rows = _rows(cohort)
    s3 = next(r for r in rows if r["sample"] == "S3" and r["mei_class"] == "ALU")
    assert s3["_variant_key"] == "chr22:51150000:INS:ALU"
    assert (s3["FID"], s3["relation"], s3["class"]) == ("1001", "child", "Alu")
    assert s3["gene_symbol"] == "SHANK3" and s3["gene_rank"] == 5
    assert s3["gene_badges"][0]["borderColor"] == "black"  # in a coding exon
    assert s3["transmission_badges"][0]["label"] == "absent in parents"
    known = next(r for r in rows if r["known_pathogenic"])
    assert known["known_pathogenic_badges"][0]["href"].endswith("/variation/12345/")
    intergenic = next(r for r in rows if r["sample"] == "S5")
    assert intergenic["gene_badges"] == [] and intergenic["gene_symbol"] == ""


def test_population_af_leaves_the_cohort_apart(cohort):
    s3 = _rows(cohort)[0]
    # A singleton in six genomes is at 1/6 in the cohort: still rare.
    assert mei.max_af(s3) == 0.0
    kept = mei.apply_filters([s3], mei.MeiFilters(max_af=0.01))
    assert kept == [s3]
    assert mei.apply_filters([s3], mei.MeiFilters(max_internal_af=0.1)) == []


def test_presets(cohort):
    rows = _rows(cohort)

    def keys(name):
        kept = mei.apply_filters(rows, mei.MeiFilters.preset(name))
        return sorted((r["sample"], r["pos"]) for r in kept)

    assert keys("rare_exonic") == [("S1", 5000), ("S3", 51150000), ("S4", 51150010)]
    # The masked SVA is absent in parents too, and left out.
    assert keys("de_novo") == [("S3", 51150000)]
    assert keys("known") == [("S1", 5000)]
    assert len(keys("all")) == len(rows)


def test_distance_to_an_exon_caps_intronic_insertions_only(cohort):
    rows = _rows(cohort)
    intronic = [r for r in rows if r["consequence"] == "intron"]
    assert intronic and all(r["splice_distance"] == 2100 for r in intronic)
    exonic = [r for r in rows if r["consequence"] != "intron"]
    near = {**intronic[0], "splice_distance": 217}
    unknown = {**intronic[0], "splice_distance": None}
    f = mei.MeiFilters(max_splice_distance=300)
    kept = mei.apply_filters([*rows, near, unknown], f)
    assert kept == [*exonic, near]
    assert len(
        mei.apply_filters(rows, mei.MeiFilters(max_splice_distance=2100))
    ) == len(rows)


def test_loeuf_caps_by_the_gene(cohort):
    rows = _rows(cohort)
    loeuf = {datagen.SHANK3_ENSG: 0.36, "ENSG00000138688": 0.62}.get
    kept = mei.apply_filters(rows, mei.MeiFilters(max_loeuf=0.4), loeuf_of=loeuf)
    assert kept and {r["gene_symbol"] for r in kept} == {"SHANK3"}
    at_cut = mei.apply_filters(rows, mei.MeiFilters(max_loeuf=0.36), loeuf_of=loeuf)
    assert at_cut == kept
    # A gene without a LOEUF, or no GeneTrek at all, is left out.
    assert mei.apply_filters(rows, mei.MeiFilters(max_loeuf=2.0)) == []
    both = mei.apply_filters(rows, mei.MeiFilters(max_loeuf=0.7), loeuf_of=loeuf)
    assert {r["gene_symbol"] for r in both} == {"SHANK3", "BLTP1"}


def test_the_near_exon_preset_adds_intronic_insertions_near_an_exon(cohort):
    rows = _rows(cohort)
    l1 = next(r for r in rows if r["consequence"] == "intron" and r["sample"] == "S3")
    near = {**l1, "splice_distance": 217, "gnomad_af": 0.0, "longread_af": 0.0}
    preset = mei.MeiFilters.preset("near_exon")
    assert preset.max_splice_distance == 300 and "intron" in preset.consequences
    assert near in mei.apply_filters([*rows, near], preset)
    assert l1 not in mei.apply_filters(rows, preset)  # 2100 bp away
    # The default preset still has no intronic insertion at all.
    assert near not in mei.apply_filters([near], mei.MeiFilters.preset("rare_exonic"))


def test_the_row_cap_keeps_the_tables_order_not_the_score(cohort):
    raw = mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL))
    shank3 = [r for r in raw if r["gene"] == datagen.SHANK3_ENSG]
    others = [
        {**r, "composite_score": 99.0, "known_pathogenic": None}
        for r in raw
        if r["gene"] != datagen.SHANK3_ENSG
    ]
    scorer = Scorer()
    top = mei.top_rows(others + shank3, len(shank3), scorer.rank, scorer.resolve)
    # SHANK3 is the tier-1 gene; the others outscore it in the pipeline.
    assert sorted(map(id, top)) == sorted(map(id, shank3))
    assert mei.top_rows(raw, len(raw), scorer.rank) == raw


def test_a_noisy_library_is_badged_and_kept_off_the_de_novo_preset(cohort):
    rows = _rows(cohort)
    s5 = next(r for r in rows if r["sample"] == "S5")
    assert s5["sample_flag"] == "private_excess"
    assert s5["sample_flag_badges"][0]["label"] == "noisy library"
    assert next(r for r in rows if r["sample"] == "S3")["sample_flag_badges"] == []
    # The same de novo Alu in a flagged library is left out by the preset only.
    s3 = next(r for r in rows if r["sample"] == "S3" and r["mei_class"] == "ALU")
    noisy = {**s3, "sample_flag": "private_excess"}
    assert mei.apply_filters([s3, noisy], mei.MeiFilters.preset("de_novo")) == [s3]
    assert len(mei.apply_filters([s3, noisy], mei.MeiFilters.preset("rare"))) == 2
    assert mei.apply_filters([noisy], mei.MeiFilters(hide_noisy=True)) == []


def test_reading_the_samples_table(cohort, tmp_path):
    noisy = mei.read_noisy(mei.samples_path(cohort, datagen.MEI_LABEL))
    assert noisy == {"S5": {"pass_calls": 2300, "private_calls": 560}}
    assert "560 of its 2,300 insertions" in mei.noisy_text("S5", noisy["S5"])
    assert "noisy library" in mei.noisy_text("S5", None)
    # A table scored before ghfc-ngs #133 has no samples table, nor the column.
    assert mei.read_noisy(tmp_path / "missing.tsv") == {}
    old = datagen.write_tsv(
        tmp_path / "old.tsv.gz",
        [c for c in datagen.MEI_COLUMNS if c != "sample_flag"],
        [r[:-2] + r[-1:] for r in datagen.MEI_ROWS],
        gz=True,
    )
    assert all(r["sample_flag"] is None for r in mei.read_candidates(old))


def test_members_and_genesets(cohort):
    rows = _rows(cohort)
    only_s1 = mei.apply_filters(rows, mei.MeiFilters(), samples={"S1"})
    assert {r["sample"] for r in only_s1} == {"S1"}
    shank3 = mei.apply_filters(rows, mei.MeiFilters(), gene_symbols={"SHANK3"})
    assert {r["sample"] for r in shank3} == {"S3", "S4"}
    # Raw rows have no symbol: resolved on the fly.
    raw = mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL))
    resolved = mei.apply_filters(
        raw, mei.MeiFilters(), gene_symbols={"SHANK3"}, resolve=Scorer().resolve
    )
    assert len(resolved) == 2


def test_sorting_puts_known_sites_then_gene_tiers_first(cohort):
    rows = sorted(_rows(cohort), key=mei.sort_key)
    assert rows[0]["known_pathogenic"] == "VCV000012345"
    assert {rows[1]["gene_symbol"], rows[2]["gene_symbol"]} == {"SHANK3"}


def test_recurrent_genes(cohort):
    raw = mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL))
    family_of = {"S1": "1001", "S3": "1001", "S4": "1002", "S5": "AU-X-1"}
    genes = mei.recurrent_genes(raw, family_of)
    assert [g["gene"] for g in genes] == [datagen.SHANK3_ENSG]
    assert (genes[0]["n_families"], genes[0]["families"]) == (2, "1001, 1002")
    # BLTP1's L1 is carried by S1 and S3, one family: not recurrent.


def test_filters_round_trip_through_the_link():
    preset = mei.MeiFilters.preset("de_novo")
    params = mei.filters_to_params(preset)
    assert params["mpre"] == "de_novo"
    custom = mei.MeiFilters(classes=["SVA"], max_af=0.05, max_internal_af=0.2,
                            hide_masked=True, genesets=["hc_ndd_v7"])  # fmt: skip
    params = mei.filters_to_params(custom)
    assert params["mpre"] == "custom"

    def get(k):
        v = params.get(k)
        return v if isinstance(v, str) else None

    def get_list(k):
        v = params.get(k)
        return v if isinstance(v, list) else []

    back = mei.filters_from_params(get, get_list)
    assert (back.classes, back.max_af, back.max_internal_af) == (["SVA"], 0.05, 0.2)
    assert back.hide_masked and back.genesets == ["hc_ndd_v7"]
    assert not back.hide_noisy
    assert mei.filters_to_params(preset)["mpre"] == "de_novo" and preset.hide_noisy
    custom = mei.filters_to_params(
        mei.MeiFilters(max_splice_distance=300, max_loeuf=0.35)
    )
    assert (custom["msd"], custom["mloeuf"]) == ("300", "0.35")
    back = mei.filters_from_params(custom.get, custom.get)
    assert (back.max_splice_distance, back.max_loeuf) == (300, 0.35)
    assert (
        mei.filters_to_params(mei.MeiFilters.preset("near_exon"))["mpre"] == "near_exon"
    )
    custom = mei.filters_to_params(mei.MeiFilters(hide_truncated_l1=True))
    assert custom["mpre"] == "custom" and custom["mtrunc"] == "1"
    assert mei.filters_from_params(custom.get, custom.get).hide_truncated_l1
    assert not mei.filters_from_params(lambda k: None, lambda k: None).hide_truncated_l1
    custom = mei.filters_to_params(mei.MeiFilters(hide_noisy=True))
    assert custom["mnoisy"] == "1"
    assert mei.filters_from_params(custom.get, custom.get).hide_noisy
    # PageLink.get_list is None for a key the link does not set.
    default = mei.filters_from_params(lambda k: None, lambda k: None)
    assert default.matches_preset(mei.default_preset())


def test_keys_and_review_links():
    assert mei.mei_key("chr1", 10, "ALU") == "chr1:10:INS:ALU"
    assert mei.parse_mei_key("chr1:10:INS:ALU") == ("chr1", 10, "ALU")
    assert mei.parse_mei_key("chr1:10-20:del") is None
    link = mei.review_link("AU-X:1", "chr1", 10, "SVA")
    assert mei.parse_review_link(link) == ("AU-X:1", "chr1", 10, "SVA")
    assert mei.parse_review_link("S3:chr1:x:SVA") is None
    assert mei.review_link_for_key("S3", "chr1:10:INS:ALU") == "S3:chr1:10:ALU"


def test_save_and_read_validations(data_dir, curator):
    key = "chr22:51150000:INS:ALU"
    mc.save_mei_validation(data_dir, family_id="1001", sample="S3", key=key,
                           user="ana", validation="present", inheritance="de novo",
                           mei_class="ALU", subfamily="AluYa5", label="megane111",
                           comment="clipped  reads\ton both sides")  # fmt: skip
    rows = mc.read_mei_validations(data_dir, "1001", key, "S3")
    assert rows[0]["Inheritance"] == "de novo"
    assert rows[0]["Comment"] == "clipped reads on both sides"
    assert rows[0]["MeiLabel"] == "megane111"

    from genetics_viz.components.validation_loader import load_validation_map

    assert (key, "S3") in load_validation_map(mc.validation_file(data_dir), "1001")


def test_validation_refusals(data_dir, monkeypatch, curator):
    base = dict(family_id="1001", sample="S3", key="chr1:10:INS:ALU", user="ana",
                validation="present")  # fmt: skip
    for bad in ({"validation": "maybe"}, {"inheritance": "paternalish"},
                {"key": "chr1:10:A:G"}, {"user": ""}):  # fmt: skip
        with pytest.raises(ValueError):
            mc.save_mei_validation(data_dir, **{**base, **bad})
    monkeypatch.setattr(mc, "can_write", lambda: False)
    with pytest.raises(PermissionError):
        mc.save_mei_validation(data_dir, **base)


def test_suggested_inheritance_and_names():
    assert mc.suggested_inheritance("absent_in_parents", "0/1") == "de novo"
    assert mc.suggested_inheritance("inherited_mother", "0/1") == "maternal"
    assert mc.suggested_inheritance("inherited_both", "1/1") == "homozygous"
    assert mc.suggested_inheritance(None, None) == "unknown"
    assert mc.describe({"Variant": "chr1:10:INS:SVA", "Gene": "SHANK3"}) == (
        "SVA insertion at chr1:10 · SHANK3"
    )


def _variants(raw):
    """Each row once: the synthetic rows vary every field the filters read."""
    out = []
    for r in raw:
        out.append(r)
        out.append({**r, "consequence": "intron", "splice_distance": 40})
        out.append({**r, "consequence": "intron", "splice_distance": None})
        out.append({**r, "gnomad_af": None, "longread_af": 0.5, "masked": None})
        out.append({**r, "mei_class": "LINE1", "full_length": "no"})
        out.append({**r, "consequence": None, "gene": None, "sample_flag": "x"})
    return out


def _frame(rows):
    import polars as pl

    return pl.DataFrame(rows, schema=mei._SCHEMA)


def _same_rows(a, b):
    key = sorted(map(repr, a))
    assert key == sorted(map(repr, b))


def test_the_frame_filters_keep_what_the_row_filters_keep(cohort):
    raw = _variants(mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL)))
    df = _frame(raw)
    scorer = Scorer()
    loeuf = {datagen.SHANK3_ENSG: 0.3}.get
    cases = [mei.MeiFilters.preset(name) for name in mei.preset_names()]
    cases += [
        mei.MeiFilters(max_splice_distance=100),
        mei.MeiFilters(max_internal_af=0.1, hide_noisy=True),
        mei.MeiFilters(max_loeuf=0.4),
        mei.MeiFilters(hide_truncated_l1=True, known_only=True),
    ]
    for f in cases:
        for samples in (None, {"S1", "S3"}):
            for symbols in (None, {"SHANK3"}):
                kw = dict(
                    samples=samples,
                    gene_symbols=symbols,
                    resolve=scorer.resolve,
                    loeuf_of=loeuf,
                )
                _same_rows(
                    mei.filter_frame(df, f, **kw).to_dicts(),
                    mei.apply_filters(raw, f, **kw),
                )


def test_the_frame_order_and_genes_match_the_rows(cohort):
    raw = _variants(mei.read_candidates(mei.candidates_path(cohort, datagen.MEI_LABEL)))
    df = _frame(raw)
    scorer = Scorer()
    for limit in (3, 10, len(raw)):
        want = mei.top_rows(raw, limit, scorer.rank, scorer.resolve)
        got = mei.top_frame(df, limit, scorer.rank, scorer.resolve)
        if limit < len(raw):
            assert got == want
        else:
            _same_rows(got, want)
    family_of = {"S1": "1001", "S3": "1001", "S4": "1002", "S5": "AU-X-1"}
    assert mei.recurrent_genes_frame(df, family_of) == mei.recurrent_genes(
        raw, family_of
    )


def test_the_frame_is_cached_and_kept_for_a_few_cohorts(cohort, tmp_path):
    path = mei.candidates_path(cohort, datagen.MEI_LABEL)
    assert mei.read_frame(path) is mei.read_frame(path)
    assert mei.sample_rows(path, ["S1"]) == [
        r for r in mei.read_candidates(path) if r["sample"] == "S1"
    ]
    for i in range(mei.CACHE_SIZE + 1):
        copy = tmp_path / f"c{i}.tsv.gz"
        copy.write_bytes(path.read_bytes())
        mei.read_frame(copy)
    assert len(mei._cache) == mei.CACHE_SIZE
    assert str(path) not in mei._cache
