"""The family report: its sections on the synthetic data, the HTML, the SVGs,
and the curator conclusion file."""

import re
import xml.etree.ElementTree as ET

import datagen
import polars as pl
import pytest

from genetics_viz.models import DataStore
from genetics_viz.utils import report_summaries
from genetics_viz.utils.aneuploidy import whole_chromosome_events
from genetics_viz.utils.family_report import build_family_report, consequence_text
from genetics_viz.utils.report_html import render_report_html
from genetics_viz.utils.report_svg import Marker, ordinal, pca_svg, percentile
from genetics_viz.utils.report_svg import pgs_distribution_svg


@pytest.fixture
def store(data_dir, app_config) -> DataStore:
    s = DataStore(data_dir)
    s.load()
    return s


@pytest.fixture
def curator(monkeypatch):
    monkeypatch.setattr(report_summaries, "can_write", lambda: True)


def _report(store, fid="1001", cohort=True):
    c = store.cohorts["DEMO"]
    return build_family_report(
        store.data_dir, fid, c.families[fid], c if cohort else None, "curator"
    )


def test_sections_follow_the_requested_order(store):
    report = _report(store)
    assert [s.key for s in report.sections] == [
        "pedigree", "ancestry", "sample_qc", "roh", "pgs", "aneuploidy", "upd",
        "diagnostics",
    ]  # fmt: skip
    assert report.document_title.startswith("DEMO_1001_report_")
    assert report.pipeline.startswith("ghfc-ngs ")


def test_pedigree_and_ancestry(store):
    report = _report(store)
    pedigree = report.section("pedigree").rows
    assert [(r["iid"], r["father"], r["mother"], r["phenotype"]) for r in pedigree] == [
        ("S1", "—", "—", "Unaffected"),
        ("S2", "—", "—", "Unaffected"),
        ("S3", "S1", "S2", "Affected"),
    ]
    assert [r["karyotype"] for r in pedigree] == ["XY", "XX", "XY"]
    ancestry = report.section("ancestry")
    assert {r["region"] for r in ancestry.rows} == {"EUR"}
    assert ancestry.rows[0]["admixture"] == "EUR 80% · CSA 20%"
    assert ancestry.glance == "EUR (3 individuals)"
    assert len(ancestry.plots) == 2  # the whole panel, and zoomed


def test_pedigree_drawing_above_the_table(store):
    (plot,) = _report(store).section("pedigree").plots
    assert "<script" not in plot.svg and 'id="pedigree-main-group"' in plot.svg
    for iid in ("S1", "S2", "S3"):
        assert f'data-id="{iid}"' in plot.svg
    # Sized in mm from its layout; a trio is narrower than the page.
    assert plot.width.endswith("mm") and 30 < float(plot.width[:-2]) < 100
    # A full trio, typical karyotypes: only the shapes in the key.
    assert "Dashed" not in plot.note and "Under an ID" not in plot.note
    assert 'class="annotation"' not in plot.svg


def test_pedigree_drawing_notes_atypical_karyotypes(store):
    # S5 is XXY; S6 is XY, declared female. S6 has no mother: dashed partner.
    (plot,) = _report(store, "AU-X-1").section("pedigree").plots
    notes = re.findall(r'class="annotation">([^<]*)<', plot.svg)
    assert sorted(notes) == ["XXY", "XY"]
    assert "Dashed outline" in plot.note and "Under an ID" in plot.note


def test_sample_qc_uses_curator_wording_and_keeps_reviews(store):
    section = _report(store).section("sample_qc")
    issues = [r["issue"] for r in section.rows if not r.get("_muted")]
    assert "Not the declared parent" in issues
    assert "Possible contamination" in issues  # the withdrawn ack does not count
    reviewed = [r for r in section.rows if r.get("_muted")]
    assert reviewed and all(
        r["review"].startswith(("Explained", "Confirmed")) for r in reviewed
    )
    assert section.attention


def test_without_cohort_cross_family_flags_are_not_checked(store):
    section = _report(store, cohort=False).section("sample_qc")
    assert "Relatedness with other families was not checked" in section.note
    assert all(" – S5" not in r["samples"] for r in section.rows)


def test_roh_reads_the_grade_and_relationship(store):
    rows = {r["iid"]: r for r in _report(store).section("roh").rows}
    assert rows["S3"]["grade"] == "High"
    assert "second-degree-like" in rows["S3"]["_grade_note"]
    assert rows["S3"]["pct"].startswith("96th (vs EUR")
    assert rows["S1"]["_grade_note"] == ""


def test_pgs_missing_then_present(store, data_dir):
    section = _report(store).section("pgs")
    assert not section.available
    datagen.add_report_case(data_dir)
    section = _report(store).section("pgs")
    assert section.available and len(section.plots) == 4
    rows = {r["iid"]: r for r in section.rows}
    assert rows["S3"]["autism_grove2026"] == "z +2.40 · >99th"
    assert rows["S3"]["adhd_demontis2023"] == "—"
    assert rows["S1"]["int_savage2018"] == "z +1.10 · 86th"
    assert section.glance == "S3 Autism >99th"


def test_aneuploidy_sex_chromosomes_and_whole_chromosome_gain(store, data_dir):
    au = _report(store, "AU-X-1").section("aneuploidy")
    assert au.glance == "S5: XXY; S6: XY, declared female"
    assert _report(store).section("aneuploidy").note.startswith("No whole-chromosome")
    datagen.add_report_case(data_dir)
    section = _report(store).section("aneuploidy")
    rows = {r["iid"]: r for r in section.rows}
    assert rows["S3"]["autosomes"] == "+21 (100%)"
    assert rows["S1"]["autosomes"] == "none detected"
    assert section.attention


def test_aneuploidy_ignores_calls_below_threshold(store, data_dir):
    """88021200005: whole-chromosome segments at log2 ±0.01, z ±5, read as
    +14 and −21 before the report applied the permissive thresholds."""
    wcx = (
        datagen.family_dir(data_dir, "1001")
        / "svs"
        / "wisecondorx"
        / "1001_aberrations.annotated.bed"
    )
    with open(wcx, "a") as f:
        for chrom, start, end, ratio, z, kind in (
            ("chr14", "16113001", "101693000", "0.0046", "5.03", "gain"),
            ("chr21", "12965001", "46682000", "-0.0152", "-5.20", "loss"),
        ):
            f.write("\t".join([chrom, start, end, ratio, z, "primary", kind,
                               "S1", "", "", "", "", "1001"]) + "\n")  # fmt: skip
    rows = {r["iid"]: r for r in _report(store).section("aneuploidy").rows}
    assert rows["S1"]["autosomes"] == "none detected"


def test_whole_chromosome_events_need_most_of_the_chromosome():
    calls = pl.DataFrame(
        {
            "chr": ["chr18", "chr18", "chr2"],
            "start": [0.0, 40e6, 1e6],
            "end": [30e6, 80e6, 2e6],
            "ratio": [-0.9, -0.8, 0.5],
            "sample": ["A", "A", "A"],
        }
    )
    assert whole_chromosome_events(calls, 0.75) == {"A": ["−18 (87%)"]}  # 70 of 80.4 Mb
    assert whole_chromosome_events(calls, 0.95) == {}


def test_upd_candidate_from_both_signals(store, data_dir):
    assert _report(store).section("upd").rows == []
    datagen.add_upd_case(data_dir)
    section = _report(store).section("upd")
    assert [
        (r["iid"], r["chrom"], r["evidence"], r["validation"]) for r in section.rows
    ] == [("S3", "chr2", "ROH + Sample QC", "not reviewed")]
    assert section.attention


def test_upd_step_events_are_candidates(store, data_dir, monkeypatch):
    from genetics_viz.utils import upd

    datagen.add_upd_calls(data_dir)
    section = _report(store).section("upd")
    rows = {(r["iid"], r["chrom"]): r for r in section.rows}
    assert set(rows) == {("S2", "chr15"), ("S3", "chr2")}  # S3's low chr16 is left out
    s3 = rows[("S3", "chr2")]
    assert s3["evidence"] == "UPD step (upd_v4, high)"
    assert s3["type"] == "isodisomy · segmental · terminal"
    assert s3["span"] == "0.1–39.7 Mb" and s3["origin"] == "paternal"
    assert rows[("S2", "chr15")]["imprinting"].startswith("Prader-Willi if maternal")
    assert "UPD segments (upd_v4)" in dict(_report(store).methods)["Uniparental disomy"]
    # What a curator validated wins over the event.
    monkeypatch.setattr(upd, "can_write", lambda: True)
    upd.save_upd_validation(
        data_dir, family_id="1001", sample="S3", chrom="2", user="curator",
        validation="present", origin="paternal", start=100_000, end=30_000_000,
        composition="mixed", extent="segmental",
    )  # fmt: skip
    s3 = next(r for r in _report(store).section("upd").rows if r["iid"] == "S3")
    assert (s3["validation"], s3["type"], s3["span"]) == (
        "present", "mixed · segmental", "0.1–30.0 Mb",
    )  # fmt: skip


def test_diagnostics_keep_pathogenic_and_uncertain(store, data_dir):
    datagen.add_report_case(data_dir)
    section = _report(store).section("diagnostics")
    assert [(r["verdict"], r["kind"]) for r in section.rows] == [
        ("Pathogenic", "SNV"),
        ("Uncertain significance", "SV"),
    ]
    snv, sv = section.rows
    assert snv["validation"] == "S3: present (de novo)"
    assert sv["finding"].startswith("DEL chr2:165114001-165316000 (2q")
    assert sv["genes"] == "SCN2A"
    assert section.glance == "1 pathogenic · 1 uncertain significance"


def test_diagnostics_show_the_details_saved_with_them(store, data_dir, monkeypatch):
    from genetics_viz.components import diagnostic_loader as dl

    datagen.add_report_case(data_dir)
    section = _report(store).section("diagnostics")
    # Recorded before the details existed: said so, the SV's key still read.
    snv, sv = section.rows
    assert snv["details"] == "Not recorded (saved before v0.28.0)."
    assert snv["_finding_note"] == "stop gained"
    assert sv["finding"].startswith("DEL chr2:")

    monkeypatch.setattr(dl, "can_write", lambda: True)
    dl.save_diagnostic_entry(
        data_dir / "diagnostics" / "snvs.tsv", "1001", "chr22:50721500:G:A",
        "SHANK3", "stop_gained", "S3", "curator2", "2026-10-09T10:00:00", "",
        "pathogenic",
        details={
            "Source": "Wombat default", "Transcript": "ENST00000710353.1",
            "MANE": "NM_033517.1", "HGVSc": "c.3700G>T", "HGVSp": "p.Glu1234Ter",
            "Zygosity": "het", "Segregation": "de novo",
            "Carriers": "S4 (affected, 0/1)", "ClinVar": "pathogenic",
            "gnomAD_AF": "absent", "MOI": "AD consistent",
        },
    )  # fmt: skip
    dl.save_diagnostic_entry(
        data_dir / "diagnostics" / "svs.tsv", "1001",
        "chr2:165114001-165316000:del", "SCN2A", "LOSS", "S3", "curator2",
        "2026-10-09T11:00:00", "", "uncertain",
        details={
            "Source": "WisecondorX", "GeneOverlap": "SCN2A:exonic, SCN3A:intronic",
            "CopyNumber": "≈1.0 (log2 ratio -1.00, z -8.0)",
        },
    )  # fmt: skip
    report = _report(store)
    snv, sv = report.section("diagnostics").rows
    assert snv["_finding_note"].split("\n") == [
        "NM_033517.1(SHANK3):c.3700G>T p.(Glu1234Ter)",
        "stop gained",
    ]
    assert snv["details"].split("\n") == [
        "Heterozygous, de novo",
        "Also carried by: S4 (affected, 0/1)",
        "ClinVar: pathogenic",
        "Not in gnomAD",
        "Mode of inheritance: AD consistent",
    ]
    assert sv["details"].split("\n") == [
        "Copy number ≈1.0 (log2 ratio -1.00, z -8.0)",
        "Genes: SCN2A (exonic), SCN3A (intronic)",
    ]
    assert report.section("diagnostics").footnotes[0].startswith("Genotype and")
    html = render_report_html(report)
    assert "p.(Glu1234Ter)" in html and "Genotype and evidence" in html


def test_family_without_results_degrades(store):
    report = _report(store, "1002")
    by_key = {s.key: s for s in report.sections}
    assert not by_key["sample_qc"].available
    assert not by_key["aneuploidy"].available
    assert by_key["roh"].available
    titles = [t for t, _ in report.methods]
    assert "Sample quality control" not in titles and "Genetic ancestry" in titles


def test_methods_fill_the_run_values(store):
    text = dict(_report(store).methods)["Genetic ancestry"]
    assert "bundle 1.1.0, genotype filters dp10gq20" in text
    cnv = dict(_report(store).methods)["Copy-number variants and aneuploidy"]
    assert "n/a" not in cnv and "fixed-size bins" in cnv


def test_html_is_escaped_and_svgs_parse(store, data_dir, curator):
    datagen.add_report_case(data_dir)
    report_summaries.save_family_summary(
        data_dir, "1001", "Line one <script>x</script>\nLine two", user="curator"
    )
    report = _report(store)
    html = render_report_html(report)
    assert html.startswith("<!DOCTYPE html>")
    assert "<script>x</script>" not in html
    assert "&lt;script&gt;x&lt;/script&gt;\nLine two" in html
    assert f"<title>{report.document_title}</title>" in html
    for section in report.sections:
        for plot in section.plots:
            ET.fromstring(plot.svg)
    assert html.count("<svg") == 7  # the pedigree, then six plots


def test_svg_builders_escape_labels():
    svg = pgs_distribution_svg([Marker("<b>", 5.0, "#000"), Marker("S2", -0.5, "#111")])
    root = ET.fromstring(svg)
    assert any(
        "<b>" in (t.text or "") for t in root.iter("{http://www.w3.org/2000/svg}text")
    )
    ET.fromstring(pca_svg([("S1", 0.1, 0.2, "#000")], [(0.0, 0.0, "EUR")], None))
    assert pca_svg([], None, None) == ""


def test_percentile_wording():
    assert ordinal(percentile(0.5)) == "69th"
    assert ordinal(percentile(-3)) == "<1st"
    assert ordinal(percentile(3)) == ">99th"
    assert ordinal(percentile(1.0)) == "84th"


def test_summaries_role_guard_and_last_row_wins(tmp_path, curator, monkeypatch):
    report_summaries.save_family_summary(tmp_path, "F1", "first", user="a")
    report_summaries.save_family_summary(tmp_path, "F1", "a\\b\nc", user="b")
    latest = report_summaries.latest_family_summary(tmp_path, "F1")
    assert (latest.text, latest.user) == ("a\\b\nc", "b")
    report_summaries.save_family_summary(tmp_path, "F1", "  ", user="b")
    assert report_summaries.latest_family_summary(tmp_path, "F1") is None
    monkeypatch.setattr(report_summaries, "can_write", lambda: False)
    with pytest.raises(PermissionError):
        report_summaries.save_family_summary(tmp_path, "F1", "x", user="c")


def test_consequences_are_words_most_severe_first():
    raw = "downstream_gene_variant,missense_variant,upstream_gene_variant"
    assert consequence_text(raw) == "missense variant"
    both = "splice_region_variant&intron_variant,stop_gained"
    assert consequence_text(both) == "stop gained, splice region variant"
    assert consequence_text("intron_variant,upstream_gene_variant") == (
        "intron variant, upstream gene variant"
    )
    assert consequence_text("") == ""


def test_long_cells_wrap_in_the_report(store, data_dir):
    datagen.add_report_case(data_dir)
    path = data_dir / "diagnostics" / "snvs.tsv"
    path.write_text(
        path.read_text().replace(
            "\tstop_gained\t",
            "\tdownstream_gene_variant,stop_gained,upstream_gene_variant\t",
        )
    )
    section = _report(store).section("diagnostics")
    assert section.rows[0]["impact"] == "stop gained"
    assert "overflow-wrap: anywhere" in render_report_html(_report(store))


def test_cell_line_caveats_and_methods(store, data_dir):
    # Without a genome QC: no caveat, no genome QC methods.
    report = _report(store)
    assert not any("cell line" in f for s in report.sections for f in s.footnotes)
    assert "DNA source and library" not in dict(report.methods)
    datagen.add_genomeqc_tables(data_dir)
    datagen.add_report_case(data_dir)
    report = _report(store)
    for key, word in (("aneuploidy", "IGH"), ("diagnostics", "de novo")):
        first = report.section(key).footnotes[0]
        assert first.startswith("S3: DNA from a cell line.") and word in first
    assert "gqc_v1" in dict(report.methods)["DNA source and library"]
    # AU-X-1 has no cell line; the standalone report (no cohort) none either.
    for other in (_report(store, "AU-X-1"), _report(store, cohort=False)):
        assert not any("cell line" in f for s in other.sections for f in s.footnotes)


def test_diagnostics_word_an_mei_and_its_validation(store, data_dir, monkeypatch):
    from genetics_viz.utils import mei_curation as mc

    monkeypatch.setattr(mc, "can_write", lambda: True)

    diagnostics = data_dir / "diagnostics"
    diagnostics.mkdir(exist_ok=True)
    (diagnostics / "meis.tsv").write_text(
        "FID\tVariant\tGene\tImpact\tSample\tUser\tTimestamp\tComment\tIgnore"
        "\tDiagnostic\n"
        "1001\tchr22:51150000:INS:ALU\tSHANK3\tcoding\tS3\tcurator"
        "\t2026-12-10T10:00:00\t\t0\tpathogenic\n"
    )
    mc.save_mei_validation(
        data_dir, family_id="1001", sample="S3", key="chr22:51150000:INS:ALU",
        user="curator", validation="present", inheritance="de novo",
    )  # fmt: skip
    rows = _report(store).section("diagnostics").rows
    mei_row = next(r for r in rows if r["kind"] == "MEI")
    assert mei_row["finding"] == "Alu insertion at chr22:51150000 · SHANK3"
    assert mei_row["validation"] == "S3: present (de novo)"
