"""The GEM page's data layer and chart: SSC families, regions, signal, calls."""

from pathlib import Path

import pytest

import datagen
from genetics_viz.pages.gem import ssc
from genetics_viz.pages.gem.page import filter_rows
from genetics_viz.pages.gem.plots import family_option


@pytest.fixture
def folder(tmp_path: Path) -> Path:
    return datagen.build_ssc_arrays(tmp_path)


def test_family_members_in_pedigree_order(folder):
    members = ssc.family_members(folder, "11000")
    assert [m.iid for m in members] == ["11000FA", "11000MO", "11000P1", "11000S1"]
    assert [m.role for m in members] == ["Father", "Mother", "Proband 1", "Sibling 1"]
    assert all(m.tracks == ("LRR", "BAF") for m in members)


def test_family_members_missing_track_and_bad_fid(folder):
    (folder / "11000S1.BAF.bedgraph.gz").unlink()
    s1 = ssc.family_members(folder, "11000")[-1]
    assert s1.tracks == ("LRR",)
    assert ssc.family_members(folder, "99999") == []
    # A family ID goes into a file name: nothing else is looked up.
    assert ssc.family_members(folder, "../11000") == []
    assert not ssc.valid_fid("11000FA")


def test_member_roles_beyond_p1_s1():
    m = ssc.Member("1", "S3", ("LRR",))
    assert (m.role, m.order) == ("Sibling 3", (3, 3, ""))
    assert ssc.Member("1", "XX", ()).role == "XX"


@pytest.mark.parametrize(
    "text, expected",
    [
        ("chr2", ssc.Region("2", 1, ssc.CHROM_LENGTHS["2"])),
        ("x", ssc.Region("X", 1, ssc.CHROM_LENGTHS["X"])),
        ("chr2:50,000,000-51,500,000", ssc.Region("2", 50_000_000, 51_500_000)),
        ("2:51500000-50000000", ssc.Region("2", 50_000_000, 51_500_000)),
        ("chr2:1000", ssc.Region("2", 1, 200_001)),
    ],
)
def test_parse_region(text, expected):
    region, note = ssc.parse_region(text)
    assert region == expected
    assert note == ""


def test_parse_region_gene_is_grch37_with_context():
    region, note = ssc.parse_region("nrxn1")
    # NRXN1 is chr2:50,145,643-51,259,674 in GRCh37 (49.9-51.0 Mb in GRCh38).
    assert "chr2:50,145,643-51,259,674" in note
    assert region.chrom == "2"
    assert region.start < 50_145_643 and region.end > 51_259_674
    assert ssc.parse_region("ENSG00000179915")[0] == region


def test_parse_region_refuses():
    assert ssc.parse_region("")[0] is None
    assert ssc.parse_region("chr99:1-2")[0] is None
    region, note = ssc.parse_region("NOTAGENE")
    assert region is None and "NOTAGENE" in note


def test_zoom_pan_and_clamp():
    r = ssc.Region("2", 1_000_000, 2_000_000)
    assert ssc.zoom(r, 1 / 2) == ssc.Region("2", 1_250_000, 1_750_000)
    assert ssc.zoom(r, 2) == ssc.Region("2", 500_000, 2_500_000)
    assert ssc.shift(r, 0.5) == ssc.Region("2", 1_500_000, 2_500_000)
    # Never before 1 nor past the chromosome's end, never narrower than MIN_SPAN.
    assert ssc.shift(r, -5).start == 1
    whole = ssc.zoom(r, 1e6)
    assert (whole.start, whole.end) == (1, ssc.CHROM_LENGTHS["2"])
    assert ssc.zoom(r, 1e-9).span == ssc.MIN_SPAN
    assert ssc.sub_region(r, 25, 50) == ssc.Region("2", 1_250_000, 1_500_000)


def test_padded_call():
    small = ssc.padded("2", 51_247_294, 51_311_532)
    assert (small.start, small.end) == (51_147_294, 51_411_532)
    big = ssc.padded("16", 29_000_000, 31_000_000)
    assert (big.start, big.end) == (28_000_000, 32_000_000)


def test_load_tracks_reads_the_window(folder):
    members = ssc.family_members(folder, "11000")
    region = ssc.Region("2", 51_200_000, 51_400_000)
    tracks = ssc.load_tracks(folder, members, region)
    assert [(t.member.code, t.kind) for t in tracks] == [
        ("FA", "LRR"), ("FA", "BAF"), ("MO", "LRR"), ("MO", "BAF"),
        ("P1", "LRR"), ("P1", "BAF"), ("S1", "LRR"), ("S1", "BAF"),
    ]  # fmt: skip
    p1 = tracks[4]
    assert p1.n_probes == 41
    assert p1.positions[0] == 51_200_000 and p1.positions[-1] == 51_400_000
    inside = [
        v for p, v in zip(p1.positions, p1.values) if 51_247_294 <= p <= 51_311_532
    ]
    assert inside and set(inside) == {-0.5}
    assert p1.median


def test_load_tracks_thins_and_reports_missing(folder, monkeypatch):
    monkeypatch.setattr(ssc, "MAX_POINTS", 100)
    (folder / "11000S1.BAF.bedgraph.gz").unlink()
    members = ssc.family_members(folder, "11000")
    tracks = ssc.load_tracks(
        folder, members, ssc.Region("2", 1, ssc.CHROM_LENGTHS["2"])
    )
    fa = tracks[0]
    assert fa.n_probes == 800 and len(fa.positions) == 100
    assert tracks[-1].error == "no file"
    # No such chromosome in the file: an empty track, not an error.
    empty = ssc.load_tracks(folder, members[:1], ssc.Region("7", 1, 1000))
    assert empty[0].n_probes == 0 and not empty[0].error


def test_cnv_rows(folder):
    rows = ssc.cnv_rows(ssc.load_cnvs(folder))
    first = rows[0]
    assert (first["chrom"], first["start"], first["stop"]) == (
        "2",
        51_247_294,
        51_311_532,
    )
    assert (first["IID"], first["member"], first["sex"]) == ("11000P1", "P1", "M")
    assert (first["inherited"], first["size_kb"], first["freq"]) == (
        "denovo",
        64.2,
        0.02,
    )
    assert rows[2]["inherited"] is None  # NA
    assert [r["id"] for r in ssc.family_calls(ssc.load_cnvs(folder), "11000")] == [
        0,
        1,
        2,
    ]
    assert ssc.load_cnvs(folder.parent) is None


def test_filter_rows(folder):
    rows = ssc.cnv_rows(ssc.load_cnvs(folder))
    assert [r["id"] for r in filter_rows(rows, {"FID": "110"})] == [0, 1, 2]
    assert [r["id"] for r in filter_rows(rows, {"inherited": ["denovo"]})] == [0, 3]
    assert [r["id"] for r in filter_rows(rows, {"inherited": ["(none)"]})] == [2]
    assert [r["id"] for r in filter_rows(rows, {"chrom": "X", "gene": "ddx"})] == [1, 2]
    assert filter_rows(rows, {"chrom": "", "member": []}) == rows


def test_family_option(folder):
    members = ssc.family_members(folder, "11000")
    region = ssc.Region("X", 22_500_000, 23_500_000)
    tracks = ssc.load_tracks(folder, members, region)
    calls = ssc.family_calls(ssc.load_cnvs(folder), "11000")
    genes = ssc.genes_in("X", region.start, region.end, coding_only=False)
    option = family_option(tracks, region, calls=calls, genes=genes, focus=1)

    # Two grids per member and a gene row, every axis under one zoom.
    assert len(option["grid"]) == 2 * 4 + 1
    assert option["dataZoom"][0]["xAxisIndex"] == list(range(9))
    assert all(
        a["min"] == region.start and a["max"] == region.end for a in option["xAxis"]
    )
    by_name = {s["name"]: s for s in option["series"]}
    # The mother's and S1's calls are shaded, S1's (the focus) outlined.
    assert by_name["11000MO LRR"]["markArea"]["data"]
    s1 = by_name["11000S1 LRR"]["markArea"]["data"][0][0]
    assert s1["itemStyle"]["borderWidth"] and "mother" in s1["label"]["formatter"]
    assert not by_name["11000FA LRR"]["markArea"]["data"]
    assert not by_name["11000P1 BAF"]["markArea"]["data"]
    assert "DDX53" in {d["name"] for d in by_name["Genes"]["data"]}
    # LRR is clipped to the axis, so a deep deletion still shows at its edge.
    assert min(v for _, v in by_name["11000S1 LRR"]["data"]) >= -2.5
