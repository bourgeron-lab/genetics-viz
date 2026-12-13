"""ghfc-ngs's Parquet copies of the cohort tables (#140): read in place of the
TSVs when current, with the same frames as the TSV reads."""

import os
import time

import datagen
import polars as pl
import pytest

from genetics_viz.utils import (
    cohort_svs,
    denovo,
    roh,
    sample_counts,
    search_rows,
    str_eh,
    tsv,
    wisecondorx,
)
from genetics_viz.utils.column_names import get_schema_overrides


def _demo(data_dir):
    return data_dir / "cohorts" / "DEMO"


def _readers(data_dir):
    demo = _demo(data_dir)
    wombat = demo / "wombat" / "DEMO.rare.vep1.default.results.tsv"
    bed = demo / "svs" / "wisecondorx" / "DEMO_aberrations.bed"
    columns = ["#CHROM", "POS", "REF", "ALT", "sample", "VEP_SYMBOL"]
    return {
        "wombat (search)": lambda: sample_counts.read_cohort_wombat(
            wombat,
            infer_schema_length=10000,
            schema_overrides=get_schema_overrides(),
            null_values=[".", ""],
        ),
        "wombat (text)": lambda: sample_counts.read_cohort_wombat(
            wombat, infer_schema_length=0, null_values=[".", ""]
        ),
        "wombat (columns)": lambda: sample_counts.read_cohort_wombat(
            wombat, columns=columns, infer_schema_length=0, null_values=[".", ""]
        ),
        "wombat (scan)": lambda: sample_counts.scan_cohort_wombat(
            wombat, [], columns, [".", ""]
        ).collect(),
        "wombat counts": lambda: sample_counts.count_variants_per_sample(wombat),
        "dnm": lambda: denovo.read_denovo_table(
            demo / "denovo" / "DEMO.dnm_v2.dnm.tsv"
        ),
        "roh_genes": lambda: roh.read_roh_table(
            next((demo / "roh").glob("*.roh_genes.tsv"))
        ),
        "STR genotypes": lambda: str_eh.read_eh_table(
            next((demo / "str" / "expansionhunter").glob("*.genotypes.tsv"))
        ),
        "wcx parse": lambda: wisecondorx.parse_wisecondorx_bed(bed),
        "wcx counts": lambda: sample_counts.count_aberrations_per_sample(bed),
        "wcx calls": lambda: cohort_svs.scan_calls(bed, min_kb=0),
    }


def _same(a, b):
    if isinstance(a, dict):
        assert a == b
        return
    assert a.columns == b.columns
    assert a.schema == b.schema
    a, b = a.sort(a.columns), b.sort(b.columns)
    for c in a.columns:
        x, y = a[c], b[c]
        if x.dtype == pl.String and not x.equals(y):
            # Read as text, a number is written by Polars: 1.2e-5, not 1.2e-05
            x, y = x.cast(pl.Float64), y.cast(pl.Float64)
        assert x.equals(y), c


@pytest.fixture
def tables(data_dir):
    datagen.add_denovo_calls(data_dir)
    return data_dir


def test_every_reader_reads_the_copy_as_it_reads_the_table(tables, monkeypatch):
    readers = _readers(tables)
    from_tsv = {name: read() for name, read in readers.items()}
    copies = datagen.add_parquet_copies(tables)
    assert len(copies) == 5  # the headerless strict table gets none
    cohort_svs.clear_cache()
    read_copies = []
    real = pl.read_parquet

    def spy(source, *args, **kwargs):
        read_copies.append(str(source))
        return real(source, *args, **kwargs)

    monkeypatch.setattr(pl, "read_parquet", spy)
    for name, read in readers.items():
        _same(from_tsv[name], read())
    assert read_copies  # the copies were read, not the tables


def test_a_copy_is_its_tables_unless_hours_older(tables):
    table = _demo(tables) / "denovo" / "DEMO.dnm_v2.dnm.tsv"
    (copy,) = [c for c in datagen.add_parquet_copies(tables) if "dnm" in c.name]
    now = time.time()
    # Published a moment before its table (CANDY_mpx's: 0.16 s)
    os.utime(table, (now, now))
    os.utime(copy, (now - 0.2, now - 0.2))
    assert tsv.parquet_copy(table) == copy
    # Left by an earlier run: the table was rewritten without one
    os.utime(copy, (now - tsv.PARQUET_SLACK_S - 1,) * 2)
    assert tsv.parquet_copy(table) is None
    assert tsv.parquet_copy(table.with_name("missing.tsv")) is None


def test_the_copy_of_a_blank_table_reads_as_no_rows(tmp_path):
    table = tmp_path / "C.rare.vep1.de_novo.results.tsv"
    table.write_text("\n")
    copy = datagen.write_parquet_copy(table)
    assert pl.read_parquet_schema(copy) == {}
    assert sample_counts.read_cohort_wombat(table) is None
    assert sample_counts.scan_cohort_wombat(table, [], ["sample"], ["."]) is None


def test_a_wombat_header_need_not_start_with_chrom(tmp_path):
    # pywombat's acmg_* columns come first in tables written since its ACMG
    # release: still a header, not a headerless table borrowing one.
    table = datagen.write_tsv(
        tmp_path / "C.rare.vep1.de_novo.results.tsv",
        ["acmg_freq", "#CHROM", "POS", "REF", "ALT", "sample"],
        [["absent", "chr1", "100", "A", "G", "S1"]],
    )
    df = sample_counts.read_cohort_wombat(table, infer_schema_length=0)
    assert df.columns[:2] == ["acmg_freq", "#CHROM"]
    assert sample_counts.count_variants_per_sample(table) == {"S1": 1}


def test_search_reads_a_source_once_until_it_changes(tables):
    table = _demo(tables) / "wombat" / "DEMO.rare.vep1.default.results.tsv"
    sf = {"file_path": table, "vep_config": "vep1", "wombat_config": "default"}
    first = search_rows.load_wombat_source(tables, None, sf)
    assert search_rows.load_wombat_source(tables, None, sf) is first
    # A copy published since is a change: read again, from the copy
    datagen.add_parquet_copies(tables)
    again = search_rows.load_wombat_source(tables, None, sf)
    assert again is not first
    _same(first, again)
