"""Build a small synthetic data directory and reference bundle for the tests.

CI has no access to the real data mount, so everything the app reads is
generated here in the formats the pipelines write. The contents are chosen to
exercise the traps found so far:

- family IDs that are numeric for most rows and not for one (``AU-X-1``), the
  case that made polars type ``family_id`` as an integer;
- a pedigree with a header and one without, and float-stringified codes;
  per-family pedigrees are headerless, as the pipeline writes them;
- a cohort directory without a pedigree and one whose pedigree is unreadable;
- a sharded ``families/`` tree;
- two filter-tag variants of one bundle, ``dp6gq15`` and ``dp10gq20``, each
  with admixture proportions (``Q.tsv``);
- a trio whose child has elevated ROH and whose parents are related, so the
  role-dependent ROH wording has something to hide;
- ExpansionHunter tables with a child's expansion above both parents, an AR
  carrier, a male's single chrX allele, a ``LowDepth`` call and a locus with no
  thresholds; family 1002 has no STR results at all;
- a GeneTrek snapshot cache with a renamed gene (``KIAA1109`` -> ``BLTP1``), an
  alias shared by two genes, versioned lists and a gene whose sources disagree
  on its mode of inheritance; and Wombat rows for each MOI verdict;
- CNV coverage bigWigs for the 1001 trio, the carrier halved over its
  WisecondorX loss, a control panel (inside DEMO itself) with a masked stretch
  and PAR-aware sex groups, reached through a compute-cluster
  ``cnv_panel_dir``; and a reference-free CRAM for S3 with one of each read
  signature, split reads and a soft-clip cluster at the loss's breakpoints;
- sample QC (somalier) tables for 1001 and AU-X-1 and the DEMO cohort: S1 is
  not S3's father, S3 is contaminated, S5 reads XXY, S6 is male in the data
  but female in the pedigree, and S2 is related to S5 across families; 1002
  has none. ``validations/sampleqc.tsv`` acknowledges two of them: S6's sex
  (explained) and the S2-S5 relatedness, whose note names a relationship; an
  earlier acknowledgement of S3's contamination was withdrawn.
"""

import gzip
import hashlib
import json
import os
import shutil
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

from genetics_viz.utils.sharding import compute_shard_prefix

BUNDLE = "1.1.0"
TAGS = ("dp6gq15", "dp10gq20")
REGIONS = ("EUR", "CSA")

#: (FID, IID, father, mother, sex, phenotype)
DEMO_PEDIGREE: List[Sequence[str]] = [
    ("1001", "S1", "0", "0", "1", "1"),
    ("1001", "S2", "0", "0", "2", "1"),
    ("1001", "S3", "S1", "S2", "1", "2"),
    ("1002", "S4", "0", "0", "2.0", "-9.0"),
    ("AU-X-1", "S5", "-9", "", "1", "2"),
    ("AU-X-1", "S6", "S5", "0", "2", "1"),
]

FROH_COLUMNS = [
    "IID", "region", "af_source", "call_rate", "qc_pass", "nroh", "sroh_mb",
    "nroh_1.5mb", "largest_roh_mb", "largest_roh_cm", "froh_0.5mb", "froh_1.5mb",
    "froh_5mb", "froh_10mb", "f_short", "f_intermediate", "f_long", "ref_group",
    "ref_n", "pct_froh_1.5mb", "pct_f_short", "pct_f_intermediate", "pct_f_long",
    "ref_median_froh_1.5mb", "homozygosity_pattern", "froh_category",
    "upd_candidate_chrom", "father", "mother", "parents_kinship", "expected_f",
]  # fmt: skip

METRICS = [
    "nroh", "sroh_mb", "nroh_1.5mb", "largest_roh_mb", "largest_roh_cm",
    "froh_0.5mb", "froh_1.5mb", "froh_5mb", "froh_10mb", "f_short",
    "f_intermediate", "f_long",
]  # fmt: skip

TRAITS = ("height_test", "bmi_test")


def write_tsv(
    path: Path, header: Sequence[str], rows: Iterable[Sequence], gz: bool = False
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = (
        "\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows)
    )
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def family_dir(data: Path, fid: str) -> Path:
    s1, s2 = compute_shard_prefix(fid)
    return data / "families" / s1 / s2 / fid


def sample_dir(data: Path, sid: str) -> Path:
    s1, s2 = compute_shard_prefix(sid)
    return data / "samples" / s1 / s2 / sid


# ---------------------------------------------------------------------------
# Reference bundle
# ---------------------------------------------------------------------------


def build_reference(root: Path) -> Path:
    """``<root>/v1.1.0/bundle`` with PCA labels and the ROH tier."""
    bundle = root / f"v{BUNDLE}" / "bundle"
    pcs_rows, froh_rows = [], []
    for r, region in enumerate(REGIONS):
        for i in range(30):
            iid = f"REF_{region}_{i}"
            pcs_rows.append(
                [iid, round(r * 0.05 + i * 0.001, 5), round(-r * 0.03 + i * 0.0005, 5),
                 0.001 * i, -0.001 * i, f"POP{region}", region]
            )  # fmt: skip
            short = 0.03 + 0.0005 * i + (0.02 if region == "CSA" else 0)
            inter = 0.002 + 0.0002 * i
            long = 0.0 if i < 25 else 0.004 * (i - 24)
            froh = inter + long
            froh_rows.append(
                [iid, f"POP{region}", region, region, 150, 120.5, 9, 4.2, 6.1,
                 short + froh, froh, long, long, short, inter, long]
            )  # fmt: skip
    write_tsv(
        bundle / "labels" / "reference_pcs.tsv.gz",
        ["IID", "PC1", "PC2", "PC3", "PC4", "population", "region"],
        pcs_rows,
        gz=True,
    )
    write_tsv(
        bundle / "roh" / "reference_froh.tsv.gz",
        ["IID", "population", "region", "af_source", *METRICS],
        froh_rows,
        gz=True,
    )
    write_tsv(
        bundle / "roh" / "hotspots.tsv.gz",
        ["group", "chrom", "start", "end", "max_freq"],
        [("ALL", "1", 45300000, 46200000, 0.36), ("EUR", "2", 1000000, 1300000, 0.3)],
        gz=True,
    )
    return root


# ---------------------------------------------------------------------------
# Per-family results
# ---------------------------------------------------------------------------


def _froh_row(iid: str, father: str, mother: str, elevated: bool) -> List:
    if elevated:
        values = dict(froh=0.105, short=0.035, inter=0.012, long=0.093, cat="second-degree-like",
                      pattern="recent", pct=96.5, kin=0.07)  # fmt: skip
    else:
        values = dict(froh=0.008, short=0.04, inter=0.006, long=0.0, cat="none",
                      pattern="typical", pct=45.0, kin=None)  # fmt: skip
    kin = "NA" if values["kin"] is None else values["kin"]
    return [
        iid, "EUR", "EUR", 0.999, "true", 140, 120.0, 8, 73.8 if elevated else 4.0,
        40.1 if elevated else 2.0, values["short"] + values["froh"], values["froh"],
        values["long"], values["long"], values["short"], values["inter"], values["long"],
        "EUR", 30, values["pct"], 50.0, 40.0, 96.0 if elevated else 44.0, 0.007,
        values["pattern"], values["cat"], ".", father, mother, kin, kin,
    ]  # fmt: skip


def build_family_results(
    data: Path, fid: str, members: Sequence[Sequence[str]]
) -> None:
    """The family pedigree, ancestry (two tags) and ROH (one tag) results."""
    fdir = family_dir(data, fid)
    fdir.mkdir(parents=True, exist_ok=True)
    (fdir / f"{fid}.pedigree.tsv").write_text(
        "".join("\t".join(m) + "\n" for m in members)
    )
    for tag in TAGS:
        prefix = fdir / "ancestry" / f"{fid}.apgs_b{BUNDLE}_{tag}"
        write_tsv(
            Path(f"{prefix}.pcs.tsv"),
            ["IID", *[f"PC{i}" for i in range(1, 21)]],
            [[m[1], *[0.01 * (k + 1) for k in range(20)]] for m in members],
        )
        write_tsv(
            Path(f"{prefix}.ancestry.tsv"),
            ["IID", "region", "population", "region_confidence", "population_confidence",
             "mean_knn_distance", "nearest_reference_distance", "local_reference_density",
             "is_outlier"],
            [[m[1], "EUR", "POPEUR", 0.98, 0.9, 0.01, 0.005, 12.0, "False"] for m in members],
        )  # fmt: skip
        write_tsv(
            Path(f"{prefix}.pgs_zscore.tsv"),
            ["IID", *TRAITS],
            [[m[1], 0.5, "nan"] for m in members],
        )
        write_tsv(
            Path(f"{prefix}.Q.tsv"),
            ["IID", "snp_coverage", *REGIONS],
            [[m[1], 0.99, 0.8, 0.2] for m in members],
        )

    rprefix = fdir / "roh" / f"{fid}.apgs_b{BUNDLE}_{TAGS[0]}"
    children = {m[1] for m in members if m[2] not in ("0", "-9", "")}
    write_tsv(
        Path(f"{rprefix}.froh.tsv"),
        FROH_COLUMNS,
        [_froh_row(m[1], m[2] if m[2] not in ("0", "") else ".", m[3] if m[3] not in ("0", "") else ".",
                   elevated=m[1] in children) for m in members],
    )  # fmt: skip
    write_tsv(
        Path(f"{rprefix}.roh.tsv"),
        ["IID", "chrom", "start", "end", "length_mb", "length_cm", "n_sites", "quality",
         "roh_class", "hotspot_group", "hotspot_fraction", "hotspot_fraction_pooled"],
        [[m[1], "chr2", 1000001, 9000000, 8.0, 12.0, 4000, 90, "long", "EUR", 0.0, 0.0]
         for m in members],
    )  # fmt: skip
    write_tsv(
        Path(f"{rprefix}.roh_genes.tsv"),
        ["IID", "chrom", "roh_start", "roh_end", "roh_length_mb", "roh_length_cm", "roh_class",
         "gene", "gene_id", "gene_start", "gene_end", "gene_fraction_in_roh",
         "gene_hotspot_fraction", "hotspot_group"],
        [[m[1], "chr2", 1000001, 9000000, 8.0, 12.0, "long", "GENEA", "ENSG0001", 2000000,
          2100000, 1.0, 0.0, "EUR"] for m in members],
    )  # fmt: skip
    if len(members) > 1:
        ids = [m[1] for m in members]
        pairs = [(a, b) for i, a in enumerate(ids) for b in ids[i + 1 :]]
        parents = {(m[2], m[3]) for m in members}

        def phi(a: str, b: str) -> float:
            return 0.07 if (a, b) in parents or (b, a) in parents else 0.25

        write_tsv(
            Path(f"{rprefix}.kinship.tsv"),
            ["IID1", "IID2", "n_sites", "ibs0", "kinship"],
            [[a, b, 1040000, 0.0001, phi(a, b)] for a, b in pairs],
        )


# ---------------------------------------------------------------------------
# Cohorts
# ---------------------------------------------------------------------------


def build_cohort_results(
    cohort_dir: Path, name: str, pedigree: Sequence[Sequence[str]]
) -> None:
    """Cohort-level ancestry and ROH tables, with the extra ``family_id`` column."""
    for tag in TAGS:
        prefix = cohort_dir / "ancestry" / f"{name}.apgs_b{BUNDLE}_{tag}"
        write_tsv(
            Path(f"{prefix}.pcs.tsv"),
            ["IID", *[f"PC{i}" for i in range(1, 21)], "family_id"],
            [[m[1], *[0.01 * (k + 1) for k in range(20)], m[0]] for m in pedigree],
        )
        write_tsv(
            Path(f"{prefix}.ancestry.tsv"),
            ["IID", "region", "population", "region_confidence", "population_confidence",
             "mean_knn_distance", "nearest_reference_distance", "local_reference_density",
             "is_outlier", "family_id"],
            [[m[1], "EUR", "POPEUR", 0.98, 0.9, 0.01, 0.005, 12.0, "False", m[0]] for m in pedigree],
        )  # fmt: skip
        write_tsv(
            Path(f"{prefix}.pgs_zscore.tsv"),
            ["IID", *TRAITS, "family_id"],
            [[m[1], 0.1 * i, "nan", m[0]] for i, m in enumerate(pedigree)],
        )
        write_tsv(
            Path(f"{prefix}.Q.tsv"),
            ["IID", "snp_coverage", *REGIONS, "family_id"],
            [[m[1], 0.99, 0.8, 0.2, m[0]] for m in pedigree],
        )
    rprefix = cohort_dir / "roh" / f"{name}.apgs_b{BUNDLE}_{TAGS[0]}"
    children = {m[1] for m in pedigree if m[2] not in ("0", "-9", "")}
    write_tsv(
        Path(f"{rprefix}.froh.tsv"),
        [*FROH_COLUMNS, "family_id"],
        [
            [*_froh_row(m[1], ".", ".", elevated=m[1] in children), m[0]]
            for m in pedigree
        ],
    )
    write_tsv(
        Path(f"{rprefix}.roh_genes.tsv"),
        ["IID", "chrom", "roh_start", "roh_end", "roh_length_mb", "roh_length_cm", "roh_class",
         "gene", "gene_id", "gene_start", "gene_end", "gene_fraction_in_roh",
         "gene_hotspot_fraction", "hotspot_group", "family_id"],
        [[m[1], "chr2", 1000001, 9000000, 8.0, 12.0, "long", "GENEA", "ENSG0001", 2000000,
          2100000, 1.0, 0.0, "EUR", m[0]] for m in pedigree if m[1] in children],
    )  # fmt: skip
    write_tsv(
        Path(f"{rprefix}.roh_windows.tsv"),
        ["group", "chrom", "start", "end", "n_founders_in_roh", "n_founders", "freq"],
        [("ALL", "chr1", 45300000, 45400000, 2, 4, 0.5), ("ALL", "chr1", 45400000, 45500000, 1, 4, 0.25),
         ("EUR", "chr2", 1000000, 1100000, 1, 4, 0.25)],
    )  # fmt: skip


def build_state(
    cohort_dir: Path, name: str, pedigree_file: Path, params_file: Path
) -> None:
    def sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    record = {
        "status": "success",
        "run_id": "run-1",
        "started_at": "2026-10-01T10:00:00+00:00",
        "finished_at": "2026-10-01T12:30:00+00:00",
        "cohort_name": name,
        "pipeline": {"version": "1.2.0", "revision": "main", "commit_id": "abcdef1234567"},
        "pedigree": {"path": "/pasteur/x.tsv", "sha256": sha(pedigree_file), "families": 3, "individuals": 6},
        "params_file": {"path": "/pasteur/x.yml", "sha256": sha(params_file)},
        "steps_requested": ["ancestry", "roh"],
        "completion_measured": "before_run",
        "completion": {"ancestry": {"done": 3, "total": 3, "pct": 100.0}, "roh": None},
    }  # fmt: skip
    (cohort_dir / ".ghfc-ngs.state.json").write_text(
        json.dumps({"schema_version": 1, "cohort_name": name, "last_run": record,
                    "last_successful_run": record, "history": [record]})
    )  # fmt: skip


# ---------------------------------------------------------------------------
# Short tandem repeats (ExpansionHunter)
# ---------------------------------------------------------------------------

EH_LABEL = "jmsa50"

#: eh_family_table's COLUMNS, in order.
EH_COLUMNS = [
    "family_id", "sample", "father", "mother", "sex", "phenotype",
    "locus", "chrom", "pos", "end", "motif", "ref_units", "filter", "genotype",
    "allele1", "allele2", "allele1_ci", "allele2_ci",
    "allele1_support", "allele2_support",
    "allele1_spanning", "allele2_spanning", "allele1_flanking", "allele2_flanking",
    "allele1_inrepeat", "allele2_inrepeat", "locus_coverage",
    "disease", "inheritance", "normal_max", "intermediate_min", "pathogenic_min",
    "allele1_class", "allele2_class", "status", "parents_max_allele",
    "premutation_min", "report", "read_length", "allele1_confidence",
    "allele2_confidence", "severity",
]  # fmt: skip

#: locus -> (chrom, pos, end, motif, ref_units, disease, inheritance,
#: normal_max, intermediate_min, premutation_min, pathogenic_min, report);
#: "." where the catalog has none.
EH_LOCI = {
    "AFF3": ("chr2", 100104799, 100104822, "GCC", 8, ".", ".", ".", ".", ".", ".", "."),
    "HTT": ("chr4", 3074876, 3074933, "CAG", 19, "Huntington disease", "AD", 26, 27,
            ".", 36, "flag"),
    "FXN": ("chr9", 69037286, 69037304, "GAA", 6, "Friedreich ataxia", "AR", 30, ".",
            ".", 70, "flag"),
    "TCF4": ("chr18", 55586155, 55586227, "CTG", 25, "Fuchs dystrophy", "AD", 40, ".",
             ".", 50, "risk"),
    "ARX_2": ("chrX", 25013529, 25013565, "NGC", 12, "DEE1", "XLR", 12, ".", ".", 20,
              "flag"),
    "FMR1": ("chrX", 147912050, 147912110, "CGG", 20, "Fragile X", "XLD", 40, 41, 55,
             201, "flag"),
}  # fmt: skip

#: (sample, locus) -> (allele1, allele2, support1, support2) where it differs
#: from the default: 10 and 12 units, spanning (one allele on a male's chrX).
#: HTT in S3 is pathogenic (high), FMR1 in S2 a premutation (medium), FXN in
#: S2 a carrier and TCF4 in S5 a risk allele (info). ARX_2 in S6 is pathogenic
#: but of low confidence at a GCN motif with no spanning read (medium).
EH_CALLS = {
    ("S3", "HTT"): (18, 40, "SPANNING", "SPANNING"),
    ("S2", "FXN"): (8, 120, "SPANNING", "INREPEAT"),
    ("S2", "FMR1"): (30, 60, "SPANNING", "INREPEAT"),
    ("S5", "TCF4"): (14, 60, "SPANNING", "INREPEAT"),
    ("S6", "AFF3"): (9, 31, "SPANNING", "FLANKING"),
    ("S6", "ARX_2"): (12, 22, "SPANNING", "FLANKING"),
}

#: Read length per family, from the members' ExpansionHunter JSON: AU-X-1 is
#: an older 100 bp genome.
EH_READ_LENGTH = {"1001": 150, "AU-X-1": 100}

_SEX = {"1": "male", "2": "female"}
_PHENO = {"1": "unaffected", "2": "affected"}


def _eh_class(count, normal, inter, premut, patho) -> str:
    if normal == "." and inter == "." and premut == "." and patho == ".":
        return "."
    if patho != "." and count >= patho:
        return "pathogenic"
    if premut != "." and count >= premut:
        return "premutation"
    if inter != "." and count >= inter:
        return "intermediate"
    if normal == "." or count <= normal:
        return "normal"
    return "above_normal"


def _eh_confidence(count, cls, spanning, inrepeat, motif, ref, patho, length) -> str:
    """eh_family_table's confidence of one allele past normal."""
    if count == "." or cls in (".", "normal"):
        return "."
    span = length - 20
    if "N" in motif or count * len(motif) <= span:
        return "ok" if spanning >= 2 else "low"
    if ref * len(motif) > span and patho != "." and patho * len(motif) < 2 * length:
        return "low"
    return "ok" if inrepeat >= 3 else "low"


def _eh_severity(status, confidences, report) -> str:
    """eh_family_table's severity of a row."""
    rank = {"pathogenic": 0, "premutation": 1, "intermediate": 2, "carrier": 2}.get(
        status
    )
    if rank is None:
        return "."
    if report == "risk":
        rank = 2
    if "low" in confidences:
        rank += 1
    return ("high", "medium", "info")[min(rank, 2)]


def _eh_rows(fid: str, members: Sequence[Sequence[str]]) -> List[List]:
    """One row per locus and member, as eh_family_table writes them."""
    ids = {m[1] for m in members}
    rows: List[List] = []
    longest: Dict = {}
    length = EH_READ_LENGTH.get(fid, 150)
    for locus, spec in EH_LOCI.items():
        chrom, pos, end, motif, ref, disease, inh, n, i, pm, p, report = spec
        for m in members:
            sid, sex = m[1], _SEX.get(m[4].split(".")[0], ".")
            a1, a2, s1, s2 = EH_CALLS.get(
                (sid, locus), (10, 12, "SPANNING", "SPANNING")
            )
            single = chrom == "chrX" and sex == "male"
            if single:
                a1, a2, s2 = a2, ".", "."
            classes = [_eh_class(a, n, i, pm, p) if a != "." else "." for a in (a1, a2)]
            ranked = [c for c in classes if c != "."]
            if not ranked:
                status = "."
            elif inh == "AR" and len(ranked) == 2 and ranked.count("pathogenic") == 1:
                status = "carrier"
            else:
                order = ["normal", "above_normal", "intermediate", "premutation",
                         "pathogenic"]  # fmt: skip
                status = max(ranked, key=order.index)
            father = m[2] if m[2] in ids else "."
            mother = m[3] if m[3] in ids else "."
            parents = [
                longest[(x, locus)] for x in (father, mother) if (x, locus) in longest
            ]
            low = sid == "S6" and locus == "ARX_2"
            # (spanning, in-repeat) reads of each allele
            reads = [(12, 0)]
            if a2 != ".":
                reads.append(
                    (9 if s2 == "SPANNING" else 0, 4 if s2 == "INREPEAT" else 0)
                )
            reads.append((0, 0))
            confidences = [
                _eh_confidence(a, c, r[0], r[1], motif, ref, p, length)
                if inh != "."
                else "."
                for a, c, r in zip((a1, a2), classes, reads)
            ]
            severity = _eh_severity(status, confidences, report) if inh != "." else "."
            rows.append([
                fid, sid, father, mother, sex, _PHENO.get(m[5].split(".")[0], "."),
                locus, chrom, pos, end, motif, ref, "LowDepth" if low else "PASS",
                "1" if single else "0/1",
                a1, a2, f"{a1}-{a1}", "." if a2 == "." else f"{a2}-{a2 + 3}", s1, s2,
                reads[0][0], 0 if a2 == "." else reads[1][0], 30,
                0 if a2 == "." else 28, 0, 0 if a2 == "." else reads[1][1],
                8.5 if low else 31.2, disease, inh, n, i, p, classes[0], classes[1],
                status, max(parents) if parents else ".", pm, report, length,
                confidences[0], confidences[1], severity,
            ])  # fmt: skip
            longest[(sid, locus)] = max(a for a in (a1, a2) if a != ".")
    return rows


def build_str_results(
    data: Path, fid: str, members: Sequence[Sequence[str]]
) -> List[List]:
    """A family's ExpansionHunter table and one REViewer image. Returns the rows."""
    rows = _eh_rows(fid, members)
    write_tsv(
        family_dir(data, fid)
        / "str"
        / "expansionhunter"
        / f"{fid}.{EH_LABEL}.genotypes.tsv",
        EH_COLUMNS,
        rows,
    )
    for m in members:
        sdir = sample_dir(data, m[1]) / "str" / "expansionhunter"
        write_tsv(sdir / f"{m[1]}.{EH_LABEL}.vcf", ["#CHROM"], [])
        # EXPANSIONHUNTER_REVIEWER: a metrics table for every member, an image
        # for flagged genotypes only. S2's flagged FXN is left undrawn.
        rdir = sdir / "reviewer"
        write_tsv(
            rdir / f"{m[1]}.{EH_LABEL}.metrics.tsv",
            ["VariantId", "Genotype", "AlleleDepth"],
            [],
        )
        if m[1] == "S3":
            (rdir / f"S3.{EH_LABEL}.HTT.svg").write_text(
                '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"/>'
            )
    return rows


def build_cohort_str_results(cohort_dir: Path, name: str, rows: List[List]) -> None:
    """eh_cohort_merge's three tables, from the families' rows."""
    col = {c: k for k, c in enumerate(EH_COLUMNS)}

    def longest(r):
        return max(a for a in (r[col["allele1"]], r[col["allele2"]]) if a != ".")

    founders = [r for r in rows if r[col["father"]] == "." and r[col["mother"]] == "."]
    by_locus: Dict[str, List[int]] = {}
    for r in founders:
        by_locus.setdefault(r[col["locus"]], []).append(longest(r))

    def pct(r):
        values = by_locus[r[col["locus"]]]
        return round(100 * sum(v <= longest(r) for v in values) / len(values), 1)

    edir = cohort_dir / "str" / "expansionhunter"
    write_tsv(
        edir / f"{name}.{EH_LABEL}.genotypes.tsv",
        [*EH_COLUMNS, "cohort_percentile"],
        [[*r, pct(r)] for r in rows],
    )
    loci_rows = []
    statuses = ("pathogenic", "premutation", "carrier", "intermediate", "above_normal")
    severities = ("high", "medium", "info")
    for locus, spec in EH_LOCI.items():
        chrom, pos, end, motif, _ref, disease, inh, n, i, pm, p, report = spec
        values = sorted(by_locus[locus])
        mine = [r for r in rows if r[col["locus"]] == locus]
        count = {s: sum(r[col["status"]] == s for r in mine) for s in statuses}
        count.update(
            {s: sum(r[col["severity"]] == s for r in mine) for s in severities}
        )
        loci_rows.append([
            locus, chrom, pos, end, motif, disease, inh, n, i, pm, p, report, len(mine),
            len(values), values[len(values) // 2], values[-1], values[-1], values[-1],
            values[-1], *(count[s] for s in statuses + severities),
            sum(r[col["filter"]] != "PASS" for r in mine),
        ])  # fmt: skip
    write_tsv(
        edir / f"{name}.{EH_LABEL}.loci.tsv",
        ["locus", "chrom", "pos", "end", "motif", "disease", "inheritance", "normal_max",
         "intermediate_min", "premutation_min", "pathogenic_min", "report",
         "n_samples", "n_founders", "founders_median", "founders_p95", "founders_p99",
         "founders_p99.9", "founders_max", *(f"n_{s}" for s in statuses + severities),
         "n_not_pass"],
        loci_rows,
    )  # fmt: skip
    write_tsv(
        edir / f"{name}.{EH_LABEL}.flags.tsv",
        [*EH_COLUMNS, "cohort_percentile", "founders_median", "founders_p99.9",
         "founders_max"],
        [[*r, pct(r), 10, 12, 12] for r in rows
         if r[col["severity"]] in ("high", "medium")],
    )  # fmt: skip


# WisecondorX's cohort aberrations: one robust loss, one robust gain.
WCX_COLUMNS = [
    "chr", "start", "end", "ratio", "zscore", "type", "source", "barcode",
    "genic_symbol", "genic_ensg", "exonic_symbol", "exonic_ensg", "family_id",
]  # fmt: skip
WCX_ROWS = [
    ["chr2", 165114001, 165316000, -1.0329, -9.6, "primary", "loss", "S3", "SCN2A",
     "ENSG00000136531", "SCN2A", "ENSG00000136531", "1001"],
    ["chr2", 200000001, 200500000, 0.4939, 6.0, "primary", "gain", "S6", "", "", "",
     "", "AU-X-1"],
]  # fmt: skip


def build_data_dir(root: Path) -> Path:
    """The whole synthetic data directory. Returns its path."""
    data = root / "data"
    cohorts = data / "cohorts"

    demo = cohorts / "DEMO"
    pedigree_file = write_tsv(
        demo / "DEMO.pedigree.tsv",
        ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"],
        DEMO_PEDIGREE,
    )
    params_file = demo / "DEMO.params.yml"
    params_file.write_text(
        "# test params\ncohort_name: DEMO\nsteps:\n  - ancestry\n  - roh\n"
        f"cnv_panel_dir: {CNV_PANEL_CLUSTER_PATH}\n"
    )
    build_state(demo, "DEMO", pedigree_file, params_file)
    build_cohort_results(demo, "DEMO", DEMO_PEDIGREE)
    write_tsv(
        demo / "svs" / "wisecondorx" / "DEMO_aberrations.bed", WCX_COLUMNS, WCX_ROWS
    )

    # Same data without a header line.
    nohead = cohorts / "NOHEAD"
    nohead.mkdir(parents=True)
    (nohead / "NOHEAD.pedigree.tsv").write_text(
        "".join("\t".join(r) + "\n" for r in DEMO_PEDIGREE[:3])
    )

    (cohorts / "EMPTY").mkdir()  # no pedigree at all
    broken = cohorts / "BROKEN"
    broken.mkdir()
    (broken / "BROKEN.pedigree.tsv").write_text("only_one_column\nvalue\n")

    by_family: Dict[str, List[Sequence[str]]] = {}
    for row in DEMO_PEDIGREE:
        by_family.setdefault(row[0], []).append(row)
    str_rows: List[List] = []
    for fid, members in by_family.items():
        build_family_results(data, fid, members)
        if fid != "1002":
            str_rows += build_str_results(data, fid, members)
    build_cohort_str_results(demo, "DEMO", str_rows)
    # The family's own WisecondorX calls, for its SVs tab.
    write_tsv(
        family_dir(data, "1001")
        / "svs"
        / "wisecondorx"
        / "1001_aberrations.annotated.bed",
        WCX_COLUMNS,
        [r for r in WCX_ROWS if r[-1] == "1001"],
    )
    build_cohort_qc_results(
        demo,
        "DEMO",
        [build_qc_results(data, fid, by_family[fid]) for fid in QC_FAMILIES],
    )
    build_qc_acks(data)
    build_wombat_results(data)
    build_cnv_results(data, demo)
    build_vedette_results(data)
    return data


# ---------------------------------------------------------------------------
# GeneTrek snapshot and Wombat results
# ---------------------------------------------------------------------------

GENETREK_RELEASE = "test-release"

#: GeneTrek's field list, trimmed to what the app reads, in the API's shape.
GENETREK_FIELDS: List[Dict] = [
    {"name": "hgnc_symbol", "category": "Gene identity", "value_type": "string", "id_type": "symbol"},
    {"name": "hgnc_name", "category": "Gene identity", "value_type": "string"},
    {"name": "hgnc_prev_symbol", "category": "Gene identity", "value_type": "string"},
    {"name": "hgnc_alias_symbol", "category": "Gene identity", "value_type": "string"},
    {"name": "ensg", "category": "Gene identity", "value_type": "string", "id_type": "ensg"},
    {"name": "loeuf", "category": "Constraint", "value_type": "float"},
    {"name": "eagle_score", "category": "Gene lists", "value_type": "categorical"},
    {"name": "37365347_autism_or", "category": "Publications", "visibility": "hidden",
     "value_type": "float"},
    {"name": "gtex_v11_brain_max_tpm", "category": "Expression", "value_type": "float"},
    {"name": "hc_ndd_v7", "fullname": "High-confidence NDD v7", "category": "Gene lists",
     "subcategory": "GeneTrek", "visibility": "primary", "value_type": "boolean",
     "aliases": ["hc_ndd"], "n_genes": 3, "description": "High-confidence NDD genes"},
    {"name": "hc_ndd_v6", "fullname": "High-confidence NDD v6", "category": "Gene lists",
     "subcategory": "GeneTrek", "visibility": "secondary", "value_type": "boolean",
     "n_genes": 2},
    {"name": "sfari_1", "fullname": "SFARI 1", "category": "Gene lists",
     "subcategory": "Autism", "visibility": "secondary", "value_type": "boolean",
     "aliases": [], "n_genes": 1},
    {"name": "constraint", "fullname": "Constrained genes", "category": "Constraint",
     "visibility": "primary", "value_type": "boolean", "n_genes": 2,
     "derived_from": ["loeuf"]},
    {"name": "syngo", "fullname": "SynGO", "category": "Function",
     "visibility": "primary", "value_type": "boolean", "n_genes": 1},
    {"name": "inheritance", "fullname": "Mode of inheritance", "category": "Inheritance",
     "value_type": "categorical"},
    {"name": "inheritance_panelapp_t", "fullname": "Mode of inheritance from PanelApp",
     "category": "Inheritance", "value_type": "categorical"},
]  # fmt: skip

#: symbol, name, prev, alias, ensg, loeuf, eagle, hc7, hc6, sfari, constraint,
#: syngo, inheritance, inheritance_panelapp
GENETREK_GENES: List[Sequence] = [
    ("SHANK3", "SH3 and ankyrin 3", None, "PROSAP2", "ENSG00000251322", 0.36, "Definitive",
     True, True, True, True, True, "Autosomal Dominant", "Autosomal or pseudoautosomal dominant"),
    ("BLTP1", "bridge-like lipid transfer 1", "KIAA1109", None, "ENSG00000138688", 0.62, None,
     True, True, False, False, False, "Autosomal Recessive", None),
    ("XRG", "an X-linked recessive gene", None, None, "ENSG00000000001", None, None,
     True, False, False, False, False, "X-linked Recessive", None),
    ("ARONLY", "a recessive gene", None, "SHARED", "ENSG00000000002", 0.9, None,
     False, False, False, True, False, "Autosomal Recessive", None),
    ("BOTH", "dominant in one source", None, "SHARED", "ENSG00000000003", 0.9, None,
     False, False, False, False, False, "Autosomal Recessive", "Autosomal or pseudoautosomal dominant"),
    ("PLAIN", "in no set", None, None, "ENSG00000000004", None, None,
     False, False, False, False, False, None, None),
]  # fmt: skip


def genetrek_frame():
    """GeneTrek's table for the genes above, typed as the API's parquet is."""
    import polars as pl

    names = [
        "hgnc_symbol", "hgnc_name", "hgnc_prev_symbol", "hgnc_alias_symbol", "ensg",
        "loeuf", "eagle_score", "hc_ndd_v7", "hc_ndd_v6", "sfari_1", "constraint",
        "syngo", "inheritance", "inheritance_panelapp_t",
    ]  # fmt: skip
    df = pl.DataFrame([list(g) for g in GENETREK_GENES], schema=names, orient="row")
    shank3 = pl.col("hgnc_symbol") == "SHANK3"
    return df.with_columns(
        pl.col("loeuf").cast(pl.Float32),
        # Values only GeneTrek's table holds, for SHANK3 alone.
        pl.when(shank3).then(pl.lit(24.4)).otherwise(None).alias("37365347_autism_or"),
        pl.when(shank3)
        .then(pl.lit(61.27))
        .otherwise(None)
        .alias("gtex_v11_brain_max_tpm"),
        pl.col("eagle_score", "inheritance", "inheritance_panelapp_t").cast(
            pl.Categorical
        ),
    )


def build_genetrek_cache(cache_dir: Path) -> Path:
    """The on-disk cache the app writes after a download."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    genetrek_frame().write_parquet(cache_dir / f"{GENETREK_RELEASE}.parquet")
    (cache_dir / "fields.json").write_text(
        json.dumps(
            {
                "release": GENETREK_RELEASE,
                "fetched_at": "2026-10-01T12:00:00",
                "fields": GENETREK_FIELDS,
            }
        )
    )
    return cache_dir


WOMBAT_COLUMNS = [
    "#CHROM", "POS", "REF", "ALT", "sample", "sex", "sample_gt", "father",
    "mother", "father_gt", "mother_gt", "VEP_Consequence", "VEP_SYMBOL",
    "VEP_Gene", "fafmax_faf95_max_genomes",
]  # fmt: skip

#: Family 1001's child S3 (male, affected; parents S1, S2 unaffected):
#: an AD de novo, an AR compound het in trans (one row under the gene's old
#: symbol), an X-linked recessive hemizygous call, an AR single het, and a
#: gene GeneTrek gives no mode.
WOMBAT_ROWS = [
    ("chr22", 50674000, "G", "A", "S3", "1", "0/1", "S1", "S2", "0/0", "0/0",
     "missense_variant", "SHANK3", "ENSG00000251322", 0.0),
    ("chr7", 32000000, "C", "T", "S3", "1", "0/1", "S1", "S2", "0/1", "0/0",
     "stop_gained", "KIAA1109", "ENSG00000138688", 0.0001),
    ("chr7", 32100000, "A", "G", "S3", "1", "0|1", "S1", "S2", "0/0", "0/1",
     "missense_variant", "BLTP1", "ENSG00000138688", 0.0002),
    ("chrX", 70000000, "T", "C", "S3", "1", "1/1", "S1", "S2", "0/0", "0/1",
     "missense_variant", "XRG", "ENSG00000000001", 0.0),
    ("chr1", 1000, "A", "C", "S3", "1", "0/1", "S1", "S2", "0/1", "0/0",
     "synonymous_variant", "ARONLY", "ENSG00000000002", 0.001),
    ("chr2", 2000, "G", "T", "S3", "1", "0/1", "S1", "S2", "0/0", "0/1",
     "missense_variant", "PLAIN", "ENSG00000000004", 0.001),
]  # fmt: skip

#: Transcript, ClinVar and gnomAD columns, as VEP and Wombat write them. Each
#: row above is the gene's MANE Select transcript; other rows get ``.``.
TRANSCRIPT_COLUMNS = [
    "VEP_Feature", "VEP_HGVSc", "VEP_HGVSp", "VEP_MANE_SELECT", "VEP_CANONICAL",
    "VEP_CLIN_SIG", "AF_joint",
]  # fmt: skip
_TRANSCRIPTS = {
    50674000: ("ENST00000710353.1", "ENST00000710353.1:c.3679G>A",
               "ENSP00000518234.1:p.Gly1227Arg", "NM_033517.1", "YES",
               "pathogenic", "."),
    1000: ("ENST00000000002.1", "ENST00000000002.1:c.10A>C",
           "ENSP00000000002.1:p.Leu4%3D", "NM_000002.1", "YES", ".", "1.2e-05"),
}  # fmt: skip
_NO_TRANSCRIPT = (".",) * len(TRANSCRIPT_COLUMNS)
WOMBAT_COLUMNS = [*WOMBAT_COLUMNS, *TRANSCRIPT_COLUMNS]
WOMBAT_ROWS = [r + _TRANSCRIPTS.get(r[1], _NO_TRANSCRIPT) for r in WOMBAT_ROWS]
#: The SHANK3 de novo again, on another transcript: Wombat writes one row per
#: transcript, and the family table merges them (``aggregate_by_variant``).
SHANK3_OTHER_TRANSCRIPT = WOMBAT_ROWS[0][: -len(TRANSCRIPT_COLUMNS)] + (
    "ENST00000445220.6", "ENST00000445220.6:c.3550G>A",
    "ENSP00000414728.2:p.Gly1184Arg", ".", ".", "pathogenic", ".",
)  # fmt: skip

#: pywombat's ``acmg_*`` columns, for the SHANK3 de novo (PP3 scored, de novo
#: and absent from gnomAD pointed at) and the KIAA1109 stop (a PVS1 candidate
#: with a second variant of the gene in trans).
ACMG_COLUMNS = [
    "acmg_freq", "acmg_pp3_bp4", "acmg_splice", "acmg_bp7", "acmg_pm4_bp3",
    "acmg_pvs1", "acmg_denovo", "acmg_partners", "acmg_ruleset", "acmg_criteria",
    "acmg_points_auto", "acmg_missing",
]  # fmt: skip
_ACMG_RULESET = "acmg-svi-2024.1/pywombat-1.9.1"
ACMG_ROWS = [
    ("absent", "PP3_Moderate:REVEL=0.81", ".", ".", ".", ".", "de_novo", ".",
     _ACMG_RULESET, "PP3_Moderate;de_novo", 2, "."),
    ("rare", ".", ".", ".", ".", "PVS1_candidate:exon=2/8", "inherited_paternal",
     "chr7:32100000:A:G(trans)", _ACMG_RULESET, "PVS1_candidate", 0, "."),
]  # fmt: skip


def build_wombat_results(data: Path) -> None:
    """Family 1001's Wombat tables (two configs) and the DEMO cohort's two."""
    wombat = family_dir(data, "1001") / "wombat"
    write_tsv(
        wombat / "1001.rare.vep1.annotated.default.tsv",
        WOMBAT_COLUMNS,
        [*WOMBAT_ROWS, SHANK3_OTHER_TRANSCRIPT],
    )
    # A second config, so the family page has a second Wombat sub-tab
    write_tsv(
        wombat / "1001.rare.vep1.annotated.strict.tsv",
        WOMBAT_COLUMNS,
        WOMBAT_ROWS[:2],
    )
    # A config with pywombat's ACMG evidence (utils/acmg_auto.py); the others
    # have none. Sorted last, so the other sub-tabs are unchanged.
    write_tsv(
        wombat / "1001.rare.vep1.annotated.with_acmg.tsv",
        [*WOMBAT_COLUMNS, *ACMG_COLUMNS],
        [row + acmg for row, acmg in zip(WOMBAT_ROWS[:2], ACMG_ROWS)],
    )
    # A de novo config: the sample QC of 1001 puts a warning above it. Sorted
    # after "default", so the first sub-tab is unchanged.
    write_tsv(
        wombat / "1001.rare.vep1.annotated.rare_denovo.tsv",
        WOMBAT_COLUMNS,
        WOMBAT_ROWS[:1],
    )
    write_tsv(
        data / "cohorts" / "DEMO" / "wombat" / "DEMO.rare.vep1.default.results.tsv",
        WOMBAT_COLUMNS,
        WOMBAT_ROWS,
    )
    write_tsv(
        data / "params" / "genesets" / "local_list.tsv",
        ["gene"],
        [("ARONLY",), ("PLAIN",)],
    )
    build_headerless_cohort_wombat(data)


def build_headerless_cohort_wombat(data: Path) -> Path:
    """DEMO's "strict" cohort table as several real cohorts' de novo tables are.

    The older ".annotated." name, and no header: a blank line, then the rows.
    Family 1001's "strict" table lends it its header. Part of the default data;
    returns the path for tests that rewrite it or its family file.
    """
    path = (
        data
        / "cohorts"
        / "DEMO"
        / "wombat"
        / "DEMO.rare.vep1.annotated.strict.results.tsv"
    )
    path.write_text(
        "\n" + "".join("\t".join(map(str, r)) + "\n" for r in WOMBAT_ROWS[:2])
    )
    return path


# ---------------------------------------------------------------------------
# CNV coverage, control panel and read evidence
# ---------------------------------------------------------------------------

CNV_TAG = "cov_b250q1"
CNV_BIN = 250
#: As a cohort's params file writes it: a path on the compute cluster.
CNV_PANEL_CLUSTER_PATH = "/pasteur/helix/projects/x/WGS/cohorts/DEMO/cnv_panel/v1"
CNV_CHROMS = {"chr2": 242193529, "chrX": 156040895, "chrY": 57227415}
#: Only these stretches are written: the whole grid would be millions of bins.
CNV_SPANS = {
    "chr2": (164_800_000, 165_700_000),
    "chrX": (2_700_000, 2_900_000),
    "chrY": (2_800_000, 2_900_000),
}
#: S3's WisecondorX loss (WCX_ROWS), and a stretch where the panel is unusable.
CNV_LOSS = (165_114_001, 165_316_000)
CNV_MASKED = (165_400_000, 165_410_000)
PAR1_END = 2_781_479
CNV_SEX = {"S1": "XY", "S2": "XX", "S3": "XY"}
#: About the fixture CRAM's depth outside the loss, so its read depth reads 2.
CNV_MEDIAN_DEPTH = 9.0
#: The reference-free CRAM decodes without it; the file only has to exist.
CRAM_REFERENCE = "cram_reference/GRCh38.fasta"


def _bigwig(path: Path, value_at) -> None:
    import pybigtools

    def entries():
        for chrom, (lo, hi) in CNV_SPANS.items():
            for start in range(lo, hi, CNV_BIN):
                value = value_at(chrom, start)
                if value is not None:
                    yield chrom, start, start + CNV_BIN, float(value)

    path.parent.mkdir(parents=True, exist_ok=True)
    pybigtools.open(str(path), "w").write(CNV_CHROMS, entries())


def _sample_value(sid: str):
    sex = CNV_SEX[sid]

    def value(chrom: str, start: int):
        if chrom == "chr2":
            in_loss = sid == "S3" and CNV_LOSS[0] <= start < CNV_LOSS[1]
            return 1.0 if in_loss else 2.0
        if chrom == "chrX":
            return 2.0 if sex == "XX" or start < PAR1_END else 1.0
        return 1.0 if sex == "XY" else 0.0

    return value


def _panel_value(group: str, stat: str):
    def value(chrom: str, start: int):
        if group == "autosomes" and chrom != "chr2":
            return None
        if group != "autosomes" and chrom == "chr2":
            return None
        if group == "XX" and chrom != "chrX":
            return None
        if stat == "mad":
            return 0.1
        if chrom == "chr2":
            return 0.4 if CNV_MASKED[0] <= start < CNV_MASKED[1] else 2.0
        if chrom == "chrX":
            return 2.0 if group == "XX" or start < PAR1_END else 1.0
        return 1.0

    return value


#: The corrected coverage and panel are the raw ones times this, so the copy
#: number is the same but a raw/corrected mix-up shows.
CNV_CORRECTED_SCALE = 1.1


def build_cnv_corrected(data: Path, demo: Path, samples=tuple(CNV_SEX)) -> None:
    """What cnv_coverage writes with cnv_cov_correct, and cnv_panel's v1c.

    Not part of the default bundle: tests that want it call it.
    """
    tag = CNV_TAG + "c"

    def scaled(value_at):
        def value(chrom, start):
            v = value_at(chrom, start)
            return None if v is None else v * CNV_CORRECTED_SCALE

        return value

    for sid in samples:
        cov = sample_dir(data, sid) / "coverage"
        _bigwig(cov / f"{sid}.{tag}.bw", scaled(_sample_value(sid)))
        (cov / f"{sid}.{tag}.json").write_text(
            json.dumps({"sample": sid, "tag": tag, "raw_tag": CNV_TAG, "bin": CNV_BIN})
        )
    raw = demo / "cnv_panel" / "v1"
    panel = demo / "cnv_panel" / "v1c"
    for group in ("autosomes", "XX", "XY"):
        for stat in ("median", "mad"):
            _bigwig(
                panel / f"panel.{tag}.{group}.{stat}.bw",
                scaled(_panel_value(group, stat)),
            )
    meta = json.loads((raw / "panel.json").read_text())
    meta.update(panel_version="1c", tag=tag)
    (panel / "panel.json").write_text(json.dumps(meta))


def cram_reference(root: Path) -> Path:
    return root / CRAM_REFERENCE


def build_cnv_results(data: Path, demo: Path) -> None:
    for sid in CNV_SEX:
        cov = sample_dir(data, sid) / "coverage"
        _bigwig(cov / f"{sid}.{CNV_TAG}.bw", _sample_value(sid))
        (cov / f"{sid}.{CNV_TAG}.json").write_text(
            json.dumps(
                {
                    "sample": sid,
                    "tag": CNV_TAG,
                    "bin": CNV_BIN,
                    "mapq": 1,
                    "autosomal_median_depth": CNV_MEDIAN_DEPTH,
                }
            )
        )

    panel = demo / "cnv_panel" / "v1"
    for group in ("autosomes", "XX", "XY"):
        for stat in ("median", "mad"):
            _bigwig(
                panel / f"panel.{CNV_TAG}.{group}.{stat}.bw", _panel_value(group, stat)
            )
    par = {
        "build": "GRCh38",
        "coordinates": "1-based inclusive",
        "chrX": {"PAR1": [10001, PAR1_END], "PAR2": [155701383, 156030895]},
        "chrY": {"PAR1": [10001, PAR1_END], "PAR2": [56887903, 57217415]},
    }
    (panel / "panel.json").write_text(
        json.dumps(
            {
                "panel_version": "1",
                "tag": CNV_TAG,
                "bin": CNV_BIN,
                "mapq": 1,
                "reference": "GRCh38.fasta",
                "source_cohort": "DEMO",
                "n_controls": {"autosomes": 6, "XX": 3, "XY": 3},
                "mad_scale": 1.0,
                "max_fit_mad": 0.3,
                "par": par,
                "expected_ploidy": {
                    "autosomes": 2,
                    "XX": {"chrX": 2},
                    "XY": {"chrX": {"non_par": 1, "par": 2}, "chrY": {"non_par": 1}},
                },
            }
        )
    )
    write_tsv(
        demo / "coverage" / f"DEMO.{CNV_TAG}.panel_v1.fit.tsv",
        ["family_id", "sample", "pedigree_sex", "coverage_sex", "fit_mad",
         "chrX_ratio", "chrY_ratio"],
        [["1001", "S1", "male", "XY", 0.12, 0.5, 0.5],
         ["1001", "S2", "female", "XX", 0.13, 1.0, 0.0],
         ["1001", "S3", "male", "XY", 0.41, 0.5, 0.5]],
    )  # fmt: skip

    ref = cram_reference(data.parent)
    ref.parent.mkdir(parents=True, exist_ok=True)
    ref.write_text(">chr2\nACGT\n")
    # Lengths as in the CRAM header, so htslib does not warn about them.
    ref.with_suffix(".fasta.fai").write_text(
        "".join(f"{c}\t{n}\t6\t4\t5\n" for c, n in CNV_CHROMS.items())
    )
    build_cram(sample_dir(data, "S3") / "sequences" / "S3.GRCh38_GIABv3.cram")


#: Signatures written at S3's loss: (name, kind, left start, right start).
CRAM_SIGNATURES = (
    # Fragments that fit the insert size across the junction (about 330 bp).
    [(f"del{i}", "deletion", CNV_LOSS[0] - 230 + 20 * i, CNV_LOSS[1] + 10 * i)
     for i in range(6)]
    + [(f"inv{i}", "inversion_pp", CNV_LOSS[0] - 600 + 30 * i, CNV_LOSS[1] - 300)
       for i in range(2)]
    + [("dup0", "duplication", CNV_LOSS[0] - 300, CNV_LOSS[0] + 100)]
)  # fmt: skip
CRAM_SPLITS = 2
CRAM_CLIPPED = 3
#: Reads with Vedette's small deletion in their CIGAR (VEDETTE_DEL).
CRAM_INREAD_DELS = 4
#: Concordant pairs every 22 bp over +-1.7 kb of each breakpoint, every other
#: one dropped inside the (heterozygous) loss: depth about 9x, halved inside.
CRAM_CONCORDANT_STEP = 22


def concordant_starts(side: int) -> List[int]:
    centre = CNV_LOSS[side]
    starts = []
    for i, pos in enumerate(range(centre - 1700, centre + 1700, CRAM_CONCORDANT_STEP)):
        inside = pos >= centre if side == 0 else pos + 350 <= centre
        if inside and i % 2:
            continue
        starts.append(pos)
    return starts


CRAM_CONCORDANT_LEFT = len(concordant_starts(0))
CRAM_CONCORDANT_PER_SIDE = 60


def build_cram(path: Path) -> None:
    """A reference-free CRAM: pairs of every class at both breakpoints."""
    import pysam

    read_len = 100
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": n} for c, n in CNV_CHROMS.items()]
        + [{"SN": "chr5", "LN": 181538259}],
    }
    chrom_id = {c: i for i, c in enumerate([*CNV_CHROMS, "chr5"])}
    reads: List = []

    def add(name, flag, chrom, pos, mate_chrom, mate_pos, tlen, cigar="100M",
            tags=(), mapq=60):  # fmt: skip
        reads.append((chrom_id[chrom], pos, name, flag, mate_chrom, mate_pos, tlen,
                      cigar, tags, mapq))  # fmt: skip

    def pair(name, pos, mate_pos, left_flag, right_flag, mapq=60):
        tlen = mate_pos + read_len - pos
        mq = (("MQ", mapq),)
        add(name, left_flag, "chr2", pos, "chr2", mate_pos, tlen, tags=mq, mapq=mapq)
        add(name, right_flag, "chr2", mate_pos, "chr2", pos, -tlen, tags=mq,
            mapq=mapq)  # fmt: skip

    for side, centre in enumerate(CNV_LOSS):
        for i, pos in enumerate(concordant_starts(side)):
            pair(f"c{side}_{i}", pos, pos + 250 + (i % 5) * 10, 99, 147)
    for name, kind, left, right in CRAM_SIGNATURES:
        flags = {
            "deletion": (97, 145),  # +-, not proper
            "inversion_pp": (65, 129),  # ++
            "duplication": (81, 161),  # -+
        }[kind]
        pair(name, left, right, *flags)
    # A deletion pair in a repeat: MAPQ 0, shown only when asked for.
    pair("lowdel0", CNV_LOSS[0] - 500, CNV_LOSS[1] + 300, 97, 145, mapq=0)
    add("trans0", 97, "chr2", CNV_LOSS[0] - 200, "chr5", 1_000_000, 0)
    # Split and clipped reads all end at the left breakpoint: one clip cluster.
    for i in range(CRAM_CLIPPED):
        add(f"clip{i}", 0, "chr2", CNV_LOSS[0] - 70, "chr2", CNV_LOSS[0] - 70, 0,
            cigar="70M30S")  # fmt: skip
    for i in range(CRAM_SPLITS):
        add(f"split{i}", 0, "chr2", CNV_LOSS[0] - 60, "chr2",
            CNV_LOSS[0] - 300, 0, cigar="60M40S",
            tags=(("SA", f"chr2,{CNV_LOSS[1] + 1},+,60S40M,60,0;"),))  # fmt: skip
    # Vedette's small deletion, written inside the reads' alignments.
    for i in range(CRAM_INREAD_DELS):
        add(f"indel{i}", 0, "chr2", VEDETTE_DEL[0] - 40, "chr2",
            VEDETTE_DEL[0] - 40, 0,
            cigar=f"40M{VEDETTE_DEL[1] - VEDETTE_DEL[0]}D60M")  # fmt: skip

    path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(
        str(path), "wc", header=header, format_options=[b"no_ref=1"]
    ) as out:
        for (
            rid,
            pos,
            name,
            flag,
            mate_chrom,
            mate_pos,
            tlen,
            cigar,
            tags,
            mapq,
        ) in sorted(reads, key=lambda r: (r[0], r[1])):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = name
            seg.query_sequence = "A" * read_len
            seg.query_qualities = pysam.qualitystring_to_array("I" * read_len)
            seg.flag = flag
            seg.reference_id = rid
            seg.reference_start = pos
            seg.mapping_quality = mapq
            seg.cigarstring = cigar
            seg.next_reference_id = chrom_id[mate_chrom]
            seg.next_reference_start = mate_pos
            seg.template_length = tlen
            for tag, value in tags:
                seg.set_tag(tag, value)
            out.write(seg)
    pysam.index(str(path))


# ---------------------------------------------------------------------------
# Sample QC (somalier)
# ---------------------------------------------------------------------------

QC_LABEL = "somalier_hg38"
QC_FAMILIES = ("1001", "AU-X-1")

QC_SAMPLE_COLUMNS = [
    "family_id", "sample", "father", "mother", "pedigree_sex", "inferred_sex",
    "karyotype", "sex_evidence", "x_copies", "y_copies", "somalier_x_copies",
    "somalier_y_copies", "x_het_rate", "x_sites", "depth_mean", "n_sites_called",
    "het_hom_alt_ratio", "contamination_charr", "charr_sites", "somalier_charr",
    "p_middling_ab", "trio_informative_sites", "trio_mendelian_error_rate", "flags",
]  # fmt: skip
QC_PAIR_COLUMNS = [
    "family_id_a", "sample_a", "family_id_b", "sample_b", "n_sites", "ibs0",
    "ibs2", "ibs0_ibs2_ratio", "king_kinship", "somalier_relatedness",
    "hom_concordance", "x_ibs0", "x_ibs2", "expected_kinship",
    "expected_relationship", "observed_relationship", "po_informative_sites",
    "po_opposite_hom_rate", "status",
]  # fmt: skip
QC_FLAG_COLUMNS = [
    "level", "family_id", "sample_a", "sample_b", "flag", "severity", "evidence",
]  # fmt: skip

#: sample -> (inferred sex, karyotype, X, Y, X het, CHARR, trio sites, trio rate)
QC_SAMPLES = {
    "S1": ("male", "XY", 0.99, 0.91, 0.0, 0.012, None, None),
    "S2": ("female", "XX", 1.99, 0.0, 0.62, 0.018, None, None),
    "S3": ("male", "XY", 0.99, 0.90, 0.0, 0.031, 4500000, 0.0008),
    "S5": ("male", "XXY", 1.98, 0.90, 0.35, 0.015, None, None),
    "S6": ("male", "XY", 1.00, 0.92, 0.0, 0.019, None, None),
}

#: (sample_a, sample_b, kinship, ibs0/ibs2, expected kinship, expected,
#: observed, PO opposite-hom rate, status)
QC_PAIRS = {
    "1001": [
        ("S1", "S2", 0.0600, 0.1400, 0.0, "unrelated", "third-degree", None,
         "mismatch"),
        ("S1", "S3", 0.0051, 0.1700, 0.25, "parent-offspring", "unrelated", 0.0300,
         "mismatch"),
        ("S2", "S3", 0.2512, 0.0, 0.25, "parent-offspring", "parent-offspring",
         0.0004, "ok"),
    ],
    "AU-X-1": [
        ("S5", "S6", 0.2490, 0.0, 0.25, "parent-offspring", "parent-offspring", None,
         "ok"),
    ],
}  # fmt: skip

QC_FLAGS = {
    "1001": [
        ("S1", "S3", "NOT_PARENT", "high",
         "S1 is not the father of S3: expected parent-offspring (kinship 0.2500),"
         " observed unrelated (kinship 0.0051, ibs0/ibs2 0.1700, 16200 sites);"
         " opposite homozygotes at 0.0300 of 4000000 sites in the family BCF"),
        ("S1", "S2", "CONSANGUINITY", "info",
         "spouses: expected unrelated (kinship 0.0000), observed third-degree"
         " (kinship 0.0600, ibs0/ibs2 0.1400, 16200 sites)"),
        ("S3", ".", "POSSIBLE_CONTAMINATION", "medium",
         "CHARR 0.031 at 8200 sites: about 3.1% of the reads from another person"),
    ],
    "AU-X-1": [
        ("S5", ".", "KARYOTYPE_XXY", "high", "copy numbers X 1.98 Y 0.90 (coverage)"),
        ("S6", ".", "SEX_MISMATCH", "high",
         "pedigree female, inferred male (XY, copy numbers X 1.00 Y 0.92 (coverage))"),
    ],
}  # fmt: skip

#: The cross-family pairs the cohort sees: S2 (1001) and S5 (AU-X-1), second
#: degree with the IBS0 of relatives (high), and S1 (1001) and S5 again,
#: third degree (information).
QC_CROSS_PAIRS = [
    ("1001", "S2", "AU-X-1", "S5", 0.1100, 0.0500, "second-degree", "high", ""),
    ("1001", "S1", "AU-X-1", "S5", 0.0500, 0.1400, "third-degree", "info",
     "; the third degree is within the reach of shared ancestry or admixture"),
]  # fmt: skip

_PED_SEX = {"1": "male", "2": "female"}


def _qc_parent(parent: str) -> str:
    """The pipeline writes ``0`` for every unknown-parent spelling."""
    return "0" if parent in ("", "0", "-9", ".") else parent


def _f4(value) -> str:
    """The pipeline's float format: four decimals, ``.`` for missing."""
    return "." if value is None else f"{float(value):.4f}"


def _qc_pair_row(fa, a, fb, b, phi, ratio, exp_phi, expected, observed, po, status):
    ibs2 = 9800
    return [
        fa, a, fb, b, 16200, int(round(ratio * ibs2)), ibs2, _f4(ratio), _f4(phi),
        _f4(phi * 2), ".", 0, 200, _f4(exp_phi), expected, observed,
        4000000 if po is not None else ".", _f4(po), status,
    ]  # fmt: skip


def snapshot_rows(members: Sequence[Sequence[str]], *extra: str) -> str:
    """A family's rows in a step's ``inputs.tsv``, as ``InputsSnapshot`` writes them.

    ``fid sample father mother sex``: an unknown parent (``''``, ``0``, ``-9``,
    ``.``) is ``0``, the sex ``1`` or ``2`` (a trailing ``.0`` dropped) else
    ``0``; then the step's own columns. Written out by hand here, so the app's
    mirror of the rule (``pedigree_edit.snapshot_row``) is checked against it.
    """

    def parent(code: str) -> str:
        return "0" if code.strip() in ("", "0", "-9", ".") else code.strip()

    def sex(code: str) -> str:
        code = code.strip().removesuffix(".0")
        return code if code in ("1", "2") else "0"

    return "".join(
        "\t".join([m[0], m[1], parent(m[2]), parent(m[3]), sex(m[4]), *extra]) + "\n"
        for m in members
    )


def build_qc_results(
    data: Path, fid: str, members: Sequence[Sequence[str]]
) -> Dict[str, List[List]]:
    """``<family>/qc/<FID>.somalier_hg38.*``. Returns the rows for the cohort."""
    qc = family_dir(data, fid) / "qc"
    flags = [
        ["family", fid, a, b, code, sev, ev] for a, b, code, sev, ev in QC_FLAGS[fid]
    ]
    by_sample: Dict[str, List[str]] = {}
    for row in flags:
        for sample in (row[2], row[3]):
            if sample != ".":
                by_sample.setdefault(sample, []).append(row[4])
    samples = []
    for _, sid, father, mother, sex, _pheno in members:
        inferred, karyotype, x, y, het, charr, trio_n, trio_rate = QC_SAMPLES[sid]
        samples.append(
            [
                fid, sid, _qc_parent(father), _qc_parent(mother),
                _PED_SEX.get(sex.replace(".0", ""), "unknown"), inferred, karyotype,
                "coverage", _f4(x), _f4(y), _f4(x), _f4(y), _f4(het), 330, "35.0000",
                16800, "1.9000", _f4(charr), 8200, _f4(4 * charr), "0.0230",
                trio_n if trio_n is not None else ".", _f4(trio_rate),
                ",".join(sorted(set(by_sample.get(sid, [])))) or ".",
            ]
        )  # fmt: skip
    pairs = [_qc_pair_row(fid, a, fid, b, *rest) for a, b, *rest in QC_PAIRS[fid]]
    write_tsv(qc / f"{fid}.{QC_LABEL}.samples.tsv", QC_SAMPLE_COLUMNS, samples)
    write_tsv(qc / f"{fid}.{QC_LABEL}.pairs.tsv", QC_PAIR_COLUMNS, pairs)
    write_tsv(qc / f"{fid}.{QC_LABEL}.flags.tsv", QC_FLAG_COLUMNS, flags)
    (qc / f"{fid}.{QC_LABEL}.inputs.tsv").write_text(
        f"#inputs\tv1\n#step\tsampleqc\n#label\t{QC_LABEL}\n#family\t{fid}\n"
        + snapshot_rows(members, "yes", "-")
    )
    return {"samples": samples, "pairs": pairs, "flags": flags}


def build_cohort_qc_results(
    cohort_dir: Path, name: str, families: List[Dict[str, List[List]]]
) -> None:
    """The cohort tables: the families', plus the cross-family pairs and their flags."""
    qc = cohort_dir / "qc"
    cross_flags = [
        ["cohort", f"{fa},{fb}", a, b, "CRYPTIC_RELATED", severity,
         f"families {fa} and {fb}: observed {observed} (kinship {phi:.4f},"
         f" ibs0/ibs2 {ratio:.4f}, 16200 sites){note}"]
        for fa, a, fb, b, phi, ratio, observed, severity, note in QC_CROSS_PAIRS
    ]  # fmt: skip
    related = {s for p in QC_CROSS_PAIRS for s in (p[1], p[3])}
    samples = [list(r) for fam in families for r in fam["samples"]]
    for row in samples:
        if row[1] in related:
            codes = set(row[-1].split(",")) - {"."} | {"CRYPTIC_RELATED"}
            row[-1] = ",".join(sorted(codes))
    pairs = [r for fam in families for r in fam["pairs"]] + [
        _qc_pair_row(fa, a, fb, b, phi, ratio, 0.0, "unrelated", observed, None,
                     "mismatch")
        for fa, a, fb, b, phi, ratio, observed, _sev, _note in QC_CROSS_PAIRS
    ]  # fmt: skip
    flags = [r for fam in families for r in fam["flags"]] + cross_flags
    write_tsv(qc / f"{name}.{QC_LABEL}.samples.tsv", QC_SAMPLE_COLUMNS, samples)
    write_tsv(qc / f"{name}.{QC_LABEL}.pairs.tsv", QC_PAIR_COLUMNS, pairs)
    write_tsv(qc / f"{name}.{QC_LABEL}.flags.tsv", QC_FLAG_COLUMNS, flags)
    (qc / f"{name}.{QC_LABEL}.inputs.tsv").write_text(
        f"#inputs\tv1\n#step\tsampleqc\n#label\t{QC_LABEL}\n#cohort\t{name}\n"
    )
    (qc / f"{name}.{QC_LABEL}.html").write_text("<html></html>")


# ---------------------------------------------------------------------------
# Genome QC (ghfc-ngs ``genomeqc``; opt-in)
# ---------------------------------------------------------------------------

GQC_LABEL = "gqc_v1"

#: ``genomeqc_tables cohort``'s samples table, as written on CANDY_mpx_ghent.
GQC_SAMPLE_COLUMNS = [
    "sample", "family_id", "seq_class", "library", "dna_source", "read_length",
    "mean_read_length", "chr20_reads", "chr20_depth", "ebv_reads",
    "ebv_copies_per_cell", "chrm_reads", "mt_copies_per_cell", "duplicate_share",
    "mapq0_share", "properly_paired_share", "error_rate", "mean_base_quality",
    "insert_median", "insert_mad", "read_indels_per_kb", "n_snv", "n_snv_het",
    "n_snv_hom", "het_hom_ratio", "ti_tv", "private_snvs", "low_vaf_het_share",
    "low_vaf_het_expected", "low_vaf_het_excess", "het_low_gq_share",
    "n_indel", "ins_del_ratio", "indel_1bp_share", "ins_over_10bp_share",
    "indel_tr_share", "read_indels_per_kb_adj", "flags",
]  # fmt: skip
GQC_FLAG_COLUMNS = ["sample", "family_id", "seq_class", "flag", "severity", "evidence"]
GQC_VARIANT_COLUMNS = [
    "family_id", "sample", "n_snv", "n_snv_het", "n_snv_hom", "het_hom_ratio",
    "ti_tv", "private_snvs", "low_vaf_het_share", "low_vaf_het_expected",
    "low_vaf_het_excess", "het_low_gq_share", "n_indel", "ins_del_ratio",
    "indel_1bp_share", "ins_over_10bp_share", "indel_tr_share",
]  # fmt: skip

#: sample -> (EBV reads, EBV copies per cell, flags)
GQC_SAMPLE_TABLE_COLUMNS = GQC_SAMPLE_COLUMNS[:1] + GQC_SAMPLE_COLUMNS[5:21]

#: sample -> (read length, library, chr20 depth, EBV reads, EBV copies per
#: cell, flags). S3 (1001's child) is a cell line, S5 (AU-X-1) has an EBV
#: trace, S1 is a PCR library and S6 a 100 bp genome under 20x on chr20.
GQC_SAMPLES = {
    "S1": (151, "pcr", 35.6, 6, 0.0003, []),
    "S2": (151, ".", 33.0, 9, 0.0005, []),
    "S3": (151, ".", 34.4, 3146109, 152.3, [
        ("CELL_LINE", "high",
         "152.3 EBV genomes per cell (3146109 reads): DNA from an EBV-transformed"
         " cell line; de novo, UPD and CNV calls need primary DNA")]),
    "S5": (151, ".", 32.6, 970, 0.048, [
        ("EBV_TRACE", "low",
         "0.048 EBV genomes per cell (970 reads): EBV in blood or saliva, or a"
         " trace of cell-line DNA")]),
    "S6": (100, ".", 18.2, 4, 0.0002, [
        ("LOW_DEPTH", "medium", "chr20 depth 18.2, under 20")]),
}  # fmt: skip


def _gqc_class(read_length: int, library: str) -> str:
    base = "rl100" if read_length < 125 else "rl150"
    return base + "_pcr" if library == "pcr" else base


def _gqc_sample_row(sid: str) -> List:
    """The sample table's row (``genomeqc_tables sample``)."""
    length, _lib, depth, ebv_reads, ebv_cn, _ = GQC_SAMPLES[sid]
    return [sid, length, f"{length:.4f}", 15067610, f"{depth:.4f}", ebv_reads,
            f"{ebv_cn:.4f}", 369346, "189.2014", "0.1202", "0.0859", "0.9770",
            "0.0083", "38.1000", "429.0000", "65.0000", "0.2714"]  # fmt: skip


def _gqc_variants(fid: str, sid: str) -> List:
    private = 405 if sid in ("S3", "S6") else 482603
    return [fid, sid, 3521843, 2129404, 1392439, "1.5293", "2.0686", private,
            "0.0090", "0.0081", "0.0009", "0.1020", 587299, "0.9408", "0.5469",
            "0.0184", "0.6654"]  # fmt: skip


def _gqc_inputs(
    path: Path, level: str, name: str, members: Sequence[Sequence[str]] = ()
) -> Path:
    path.write_text(
        f"#inputs\tv1\n#step\tgenomeqc\n#label\t{GQC_LABEL}\n#{level}\t{name}\n"
        + snapshot_rows(members)
    )
    return path


def add_genomeqc_tables(data: Path, cohort: Optional[str] = "DEMO") -> None:
    """The ``genomeqc`` step's tables, written after the sample QC ones.

    Per sample ``<ID>.gqc_v1.{tsv,stats.txt}`` in ``qc/genomeqc/``; per family
    ``<FID>.gqc_v1.{variants,inputs}.tsv`` in ``qc/``; per cohort
    ``<NAME>.gqc_v1.{samples,flags,inputs}.tsv`` in ``qc/``, beside
    ``sampleqc``'s tables and under the same names. Flags exist at cohort
    level only (``cohort=None`` writes no cohort tables). See
    ``GQC_SAMPLES``. Opt-in: the CELL_LINE and LOW_DEPTH flags would change
    Sample QC counts.
    """
    later = (
        family_dir(data, "1001") / "qc" / f"1001.{QC_LABEL}.samples.tsv"
    ).stat().st_mtime + 1
    written: List[Path] = []
    samples, flags = [], []
    for fid in QC_FAMILIES:
        sids = [r[1] for r in DEMO_PEDIGREE if r[0] == fid and r[1] in GQC_SAMPLES]
        fam_qc = family_dir(data, fid) / "qc"
        written.append(
            write_tsv(
                fam_qc / f"{fid}.{GQC_LABEL}.variants.tsv",
                GQC_VARIANT_COLUMNS,
                [_gqc_variants(fid, sid) for sid in sids],
            )
        )
        written.append(
            _gqc_inputs(
                fam_qc / f"{fid}.{GQC_LABEL}.inputs.tsv",
                "family",
                fid,
                [r for r in DEMO_PEDIGREE if r[0] == fid],
            )
        )
        for sid in sids:
            sample_qc_dir = sample_dir(data, sid) / "qc" / "genomeqc"
            written.append(
                write_tsv(
                    sample_qc_dir / f"{sid}.{GQC_LABEL}.tsv",
                    GQC_SAMPLE_TABLE_COLUMNS,
                    [_gqc_sample_row(sid)],
                )
            )
            stats = sample_qc_dir / f"{sid}.{GQC_LABEL}.stats.txt"
            stats.write_text("# This file was produced by samtools stats.\n")
            written.append(stats)
            length, library, *_rest, sample_flags = GQC_SAMPLES[sid]
            cls = _gqc_class(length, library)
            codes = ",".join(code for code, _, _ in sample_flags) or "."
            row = _gqc_sample_row(sid)
            samples.append(
                [sid, fid, cls, library, ".", *row[1:], *_gqc_variants(fid, sid)[2:],
                 "0.2731", codes]
            )  # fmt: skip
            flags += [[sid, fid, cls, c, sev, ev] for c, sev, ev in sample_flags]
    if cohort is not None:
        qc = data / "cohorts" / cohort / "qc"
        written += [
            write_tsv(
                qc / f"{cohort}.{GQC_LABEL}.samples.tsv", GQC_SAMPLE_COLUMNS, samples
            ),
            write_tsv(qc / f"{cohort}.{GQC_LABEL}.flags.tsv", GQC_FLAG_COLUMNS, flags),
            _gqc_inputs(qc / f"{cohort}.{GQC_LABEL}.inputs.tsv", "cohort", cohort),
        ]
    for p in written:
        os.utime(p, (later, later))


QC_ACK_COLUMNS = [
    "Flag", "FID", "SampleA", "SampleB", "Status", "Note", "User", "Timestamp",
]  # fmt: skip

#: The rows of ``validations/sampleqc.tsv``: the last one of a key wins.
QC_ACKS = [
    ["POSSIBLE_CONTAMINATION", "1001", "S3", "", "confirmed", "", "curator",
     "2026-09-01T10:00:00"],
    ["SEX_MISMATCH", "AU-X-1", "S6", "", "explained",
     "Pedigree entry error, fixed at the next release", "curator",
     "2026-09-02T10:00:00"],
    ["CRYPTIC_RELATED", "1001,AU-X-1", "S2", "S5", "explained",
     "Known first cousins: their mothers are sisters", "curator",
     "2026-09-03T10:00:00"],
    ["POSSIBLE_CONTAMINATION", "1001", "S3", "", "withdrawn", "", "curator",
     "2026-09-04T10:00:00"],
    ["CONSANGUINITY", "1001", "S1", "S2", "explained",
     "Declared: the parents are second cousins", "curator", "2026-09-05T10:00:00"],
]  # fmt: skip


def build_qc_acks(data: Path) -> None:
    """Curator acknowledgements of sample QC flags, as the app appends them."""
    write_tsv(data / "validations" / "sampleqc.tsv", QC_ACK_COLUMNS, QC_ACKS)


# ---------------------------------------------------------------------------
# Uniparental disomy (opt-in: it would change every flag count of 1001)
# ---------------------------------------------------------------------------

#: A UPD_CANDIDATE row as ``sampleqc_classify`` words it: S2 (the mother) and
#: S3 are opposite homozygotes on chr2, so S3 has two paternal copies.
UPD_FLAG = (
    "S2", "S3", "UPD_CANDIDATE", "high",
    "96 of the 100 opposite homozygotes of S2 and S3 lie on chr2, between 0.1 and"
    " 39.7 Mb; S3 is heterozygous at 0.004 of its 812 sites there (0.310"
    " genome-wide), at 1.00 of its mean depth: uniparental isodisomy: both copies"
    " from S3's other parent",
)  # fmt: skip


def add_upd_case(data: Path, fid: str = "1001", chrom: str = "2") -> None:
    """Give 1001's S3 a UPD of ``chrom``: the ROH ``upd_candidate_chrom`` and
    the Sample QC flag, in the family files and the cohort's."""
    a, b, code, severity, evidence = UPD_FLAG
    evidence = evidence.replace("chr2", f"chr{chrom}")
    for path in [
        *(family_dir(data, fid) / "qc").glob(f"{fid}.{QC_LABEL}.flags.tsv"),
        *(data / "cohorts").glob(f"*/qc/*.{QC_LABEL}.flags.tsv"),
    ]:
        if path.name.startswith(f"{fid}.") or f"\t{fid}\t" in path.read_text():
            with open(path, "a") as f:
                f.write(
                    "\t".join(["family", fid, a, b, code, severity, evidence]) + "\n"
                )
    for path in [
        *(family_dir(data, fid) / "roh").glob("*.froh.tsv"),
        *(data / "cohorts").glob("*/roh/*.froh.tsv"),
    ]:
        lines = path.read_text().splitlines()
        header = lines[0].split("\t")
        col, iid = header.index("upd_candidate_chrom"), header.index("IID")
        fam = header.index("family_id") if "family_id" in header else None
        for i, line in enumerate(lines[1:], 1):
            cells = line.split("\t")
            if cells[iid] == b and (fam is None or cells[fam] == fid):
                cells[col] = chrom
                lines[i] = "\t".join(cells)
        path.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# Dummy pedigree members
# ---------------------------------------------------------------------------

#: Two DEMO families holding dummy members (``DUMMY_<barcode>_<path>``, never
#: sequenced, present only to link real members):
#:
#: - 2001: MZ twins S7 and S8, whose parents are dummies with rows of their own;
#: - 2002: three generations. The real cousin S9's mother is a dummy whose own
#:   parents are dummies, shared with S9's real aunt S10. S9's father is a dummy
#:   named only in S9's father column, with no row.
DUMMY_PEDIGREE: List[Sequence[str]] = [
    ("2001", "S7", "DUMMY_S7_F", "DUMMY_S7_M", "1", "2"),
    ("2001", "S8", "DUMMY_S7_F", "DUMMY_S7_M", "1", "2"),
    ("2001", "DUMMY_S7_F", "0", "0", "1", "0"),
    ("2001", "DUMMY_S7_M", "0", "0", "2", "0"),
    ("2002", "S9", "DUMMY_S9_F", "DUMMY_S9_M", "2", "2"),
    ("2002", "DUMMY_S9_M", "DUMMY_S9_MF", "DUMMY_S9_MM", "2", "0"),
    ("2002", "DUMMY_S9_MF", "0", "0", "1", "0"),
    ("2002", "DUMMY_S9_MM", "0", "0", "2", "0"),
    ("2002", "S10", "DUMMY_S9_MF", "DUMMY_S9_MM", "2", "1"),
]
#: Every dummy of DUMMY_PEDIGREE, including the one with no row.
DUMMY_IDS = (
    "DUMMY_S7_F", "DUMMY_S7_M", "DUMMY_S9_F", "DUMMY_S9_M", "DUMMY_S9_MF",
    "DUMMY_S9_MM",
)  # fmt: skip
#: S7's Wombat row: the pipeline names the dummy parents but has no genotype.
DUMMY_WOMBAT_ROW = (
    "chr2", 3000, "C", "G", "S7", "1", "0/1", "DUMMY_S7_F", "DUMMY_S7_M", ".",
    ".", "missense_variant", "PLAIN", "ENSG00000000004", 0.001, *_NO_TRANSCRIPT,
)  # fmt: skip


def add_dummy_case(data: Path) -> None:
    """Add DUMMY_PEDIGREE to DEMO, with what the pipeline writes for it.

    DEMO's pedigree gains the rows. Each family gets its own headerless
    pedigree (dummies included) and the ancestry and ROH results of its real
    members only; the ROH tables name the dummy parents, and 2001 gets a Wombat
    table with one row for S7. Nothing exists under ``samples/`` for a dummy.
    Opt-in, because it changes DEMO's counts.
    """
    with open(data / "cohorts" / "DEMO" / "DEMO.pedigree.tsv", "a") as f:
        f.writelines("\t".join(r) + "\n" for r in DUMMY_PEDIGREE)
    by_family: Dict[str, List[Sequence[str]]] = {}
    for row in DUMMY_PEDIGREE:
        by_family.setdefault(row[0], []).append(row)
    for fid, rows in by_family.items():
        build_family_results(
            data, fid, [r for r in rows if not r[1].startswith("DUMMY_")]
        )
        (family_dir(data, fid) / f"{fid}.pedigree.tsv").write_text(
            "".join("\t".join(r) + "\n" for r in rows)
        )
    write_tsv(
        family_dir(data, "2001") / "wombat" / "2001.rare.vep1.annotated.default.tsv",
        WOMBAT_COLUMNS,
        [DUMMY_WOMBAT_ROW],
    )


# ---------------------------------------------------------------------------
# The upd step (opt-in: it adds UPD candidates to 1001 and its report)
# ---------------------------------------------------------------------------

#: ``upd_segments``'s column lists (ghfc-ngs ``modules/upd/scripts``).
UPD_SEGMENT_COLUMNS = [
    "family_id", "sample", "mode", "father", "mother", "chrom", "start", "end",
    "length_mb", "state", "origin", "source", "n_sites", "n_informative",
    "n_supporting", "n_contradicting", "n_strong", "support_fraction", "lod",
    "depth_ratio", "roh_fraction", "interpretation", "confidence", "event_id",
]  # fmt: skip
UPD_EVENT_COLUMNS = [
    "family_id", "sample", "mode", "event_id", "chrom", "start", "end",
    "length_mb", "origin", "composition", "extent", "terminal", "n_segments",
    "n_supporting", "n_strong", "support_fraction", "lod", "depth_ratio",
    "interpretation", "imprinting", "confidence", "shared_with", "notes",
]  # fmt: skip
UPD_MEMBER_COLUMNS = [
    "family_id", "sample", "father", "mother", "mode", "father_used",
    "mother_used", "chrx", "n_sites", "error_rate", "status", "n_events",
    "n_events_high",
]  # fmt: skip
UPD_WINDOW_COLUMNS = [
    "family_id", "sample", "mode", "chrom", "start", "end", "n_sites", "n_het",
    "n_hom_alt", "n_mat", "n_pat", "n_lacks_father", "n_lacks_mother",
    "depth_ratio",
]  # fmt: skip
UPD_LABELS = ("upd_v3", "upd_v4")
UPD_WINDOW_BP = 500_000

#: S3's paternal isodisomy of distal 2p, the span of :data:`UPD_FLAG`.
UPD_EVENT = ("2", 100_000, 39_700_000)
UPD_PRADER_WILLI = (
    "Prader-Willi if maternal or Angelman if paternal (15q11-q13, if the UPD"
    " reaches it)"
)

#: Per event: (sample, mode, chrom, start, end, origin, composition, extent,
#: terminal, confidence, imprinting, notes, recurrent families).
UPD_EVENTS = [
    ("S3", "trio", *UPD_EVENT, "paternal", "iso", "segmental", "yes", "high",
     ".", ".", 0),
    ("S3", "trio", "16", 29_315_232, 48_696_811, "maternal", "het", "segmental",
     "no", "low", ".", ".", 4),
    ("S2", "solo", "15", 33_600_000, 58_400_000, "unknown", "iso", "segmental",
     "no", "medium", UPD_PRADER_WILLI, "from ROH (interstitial); rest F_ROH 0.0040",
     0),
]  # fmt: skip

_UPD_PARENTS = {"S3": ("S1", "S2")}
_UPD_CHROM_MB = {"2": 242.2, "15": 102.0, "16": 90.3}


def _upd_event_rows(fid: str, recurrent: bool) -> List[List]:
    rows = []
    for (
        sample,
        mode,
        chrom,
        start,
        end,
        origin,
        comp,
        extent,
        term,
        conf,
        imp,
        notes,
        rec,
    ) in UPD_EVENTS:
        event_id = f"{sample}:{chrom}:{origin}:{start}"
        row = [
            fid, sample, mode, event_id, chrom, start, end, f"{(end - start) / 1e6:.4f}",
            origin, comp, extent, term, 2, 900, 450 if mode == "trio" else 120,
            "0.9950", "2400.5000", "0.9900", "UPD", imp, conf, ".", notes,
        ]  # fmt: skip
        if recurrent:
            row += [rec, "yes" if rec >= 3 else "no"]
        rows.append(row)
    return rows


def _upd_segment_rows(fid: str) -> List[List]:
    rows = []
    for sample, mode, chrom, start, end, origin, comp, _, _, conf, *_ in UPD_EVENTS:
        father, mother = _UPD_PARENTS.get(sample, (".", "."))
        source = "hmm" if mode == "trio" else "roh"
        mid = (start + end) // 2
        for a, b in ((start, mid), (mid + 50_000, end)):
            rows.append([
                fid, sample, mode, father, mother, chrom, a, b, f"{(b - a) / 1e6:.4f}",
                comp, origin, source, 2000, 700, 690, 2, 300, "0.9971", "1200.2500",
                "0.9900", "1.0000", "isodisomy" if comp == "iso" else "heterodisomy",
                conf, f"{sample}:{chrom}:{origin}:{start}",
            ])  # fmt: skip
    return rows


def _upd_member_rows(fid: str) -> List[List]:
    return [
        [fid, "S1", "0", "0", "solo", ".", ".", "no", ".", ".", "analysed", 0, 0],
        [fid, "S2", "0", "0", "solo", ".", ".", "yes", ".", ".", "analysed", 1, 0],
        [fid, "S3", "S1", "S2", "trio", "S1", "S2", "no", 4507704, "0.0001",
         "analysed", 2, 1],
    ]  # fmt: skip


def _upd_window_rows(fid: str) -> List[List]:
    """500 kb windows of S3 (trio) on chr2 and chr16, S1 and S2 (solo) on chr2
    and chr15: S3's paternal isodisomy has no het call and many errors against
    its mother; elsewhere the parents' alleles balance."""
    rows = []
    iso_chrom, iso_start, iso_end = UPD_EVENT
    for sample, mode, chroms in (
        ("S3", "trio", ("2", "16")),
        ("S1", "solo", ("2", "15")),
        ("S2", "solo", ("2", "15")),
    ):
        for chrom in chroms:
            for i in range(int(_UPD_CHROM_MB[chrom] * 1e6) // UPD_WINDOW_BP):
                start, end = i * UPD_WINDOW_BP + 1, (i + 1) * UPD_WINDOW_BP
                iso = chrom == iso_chrom and sample == "S3" and start <= iso_end
                if mode == "trio":
                    counts = (
                        [400, 0, 150, 0, 0, 0, 90] if iso
                        else [400, 120, 80, 55, 50, 0, 1 if i % 40 == 0 else 0]
                    )  # fmt: skip
                else:
                    counts = [400, 120, 80, ".", ".", ".", "."]
                rows.append([fid, sample, mode, chrom, start, end, *counts, "1.0000"])
    return rows


def add_upd_calls(data: Path, fid: str = "1001", cohort: str = "DEMO") -> None:
    """The upd step's tables of ``fid`` and its cohort, under two labels.

    ``upd_v3`` is written first (and dated a day earlier) without windows,
    ``upd_v4`` after it with them: the newest label is the one shown.
    """
    family = family_dir(data, fid) / "upd"
    cohort_dir = data / "cohorts" / cohort / "upd"
    for n, label in enumerate(UPD_LABELS):
        paths = [
            write_tsv(family / f"{fid}.{label}.events.tsv", UPD_EVENT_COLUMNS,
                      _upd_event_rows(fid, recurrent=False)),
            write_tsv(family / f"{fid}.{label}.segments.tsv", UPD_SEGMENT_COLUMNS,
                      _upd_segment_rows(fid)),
            write_tsv(family / f"{fid}.{label}.members.tsv", UPD_MEMBER_COLUMNS,
                      _upd_member_rows(fid)),
            write_tsv(cohort_dir / f"{cohort}.{label}.events.tsv",
                      UPD_EVENT_COLUMNS + ["recurrent_families", "recurrent"],
                      _upd_event_rows(fid, recurrent=True)),
            write_tsv(cohort_dir / f"{cohort}.{label}.segments.tsv",
                      UPD_SEGMENT_COLUMNS, _upd_segment_rows(fid)),
            write_tsv(cohort_dir / f"{cohort}.{label}.members.tsv",
                      UPD_MEMBER_COLUMNS, _upd_member_rows(fid)),
        ]  # fmt: skip
        if label == "upd_v4":
            paths.append(
                write_tsv(family / f"{fid}.{label}.windows.tsv", UPD_WINDOW_COLUMNS,
                          _upd_window_rows(fid))
            )  # fmt: skip
        stamp = 1_700_000_000 + n * 86_400
        for path in paths:
            os.utime(path, (stamp, stamp))


# ---------------------------------------------------------------------------
# Family report
# ---------------------------------------------------------------------------

#: The polygenic scores the family report shows (``config/report.yaml``).
REPORT_TRAITS = (
    "autism_grove2026", "adhd_demontis2023", "epilepsy_ILAE2023/all", "int_savage2018",
)  # fmt: skip

#: z-scores per sample, in ``REPORT_TRAITS`` order; S3's ADHD score is missing.
REPORT_Z = {
    "S1": (0.2, -0.4, 0.0, 1.1),
    "S2": (-0.6, 0.3, 0.5, 0.4),
    "S3": (2.4, "nan", 0.5, -1.2),
}

DIAGNOSTIC_COLUMNS = [
    "FID", "Variant", "Gene", "Impact", "Sample", "User", "Timestamp", "Comment",
    "Ignore", "Diagnostic",
]  # fmt: skip

#: (file, row): a pathogenic SNV and an uncertain SV in S3, a benign SNV and an
#: ignored pathogenic one, which the report leaves out.
REPORT_DIAGNOSTICS = [
    ("snvs.tsv", ["1001", "chr22:50721500:G:A", "SHANK3", "stop_gained", "S3",
                  "curator", "2026-10-01T10:00:00", "de novo, fits the phenotype",
                  "0", "pathogenic"]),
    ("svs.tsv", ["1001", "chr2:165114001-165316000:del", "SCN2A:exonic", "LOSS", "S3",
                 "curator", "2026-10-02T10:00:00", "", "0", "uncertain"]),
    ("snvs.tsv", ["1001", "chr1:1000:C:T", "PLAIN", "missense_variant", "S1",
                  "curator", "2026-10-03T10:00:00", "", "0", "benign"]),
    ("snvs.tsv", ["1001", "chr1:2000:C:T", "PLAIN", "missense_variant", "S2",
                  "curator", "2026-10-04T10:00:00", "", "1", "pathogenic"]),
]  # fmt: skip

VALIDATION_COLUMNS = [
    "FID", "Variant", "Sample", "User", "Inheritance", "Validation", "Comment",
    "Ignore", "Timestamp",
]  # fmt: skip


def _add_columns(path: Path, names: Sequence[str], values: Dict[str, Sequence]) -> None:
    """Append ``names`` to a TSV, the row's values looked up by its first cell."""
    lines = path.read_text().splitlines()
    out = ["\t".join([lines[0], *names])]
    for line in lines[1:]:
        iid = line.split("\t")[0]
        extra = values.get(iid, ("nan",) * len(names))
        out.append("\t".join([line, *(str(v) for v in extra)]))
    path.write_text("\n".join(out) + "\n")


def add_report_case(data: Path, fid: str = "1001") -> None:
    """What the family report reads beyond the default data, for ``fid``.

    - the report's four polygenic scores, in the family and cohort files;
    - a whole-chromosome 21 gain for S3 in the family's WisecondorX calls;
    - diagnostics (see :data:`REPORT_DIAGNOSTICS`) and the SNV's validation.

    Opt-in, as :func:`add_upd_case`: it changes the PGS tables other tests
    compare whole.
    """
    for path in [
        *(family_dir(data, fid) / "ancestry").glob("*.pgs_zscore.tsv"),
        *(data / "cohorts").glob("*/ancestry/*.pgs_zscore.tsv"),
    ]:
        _add_columns(path, REPORT_TRAITS, REPORT_Z)
    wcx = (
        family_dir(data, fid)
        / "svs"
        / "wisecondorx"
        / f"{fid}_aberrations.annotated.bed"
    )
    with open(wcx, "a") as f:
        f.write("\t".join(["chr21", "10500001", "46700000", "0.58", "12.0", "primary",
                           "gain", "S3", "", "", "", "", fid]) + "\n")  # fmt: skip
    for name, row in REPORT_DIAGNOSTICS:
        path = data / "diagnostics" / name
        if not path.exists():
            write_tsv(path, DIAGNOSTIC_COLUMNS, [])
        with open(path, "a") as f:
            f.write("\t".join(row) + "\n")
    write_tsv(
        data / "validations" / "snvs.tsv",
        VALIDATION_COLUMNS,
        [[fid, "chr22:50721500:G:A", "S3", "curator", "de novo", "present", "", "0",
          "2026-10-01T09:00:00"]],
    )  # fmt: skip


# ---------------------------------------------------------------------------
# A second cohort and a second data directory, for the gene and variant pages
# ---------------------------------------------------------------------------

#: Cohort OTHER: a trio whose child S9 carries DEMO's SHANK3 de novo again.
OTHER_PEDIGREE: List[Sequence[str]] = [
    ("2001", "S7", "0", "0", "1", "1"),
    ("2001", "S8", "0", "0", "2", "1"),
    ("2001", "S9", "S7", "S8", "2", "2"),
]

#: The SHANK3 variant of DEMO's S3, and one only S9 has.
OTHER_WOMBAT_ROWS = [
    ("chr22", 50674000, "G", "A", "S9", "2", "0/1", "S7", "S8", "0/0", "0/0",
     "missense_variant", "SHANK3", "ENSG00000251322", 0.0),
    ("chr22", 50675000, "C", "T", "S9", "2", "0/1", "S7", "S8", "0/1", "0/0",
     "synonymous_variant", "SHANK3", "ENSG00000251322", 0.01),
]  # fmt: skip
OTHER_WOMBAT_ROWS = [r + _NO_TRANSCRIPT for r in OTHER_WOMBAT_ROWS]

#: Validations of the shared variant: present in S3, absent in S9 (with an
#: earlier, ignored present).
GENE_CASE_VALIDATIONS = [
    ["1001", "chr22:50674000:G:A", "S3", "curator", "de novo", "present", "", "0",
     "2026-10-05T09:00:00"],
    ["2001", "chr22:50674000:G:A", "S9", "curator", "", "present", "", "1",
     "2026-10-05T10:00:00"],
    ["2001", "chr22:50674000:G:A", "S9", "curator", "", "absent", "artefact", "0",
     "2026-10-06T10:00:00"],
]  # fmt: skip

GENE_CASE_DIAGNOSTICS = [
    ("snvs.tsv", ["1001", "chr22:50674000:G:A", "SHANK3", "missense_variant", "S3",
                  "curator", "2026-10-07T10:00:00", "fits", "0", "pathogenic"]),
    ("svs.tsv", ["1001", "chr2:165114001-165316000:del", "SCN2A:exonic", "LOSS", "S3",
                 "curator", "2026-10-07T11:00:00", "", "0", "uncertain"]),
]  # fmt: skip


FAMILY_STATUS_COLUMNS = ["FID", "Status", "Comment", "User", "Timestamp"]

#: 1001 in review, then solved; 1002 not analysable; AU-X-1 left unreviewed.
FAMILY_STATUSES = [
    ["1001", "in_review", "", "curator", "2026-10-04T10:00:00"],
    ["1001", "solved", "SHANK3 de novo", "curator", "2026-10-05T10:00:00"],
    [
        "1002",
        "not_analysable",
        "tube mix-up at the centre",
        "curator",
        "2026-10-06T10:00:00",
    ],
]


def add_family_statuses(data: Path) -> None:
    """Curator statuses for DEMO's families (:data:`FAMILY_STATUSES`).

    Opt-in: it changes the home card, the Families tab and the report. 1001 is
    solved with no pathogenic diagnostic unless :func:`add_report_case` adds
    one, and its QC tables (an open ``NOT_PARENT``) are written after it.
    """
    write_tsv(
        data / "reports" / "family_status.tsv", FAMILY_STATUS_COLUMNS, FAMILY_STATUSES
    )


#: A third cohort knowing DEMO's families under its own codes: AU-77 is AU-X-1
#: (same members), K3 is 1001's S3 alone (part of 1001).
ALIAS_PEDIGREE: List[Sequence[str]] = [
    ("AU-77", "S5", "0", "0", "1", "2"),
    ("AU-77", "S6", "S5", "0", "2", "1"),
    ("K3", "S3", "0", "0", "1", "2"),
]


def add_cohort_disagreements(data: Path) -> None:
    """Pedigrees that disagree across cohorts, for the consistency checks.

    - NOHEAD lists 1001 with S3's parents left at 0 (DEMO links the trio);
    - cohort ALIAS knows AU-X-1 as AU-77 and 1001's S3 alone as K3.

    Opt-in: a third cohort changes the home page and every cohort list.
    """
    rows = [list(r) for r in DEMO_PEDIGREE[:3]]
    rows[2][2:4] = ["0", "0"]
    (data / "cohorts" / "NOHEAD" / "NOHEAD.pedigree.tsv").write_text(
        "".join("\t".join(r) + "\n" for r in rows)
    )
    write_tsv(
        data / "cohorts" / "ALIAS" / "ALIAS.pedigree.tsv",
        ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"],
        ALIAS_PEDIGREE,
    )


#: DEMO's last run held 1001, which NOHEAD lists with S3's parents at 0
#: (ghfc-ngs ``pedigree_conflicts``; pair it with add_cohort_disagreements).
HELD_FAMILIES = [
    {
        "family": "1001",
        "cohorts": ["NOHEAD"],
        "changes": {"NOHEAD": ["S3: father S1 -> 0, mother S2 -> 0"]},
    }
]


def add_held_families(data: Path, cohort: str = "DEMO") -> None:
    """Record :data:`HELD_FAMILIES` in the cohort's last run. Opt-in."""
    path = data / "cohorts" / cohort / ".ghfc-ngs.state.json"
    state = json.loads(path.read_text())
    state["last_run"]["pedigree_conflicts"] = HELD_FAMILIES
    path.write_text(json.dumps(state))


#: DEMO's run requests (``add_run_requests``): id -> (request, withdrawn, handled).
#: The started one's job is the one ``add_run_requests`` writes in the run record.
RUN_REQUEST_JOB = "48945575"
RUN_REQUESTS = {
    "20261120T090000-open01": (
        {"steps": ["roh"], "clean_stale_families": False, "reason": "ROH after the new panel",
         "families": [], "origin": "Workflow tab", "requested_by": "admin",
         "requested_at": "2026-11-20T09:00:00+01:00"},
        None, None,
    ),
    "20261119T090000-start1": (
        {"steps": ["ancestry", "roh"], "clean_stale_families": False, "reason": "Pedigree of 1001 edited",
         "families": ["1001"], "origin": "family 1001, Sample QC tab", "requested_by": "curator",
         "requested_at": "2026-11-19T09:00:00+01:00"},
        None,
        {"status": "started", "user": "fred", "at": "2026-11-19T10:00:00+01:00",
         "job_id": RUN_REQUEST_JOB, "steps_sent": ["roh"], "clean_sent": False},
    ),
    "20261118T090000-dism01": (
        {"steps": None, "clean_stale_families": False, "reason": "Rerun everything",
         "families": [], "origin": "Workflow tab", "requested_by": "curator",
         "requested_at": "2026-11-18T09:00:00+01:00"},
        None,
        {"status": "dismissed", "user": "fred", "at": "2026-11-18T10:00:00+01:00",
         "note": "Nothing out of date"},
    ),
}  # fmt: skip


def add_run_requests(data: Path, cohort: str = "DEMO") -> None:
    """:data:`RUN_REQUESTS` in the cohort's request directory, and the started
    one's Slurm job in its last run. Opt-in: it changes the Workflow badges.
    Recent dates, so none leaves the Workflow list's 30 days."""
    from datetime import datetime, timedelta

    folder = data / "cohorts" / cohort / ".ghfc-ngs.requests"
    folder.mkdir(exist_ok=True)
    today = datetime.now().astimezone()
    for i, (rid, (request, withdrawn, handled)) in enumerate(RUN_REQUESTS.items()):
        moment = (today - timedelta(days=i + 1)).isoformat(timespec="seconds")
        content = {"schema_version": 1, "id": rid, "cohort": cohort, **request,
                   "requested_at": moment}  # fmt: skip
        (folder / f"{rid}.json").write_text(json.dumps(content))
        if withdrawn:
            (folder / f"{rid}.withdrawn.json").write_text(json.dumps(withdrawn))
        if handled:
            (folder / f"{rid}.handled.json").write_text(
                json.dumps({**handled, "at": moment})
            )
    path = data / "cohorts" / cohort / ".ghfc-ngs.state.json"
    state = json.loads(path.read_text())
    for key in ("last_run", "last_successful_run"):
        state[key]["launch"] = {"dir": "/runs", "slurm_job_id": RUN_REQUEST_JOB}
    state["history"] = [state["last_run"]]
    path.write_text(json.dumps(state))


def add_gene_case(data: Path) -> None:
    """Cohort OTHER beside DEMO, and curation of the variant they share.

    Opt-in: a third cohort changes the home page and every cohort list.
    """
    other = data / "cohorts" / "OTHER"
    write_tsv(
        other / "OTHER.pedigree.tsv",
        ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"],
        OTHER_PEDIGREE,
    )
    write_tsv(
        other / "wombat" / "OTHER.rare.vep1.default.results.tsv",
        WOMBAT_COLUMNS,
        OTHER_WOMBAT_ROWS,
    )
    write_tsv(
        data / "validations" / "snvs.tsv", VALIDATION_COLUMNS, GENE_CASE_VALIDATIONS
    )
    for name, row in GENE_CASE_DIAGNOSTICS:
        path = data / "diagnostics" / name
        if not path.exists():
            write_tsv(path, DIAGNOSTIC_COLUMNS, [])
        with open(path, "a") as f:
            f.write("\t".join(row) + "\n")


def build_second_data_dir(root: Path) -> Path:
    """A second data directory whose one cohort, EXTRA, has the SHANK3 variant."""
    data = root / "data2"
    extra = data / "cohorts" / "EXTRA"
    write_tsv(
        extra / "EXTRA.pedigree.tsv",
        ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"],
        [("3001", "S10", "0", "0", "1", "2")],
    )
    write_tsv(
        extra / "wombat" / "EXTRA.rare.vep1.default.results.tsv",
        WOMBAT_COLUMNS,
        [("chr22", 50674000, "G", "A", "S10", "1", "0/1", "0", "0", "./.", "./.",
          "missense_variant", "SHANK3", "ENSG00000251322", 0.0)],
    )  # fmt: skip
    return data


# ---------------------------------------------------------------------------
# Vedette SV calls (family table, family VCF header, S3's own calls)
# ---------------------------------------------------------------------------

#: S3's de novo deletion, under 1 kb: base-pair breakpoints, in the reads'
#: CIGAR (build_cram). 0-based start of the deleted bases, and its end; the
#: export's 1-based inclusive bounds are VEDETTE_START-VEDETTE_DEL[1], and
#: VEDETTE_DEL[0] its VCF POS (the base before the event).
VEDETTE_DEL = (165_600_000, 165_600_120)
VEDETTE_START = VEDETTE_DEL[0] + 1
VEDETTE_VERSION = "1.11.0"
VEDETTE_CALLER = f"vedette-{VEDETTE_VERSION}"
VEDETTE_MEMBERS = ["S1", "S2", "S3"]

#: Per-member column prefixes, in the export's order (v1.9: own call added).
VEDETTE_MEMBER_PREFIXES = (
    "GT", "CN", "GQ", "INH", "DNQ", "OWN", "SQ", "SRC", "PRECISE",
)  # fmt: skip
#: The family export's columns (Vedette docs/EXPORT.md, schema 1, v1.9).
VEDETTE_COLUMNS = [
    "row_id", "kind", "site_ids", "site_key", "contig", "start", "end", "vcf_pos",
    "svtype", "size", "filter", "rescue", "n_sites", "sqmax", "cohort_carrier_frac",
    "ref_carrier_frac", "af", "nsamples", "precise_frac", "sqmean", "hwe_p",
    "cn_disc", "ref_af", "lcr_ovl", "segdup_ovl", "support", "own_call", "mosaic_cn",
    "impact_score", "impact_level", "impact_reason", "impact",
    "exonic_genes", "exonic_gene_ids", "genic_genes", "genic_gene_ids",
    "carriers", "qc_alerts", "genes", "inheritance",
] + [f"{p}_{m}" for m in VEDETTE_MEMBERS for p in VEDETTE_MEMBER_PREFIXES]  # fmt: skip


def _vedette_row(row_id, kind, contig, start, end, svtype, members, own=None,
                 details=None, **kw):  # fmt: skip
    """One export row (a dict of the TSV's columns).

    ``members`` maps a member to (GT, CN, GQ, INH, DNQ); ``own`` to its own
    call (OWN, SQ, SRC, PRECISE); ``details`` to the own-call fields only the
    Parquet holds. A ``site`` row's ``site_key`` defaults to its bounds.
    """
    row = dict.fromkeys(VEDETTE_COLUMNS, "")
    row.update(
        row_id=row_id, kind=kind, contig=contig, start=start, end=end,
        vcf_pos=start - 1, svtype=svtype, size=end - start + 1, **kw,
    )  # fmt: skip
    if kind == "site":
        row["site_ids"] = row["site_ids"] or row_id
        row["site_key"] = row["site_key"] or f"{contig}:{start}-{end}:{svtype.lower()}"
    inherit = []
    for m, cells in members.items():
        for prefix, value in zip(("GT", "CN", "GQ", "INH", "DNQ"), cells):
            row[f"{prefix}_{m}"] = value
        if cells[3]:
            inherit.append(f"{m}:{cells[3]}")
    for m, cells in (own or {}).items():
        for prefix, value in zip(("OWN", "SQ", "SRC", "PRECISE"), cells):
            row[f"{prefix}_{m}"] = value
    row["inheritance"] = "; ".join(inherit)
    row["_details"] = details or {}
    return row


_NONE = ("none", "", "", "")


_REF = ("0/0", 2, 40, "", "")
#: The cohort site behind S3's de novo deletion, before the row's bounds were
#: refined on the carriers' own calls: what validations are keyed on.
VEDETTE_SITE_KEY = f"chr2:{VEDETTE_START - 3}-{VEDETTE_DEL[1] + 2}:del"
VEDETTE_NONPASS = "vedette_site_6"
#: One of each kind, as Vedette v1.4 writes them: a de novo deletion in SCN2A
#: (own call PASS), two cohort sites collapsed into one paternal DUP, a common
#: re-genotyped DEL, a maternal chrX DEL whose complete gene list the old
#: export cut, a sub-threshold call and a mosaic gain.
VEDETTE_ROWS = [
    _vedette_row(
        "vedette_site_1", "site", "chr2", VEDETTE_START, VEDETTE_DEL[1], "DEL",
        {"S1": _REF, "S2": ("0/0", 2, 38, "", ""), "S3": ("0/1", 1, 45, "denovo", 38)},
        own={"S1": _NONE, "S2": _NONE, "S3": ("pass", 12.5, "JUNCTION", 1)},
        details={"S3": {
            "own_call_id": "vedette_DEL_7", "own_filter": "PASS",
            "own_start": VEDETTE_START, "own_end": VEDETTE_DEL[1], "own_gq": 45,
            "pe": 3, "sr": 5, "cg": 4, "rd": 0.52, "cnq": 0.97,
            "own_model_version": "v5n",
        }},
        site_key=VEDETTE_SITE_KEY,
        filter="PASS", n_sites=1, sqmax=12.5, cohort_carrier_frac=0.004,
        ref_carrier_frac=0.001, af=0.002, nsamples=3, precise_frac=1.0, sqmean=9.1,
        hwe_p=1.0, cn_disc=0.0, ref_af=0.0005, lcr_ovl=0, segdup_ovl=0,
        support="strong",
        own_call="pass", impact_score="0.90", impact_level="high",
        impact_reason="DEL exonique SCN2A (NDD candidat, s_het 0.12)",
        impact="+0.90 — élevé · DEL exonique SCN2A (NDD candidat, s_het 0.12)",
        exonic_genes="SCN2A", exonic_gene_ids="ENSG00000136531", carriers="S3",
        genes="SCN2A",
    ),
    _vedette_row(
        "vedette_site_2", "site", "chr2", 165_200_001, 165_200_400, "DUP",
        {"S1": ("0/1", 3, 30, "", ""), "S2": ("0/0", 2, 41, "", ""),
         "S3": ("0/1", 3, 25, "paternal", "")},
        own={"S1": _NONE, "S2": _NONE, "S3": _NONE},
        site_ids="vedette_site_2;vedette_site_3", filter="PASS", n_sites=2,
        sqmax=6.0, cohort_carrier_frac=0.09, support="weak", own_call="none",
        impact_score="0.00", impact_level="low", impact_reason="intronique",
        impact="+0.00 — faible · intronique", genic_genes="SCN2A",
        genic_gene_ids="ENSG00000136531", carriers="S1;S3", genes="SCN2A",
    ),
    _vedette_row(
        "vedette_site_4", "site", "chr2", 170_000_001, 170_000_080, "DEL",
        {"S1": ("0/1", 2, 10, "", ""), "S2": ("0/1", 2, 12, "", ""),
         "S3": ("0/1", 2, 9, "biparental", "")},
        own={"S1": ("filtered", 2.0, "DEPTH", 0), "S2": _NONE, "S3": _NONE},
        filter="PASS", n_sites=1, cohort_carrier_frac=0.5, support="weak",
        own_call="filtered", impact_score="-0.60", impact_level="none",
        impact="-0.60 — aucun gène codant", carriers="S1;S2;S3",
    ),
    _vedette_row(
        "vedette_site_5", "site", "chrX", 2_800_001, 2_800_300, "DEL",
        {"S1": ("0/0", 1, 30, "", ""), "S2": ("0/1", 1, 50, "", ""),
         "S3": ("1/1", 0, 40, "maternal", "")},
        own={"S1": _NONE, "S2": _NONE, "S3": ("filtered", 3.1, "DEPTH", 0)},
        details={"S3": {
            "own_call_id": "vedette_DEL_9", "own_filter": "LowSQ",
            "own_start": 2_800_011, "own_end": 2_800_290, "cipos": [-250, 250],
            "own_gq": 40, "pe": 0, "sr": 0, "cg": 0, "own_model_version": "v5n",
        }},
        filter="PASS", n_sites=1, cohort_carrier_frac=0.008, support="strong",
        own_call="filtered", impact_score="0.45", impact_level="moderate",
        impact_reason="DEL exonique XRG (NDD candidat, s_het 0.05)",
        impact="+0.45 — modéré · DEL exonique XRG (NDD candidat, s_het 0.05)",
        exonic_genes="XRG;PLAIN;SHANK3;BLTP1;ARONLY;BOTH;XRG2",
        exonic_gene_ids="ENSG00000000001;ENSG00000000004;ENSG00000251322;"
        "ENSG00000138688;ENSG00000000002;ENSG00000000003;ENSG00000000009",
        carriers="S2;S3", genes="XRG, PLAIN, SHANK3, BLTP1, ARONLY, BOTH (+1)",
    ),
    _vedette_row(
        "sub_S3_chr2_175000001", "subthreshold", "chr2", 175_000_001, 175_000_500,
        "DEL", {"S1": ("", "", "", "", ""), "S2": ("", "", "", "", ""),
                "S3": ("0/1", 1, 15, "", "")},
        filter="LowSQ", rescue="SOUS-SEUIL NDD", sqmax=3.1, own_call="lowsq",
        impact_score="0.30", impact_level="low",
        impact_reason="DEL exonique BLTP1 (NDD candidat, s_het 0.02)",
        impact="+0.30 — faible · DEL exonique BLTP1 (NDD candidat, s_het 0.02)",
        exonic_genes="BLTP1", exonic_gene_ids="ENSG00000138688", carriers="S3",
        genes="BLTP1",
    ),
    _vedette_row(
        "mosaic_S3_chr2_180000001", "mosaic", "chr2", 180_000_001, 182_000_000,
        "DUP", {}, filter="PASS", rescue="MOSAÏQUE", mosaic_cn=2.4, carriers="S3",
        qc_alerts="mosaïque",
    ),
    # A rare non-PASS site (exported from v1.7.0): hidden unless asked for.
    _vedette_row(
        VEDETTE_NONPASS, "site", "chr2", 190_000_001, 190_000_150, "DEL",
        {"S1": ("0/1", 1, 35, "", ""), "S2": ("0/0", 2, 40, "", ""),
         "S3": ("0/1", 1, 30, "paternal", "")},
        own={"S1": _NONE, "S2": _NONE, "S3": _NONE},
        filter="CohortArtifact", n_sites=1, cohort_carrier_frac=0.12, support="strong",
        own_call="none", impact_score="0.45", impact_level="moderate",
        impact_reason="DEL exonique SHANK3", impact="+0.45 — modéré · DEL exonique SHANK3",
        exonic_genes="SHANK3", exonic_gene_ids="ENSG00000251322", carriers="S1;S3",
        genes="SHANK3",
    ),
]  # fmt: skip

VEDETTE_QC_COLUMNS = [
    "sample", "wave_score", "pass_sites_carried", "carrier_excess",
    "denovo_candidates", "karyotype", "flags", "flags_text",
]  # fmt: skip
#: S3 flagged as family C0733-011-301's affected daughter is on the real data.
VEDETTE_QC_ROWS = [
    ["S1", "0.051", 5847, "1.63", "", "XY", "", ""],
    ["S2", "0.048", 6299, "1.76", "", "XX", "", ""],
    ["S3", "0.201", 19626, "5.47", 458, "XY", "carrier_load;denovo_outlier;wavy",
     "charge 5.5× · de novo 458 · ondulé"],
]  # fmt: skip

_VEDETTE_SAMPLE_VCF = """##fileformat=VCFv4.2
##source=vedette-1.5.0
##vedette_coords=padded
##contig=<ID=chr2,length=242193529>
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowSQ,Description="Calibrated quality below threshold">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SOURCE,Number=1,Type=String,Description="Evidence source">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">
##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="CI around POS">
##INFO=<ID=MODEL_VER,Number=1,Type=String,Description="Model version">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=SQ,Number=1,Type=Float,Description="SQ">
##FORMAT=<ID=PE,Number=1,Type=Integer,Description="PE">
##FORMAT=<ID=SR,Number=1,Type=Integer,Description="SR">
##FORMAT=<ID=CG,Number=1,Type=Integer,Description="CG">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr2\t{del_pos}\tvedette_DEL_7\tN\t<DEL>\t.\tPASS\tEND={del_end};SVTYPE=DEL;SOURCE=JUNCTION;MODEL_VER=v5n\tGT:GQ:SQ:PE:SR:CG\t0/1:45:12.5:3:5:4
chrX\t2800010\tvedette_DEL_9\tN\t<DEL>\t.\tLowSQ\tEND=2800290;SVTYPE=DEL;SOURCE=DEPTH;IMPRECISE;CIPOS=-250,250;MODEL_VER=v5n\tGT:GQ:SQ:PE:SR:CG\t1/1:40:3.1:0:0:0
"""


#: Parquet types of the row-level columns (strings otherwise), as Vedette's.
_VEDETTE_INT = {"start", "end", "vcf_pos", "size", "n_sites", "nsamples"}
_VEDETTE_FLOAT = {
    "sqmax", "cohort_carrier_frac", "ref_carrier_frac", "af", "precise_frac",
    "sqmean", "hwe_p", "cn_disc", "ref_af", "lcr_ovl", "segdup_ovl", "mosaic_cn",
    "impact_score",
}  # fmt: skip
_VEDETTE_LISTS = {
    "site_ids", "exonic_genes", "exonic_gene_ids", "genic_genes", "genic_gene_ids",
    "carriers",
}  # fmt: skip
#: Left out of the Parquet: display columns, and the TSV's member columns.
_VEDETTE_TSV_ONLY = {"impact", "genes", "inheritance"}


def _typed(column: str, value):
    if value == "" or value is None:
        return [] if column in _VEDETTE_LISTS else None
    if column in _VEDETTE_LISTS:
        return [v for v in str(value).split(";") if v]
    if column in _VEDETTE_INT:
        return int(value)
    if column in _VEDETTE_FLOAT:
        return float(value)
    return str(value)


def build_vedette_parquet(path: Path) -> Path:
    """The export in long form: one line per row x member, typed (v1.9.0)."""
    import polars as pl

    row_columns = [
        c for c in VEDETTE_COLUMNS
        if c not in _VEDETTE_TSV_ONLY and c.split("_")[0] not in VEDETTE_MEMBER_PREFIXES
    ]  # fmt: skip
    lines = []
    for row in VEDETTE_ROWS:
        base = {c: _typed(c, row[c]) for c in row_columns}
        carriers = set(base["carriers"])
        for m in VEDETTE_MEMBERS:
            detail = row["_details"].get(m, {})
            precise = row.get(f"PRECISE_{m}", "")
            lines.append(
                {
                    **base,
                    "sample": m,
                    "carrier": m in carriers,
                    "gt": row.get(f"GT_{m}") or None,
                    "gq": _typed("start", row.get(f"GQ_{m}", "")),
                    "cn": _typed("start", row.get(f"CN_{m}", "")),
                    "inheritance": row.get(f"INH_{m}") or None,
                    "dnq": _typed("start", row.get(f"DNQ_{m}", "")),
                    "member_own_call": row.get(f"OWN_{m}") or None,
                    "sq": _typed("sqmax", row.get(f"SQ_{m}", "")),
                    "source": row.get(f"SRC_{m}") or None,
                    "precise": None if precise == "" else bool(precise),
                    "own_call_id": detail.get("own_call_id"),
                    "own_filter": detail.get("own_filter"),
                    "own_start": detail.get("own_start"),
                    "own_end": detail.get("own_end"),
                    "cipos": detail.get("cipos"),
                    "ciend": detail.get("ciend"),
                    "own_gq": detail.get("own_gq"),
                    "pe": detail.get("pe"),
                    "sr": detail.get("sr"),
                    "cg": detail.get("cg"),
                    "rd": detail.get("rd"),
                    "cnq": detail.get("cnq"),
                    "own_model_version": detail.get("own_model_version"),
                }
            )
    schema = {
        **{c: pl.Int64 for c in _VEDETTE_INT},
        **{c: pl.Float64 for c in _VEDETTE_FLOAT},
        **{c: pl.List(pl.String) for c in _VEDETTE_LISTS},
        "carrier": pl.Boolean, "gq": pl.Int64, "cn": pl.Int64, "dnq": pl.Int64,
        "sq": pl.Float64, "precise": pl.Boolean, "own_start": pl.Int64,
        "own_end": pl.Int64, "cipos": pl.List(pl.Int64), "ciend": pl.List(pl.Int64),
        "own_gq": pl.Int64, "pe": pl.Int64, "sr": pl.Int64, "cg": pl.Int64,
        "rd": pl.Float64, "cnq": pl.Float64,
    }  # fmt: skip
    df = pl.DataFrame(lines, schema_overrides=schema, infer_schema_length=None)
    df.write_parquet(path)
    return path


def build_vedette_results(data: Path) -> None:
    """Family 1001's Vedette export (v1.4 format) and S3's own calls."""
    import pysam

    vdir = family_dir(data, "1001") / "svs" / "vedette"
    write_tsv(
        vdir / "1001.vedette.tsv",
        VEDETTE_COLUMNS,
        [[row[c] for c in VEDETTE_COLUMNS] for row in VEDETTE_ROWS],
    )
    build_vedette_parquet(vdir / "1001.vedette.parquet")
    write_tsv(vdir / "1001.vedette.qc.tsv", VEDETTE_QC_COLUMNS, VEDETTE_QC_ROWS)
    (vdir / "1001.vedette.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "vedette_version": VEDETTE_VERSION,
                "pon": "dp_founders300",
                "parquet": "1001.vedette.parquet",
                "export_nonpass_max_carrier_frac": 0.2,
                "family_id": "1001",
                "members": VEDETTE_MEMBERS,
                "rows": len(VEDETTE_ROWS),
                "generated": "2026-11-05T07:30:00",
                "cohort": "DEMO",
                "model_version": "v5n",
                "min_carrier_gq": 0,
                "events_pass_only": True,
            }
        )
    )
    sdir = sample_dir(data, "S3") / "svs" / "vedette"
    sdir.mkdir(parents=True, exist_ok=True)
    plain = sdir / "S3.filtered.vcf"
    plain.write_text(
        _VEDETTE_SAMPLE_VCF.format(del_pos=VEDETTE_DEL[0], del_end=VEDETTE_DEL[1])
    )
    pysam.tabix_compress(str(plain), str(plain) + ".gz", force=True)
    pysam.tabix_index(str(plain) + ".gz", preset="vcf", force=True)
    plain.unlink()


# ---------------------------------------------------------------------------
# The denovo step (opt-in: it changes 1001's de novo table, badge and tabs)
# ---------------------------------------------------------------------------

DENOVO_LABEL = "dnm_v2"

#: As ghfc-ngs ``denovo_tables`` writes them (DNM_COLUMNS, QC_COLUMNS).
DNM_COLUMNS = [
    "family_id", "child", "father", "mother", "child_sex", "chrom", "pos", "ref", "alt",
    "var_type", "inheritance_model", "genes", "consequences", "wombat_child_gt",
    "wombat_child_dp", "wombat_child_gq", "wombat_child_vaf", "cluster_n",
    "nearby_calls", "child_ref", "child_alt", "child_alt_fwd", "child_alt_rev",
    "child_ref_fwd", "child_ref_rev", "child_alt_raw", "child_vaf", "child_binom_p",
    "strand_p", "father_ref", "father_alt", "father_alt_raw", "mother_ref",
    "mother_alt", "mother_alt_raw", "sibs_called", "sibs_with_alt", "origin",
    "origin_evidence", "origin_status", "flags", "strict",
]  # fmt: skip
DNM_QC_COLUMNS = [
    "family_id", "child", "father", "mother", "child_sex", "n_candidates", "n_strict",
    "n_strict_snv", "n_strict_indel", "ti_fraction", "median_vaf_strict",
    "n_parent_alt", "n_child_mosaic", "n_sib_shared", "n_paternal", "n_maternal",
    "callable_bp", "callable_unmasked_bp", "rate_per_gb", "callable_status",
]  # fmt: skip
DNM_COHORT_QC_COLUMNS = DNM_QC_COLUMNS + [
    "sampleqc_flags", "qc_reference", "qc_low", "qc_high", "qc",
]  # fmt: skip

#: S3's two candidates: the SHANK3 de novo, strict and paternal; the PLAIN
#: call, in a homopolymer with a read in the mother (not strict), which a
#: curator validated de novo: the filter hides a curated call.
DNM_ROWS = [
    ["1001", "S3", "S1", "S2", "male", "chr22", "50674000", "G", "A", "SNV",
     "heterozygous", "SHANK3", "missense_variant", "0/1", "30", "50", "0.5", "0", "0",
     "15", "14", "7", "7", "8", "7", "14", "0.4828", "1", "1", "30", "0", "0", "28",
     "0", "0", ".", ".", "paternal", "3", "phased", ".", "yes"],
    ["1001", "S3", "S1", "S2", "male", "chr2", "2000", "G", "T", "SNV",
     "heterozygous", "PLAIN", "missense_variant", "0/1", "25", "30", "0.3", "0", "1",
     "17", "8", "4", "4", "9", "8", "9", "0.32", "0.11", "1", "25", "0", "0", "22",
     "1", "1", ".", ".", ".", ".", "unphased", "TR_HOMOPOLYMER,PARENT_ALT_POSSIBLE",
     "no"],
]  # fmt: skip
#: S3: one strict on the autosomes, over 2.3 Gb; the cohort calls it high.
DNM_QC_ROW = [
    "1001", "S3", "S1", "S2", "male", "2", "1", "1", "0", "1.0", "0.4828", "1", "0",
    "0", "1", "0", "2640000000", "2300000000", "0.4348", "ok",
]  # fmt: skip
DNM_COHORT_QC_EXTRA = ["POSSIBLE_CONTAMINATION(S3,)", "fixed", "15.0", "40.0", "low"]

#: The cohort QC table once the cohort has a genome QC samples table
#: (``denovo_tables`` COHORT_QC_COLUMNS, in its order): S3 is a cell line,
#: high, held to the rl150 children, half its phased SNVs paternal.
DNM_GENOME_QC_COLUMNS = DNM_QC_COLUMNS + [
    "sampleqc_flags", "seq_class", "genomeqc_flags", "qc_reference", "qc_low",
    "qc_high", "qc", "n_phased_strict_snv", "paternal_share", "paternal_p",
    "snv_c_a", "snv_c_g", "snv_c_t", "snv_t_a", "snv_t_c", "snv_t_g",
    "spectrum_cosine", "n_indel_candidates", "indel_per_snv", "indel_1bp_share",
    "indel_ins_share", "indel_tr_share", "expected_germline_share", "qc_flags",
]  # fmt: skip
DNM_GENOME_QC_EXTRA = [
    "POSSIBLE_CONTAMINATION(S3,)", "rl150", "CELL_LINE", "cohort:rl150", "7.6",
    "48.5", "high", "522", "0.4713", "1.2e-42", "0.1700", "0.0600", "0.2300",
    "0.1200", "0.2200", "0.2000", "0.8812", "293", "0.2001", "0.7100", "0.3400",
    "0.6600", "0.0424", "CELL_LINE,NOT_GERMLINE_LIKE",
]  # fmt: skip

DENOVO_VALIDATION = [
    "1001", "chr2:2000:G:T", "S3", "curator", "de novo", "present", "", "0",
    "2026-11-14T09:00:00",
]  # fmt: skip


def _inputs(path: Path, wombat_config: str, cohort: str = "") -> None:
    lines = [
        "#inputs\tv1", "#step\tdenovo", f"#label\t{DENOVO_LABEL}",
        f"#wombat_config\t{wombat_config}", "#masks\tdenovo_masks_v1",
        "#ref_name\tGRCh38_GIABv3", "#bin\t1000",
    ]  # fmt: skip
    if cohort:
        lines.append(f"#cohort\t{cohort}")
        rows = "1001\tS3\tS1\tS2\t1\tyes\tyes\n"
    else:
        lines.append("#family\t1001")
        rows = snapshot_rows([r for r in DEMO_PEDIGREE if r[0] == "1001"], "yes", "yes")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n" + rows)


def add_denovo_calls(
    data: Path, cohort: bool = True, validation: bool = True, genome_qc: bool = False
) -> None:
    """The denovo step's tables for 1001 and DEMO, on 1001's ``rare_denovo``.

    The Wombat table gains the PLAIN call; the cohort tables are written a
    second later than the family's, so the family page reads them. Opt-in.
    ``genome_qc``: the cohort QC table as written with a genome QC samples
    table, S3 a cell line (``DNM_GENOME_QC_EXTRA``).
    """
    wombat = family_dir(data, "1001") / "wombat"
    write_tsv(
        wombat / "1001.rare.vep1.annotated.rare_denovo.tsv",
        WOMBAT_COLUMNS,
        [WOMBAT_ROWS[0], WOMBAT_ROWS[5]],
    )
    fam = family_dir(data, "1001") / "denovo"
    write_tsv(fam / f"1001.{DENOVO_LABEL}.dnm.tsv", DNM_COLUMNS, DNM_ROWS)
    write_tsv(fam / f"1001.{DENOVO_LABEL}.qc.tsv", DNM_QC_COLUMNS, [DNM_QC_ROW])
    _inputs(fam / f"1001.{DENOVO_LABEL}.inputs.tsv", "rare_denovo")
    if cohort:
        demo = data / "cohorts" / "DEMO" / "denovo"
        write_tsv(
            demo / f"DEMO.{DENOVO_LABEL}.dnm.tsv",
            DNM_COLUMNS + ["recurrence_families"],
            [r + ["0"] for r in DNM_ROWS],
        )
        write_tsv(
            demo / f"DEMO.{DENOVO_LABEL}.qc.tsv",
            DNM_GENOME_QC_COLUMNS if genome_qc else DNM_COHORT_QC_COLUMNS,
            [DNM_QC_ROW + (DNM_GENOME_QC_EXTRA if genome_qc else DNM_COHORT_QC_EXTRA)],
        )
        _inputs(demo / f"DEMO.{DENOVO_LABEL}.inputs.tsv", "rare_denovo", "DEMO")
        later = fam.stat().st_mtime + 1
        for p in demo.iterdir():
            os.utime(p, (later, later))
    if validation:
        path = data / "validations" / "snvs.tsv"
        if not path.exists():
            write_tsv(path, VALIDATION_COLUMNS, [])
        with open(path, "a") as f:
            f.write("\t".join(DENOVO_VALIDATION) + "\n")


# ---------------------------------------------------------------------------
# SSC microarrays (GEM page)
# ---------------------------------------------------------------------------

SSC_CNV_COLUMNS = [
    "chromosome", "start", "stop", "size", "type", "FID", "IID", "indiv_type",
    "sex", "status", "inherited", "gene", "SPARK", "pLI", "Microarray", "freqCohort",
]  # fmt: skip
#: Family 11000: P1 has a de novo NRXN1 deletion, S1 one inherited from MO.
SSC_CNV_ROWS = [
    ["chr2", "51247294", "51311532", "64238", "DEL", "11000", "11000P1", "P1",
     "1", "P1", "denovo", "NRXN1", "SPARK_CNV", "Yes", "5533009006_R01C01", "0.020000"],
    ["chrX", "22672011", "23063857", "391846", "DEL", "11000", "11000S1", "S1",
     "2", "S1", "mother", "DDX53", "No", "No", "4719485076_R01C02", "0.040000"],
    ["chrX", "22672011", "23063857", "391846", "DEL", "11000", "11000MO", "MO",
     "2", "MO", "NA", "DDX53", "No", "No", "4719485076_R01C02", "0.040000"],
    ["chr16", "29650000", "30200000", "550000", "DEL", "12000", "12000P1", "P1",
     "1", "P1", "denovo", "KCTD13", "SPARK_CNV", "Yes", "6298039091_R02C01", "0.010000"],
]  # fmt: skip
SSC_FAMILY = {"11000": ["FA", "MO", "P1", "S1"], "12000": ["FA", "MO", "P1"]}
#: Probes every 5 kb on chr2 49-53 Mb, chrX 22-24 Mb and chr16 29-31 Mb.
SSC_PROBE_SPANS = [("2", 49_000_000, 53_000_000), ("16", 29_000_000, 31_000_000),
                   ("X", 22_000_000, 24_000_000)]  # fmt: skip


def build_ssc_arrays(root: Path) -> Path:
    """An SSC bedgraph folder as on the share: ``<FID><member>.{BAF,LRR}.bedgraph.gz``.

    Lines are ``chrom pos pos value`` (start = end), no ``chr``, bgzipped and
    tabix-indexed. A carrier's probes inside a call read LRR -0.5 and BAF 0/1.
    """
    import pysam

    folder = root / "ssc_bedgraphs"
    folder.mkdir(parents=True, exist_ok=True)
    calls = [
        (r[6], r[0].removeprefix("chr"), int(r[1]), int(r[2])) for r in SSC_CNV_ROWS
    ]
    for fid, codes in SSC_FAMILY.items():
        for code in codes:
            iid = f"{fid}{code}"
            for kind in ("LRR", "BAF"):
                plain = folder / f"{iid}.{kind}.bedgraph"
                with open(plain, "w") as fh:
                    for chrom, start, end in SSC_PROBE_SPANS:
                        for i, pos in enumerate(range(start, end, 5_000)):
                            inside = any(
                                c == iid and ch == chrom and s <= pos <= e
                                for c, ch, s, e in calls
                            )
                            if kind == "LRR":
                                value = (
                                    -0.5 if inside else round(0.05 * ((i % 7) - 3), 4)
                                )
                            else:
                                value = (
                                    (0.0 if i % 2 else 1.0)
                                    if inside
                                    else [0.0, 0.5, 1.0][i % 3]
                                )
                            fh.write(f"{chrom}\t{pos}\t{pos}\t{value}\n")
                pysam.tabix_compress(str(plain), f"{plain}.gz", force=True)
                pysam.tabix_index(f"{plain}.gz", preset="bed", force=True)
                plain.unlink()
    write_tsv(folder / "0c_SSC_CNVs_byVariant.txt", SSC_CNV_COLUMNS, SSC_CNV_ROWS)
    return folder


# ---------------------------------------------------------------------------
# Cohort allele frequencies (ghfc-ngs freq step, format 2)
# ---------------------------------------------------------------------------

#: Built by ghfc-ngs's freq_tables (``fixtures/freq/build.py``): DEMO's
#: families and four the accumulator alone holds, all synthetic.
FREQ_FIXTURE = Path(__file__).parent / "fixtures" / "freq" / "v2"
FREQ_LABEL = "freq_v1"


def add_freq(data: Path, cohort: str = "DEMO", current: Optional[str] = "v2") -> Path:
    """The freq step's accumulators of ``cohort``, under ``FREQ_LABEL``.

    ``v2`` is the fixture; ``v1``, the previous version a run keeps, is a copy
    with ``version: 1`` and no sites at all; ``v3`` is incomplete (no
    ``freq.json``), as a killed run leaves it. ``current`` names ``v2`` (or
    ``current=None``: no pointer, an increment-1 tree). Returns the label
    directory.
    """
    label_dir = data / "cohorts" / cohort / "freq" / FREQ_LABEL
    shutil.copytree(FREQ_FIXTURE, label_dir / "v2")
    v1 = label_dir / "v1"
    shutil.copytree(FREQ_FIXTURE, v1)
    info = json.loads((v1 / "freq.json").read_text())
    (v1 / "freq.json").write_text(json.dumps({**info, "version": 1, "families": 1}))
    import polars as pl

    sites = pl.read_parquet(v1 / "sites.parquet")
    sites.head(0).write_parquet(v1 / "sites.parquet")
    (label_dir / "v3").mkdir()
    if current is not None:
        (label_dir / "current").write_text(current + "\n")
    add_freq_shares(data)
    return label_dir


def add_freq_shares(data: Path) -> None:
    """The DEMO families' freq shares and their members' callable masks, where
    the pipeline writes them: ``families/…/<FID>/freq/`` and
    ``samples/…/<ID>/deepvariant/``."""
    from genetics_viz.utils.sharding import get_family_path, get_sample_path

    for f in sorted((FREQ_FIXTURE.parent / "shares").iterdir()):
        dest = get_family_path(data, f.name.split(f".{FREQ_LABEL}.")[0]) / "freq"
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copy(f, dest / f.name)
    for f in sorted((FREQ_FIXTURE.parent / "masks").iterdir()):
        dest = get_sample_path(data, f.name.split(".")[0]) / "deepvariant"
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copy(f, dest / f.name)


# ---------------------------------------------------------------------------
# mtDNA (ghfc-ngs mito step; opt-in: it adds the MT tabs)
# ---------------------------------------------------------------------------

MITO_LABEL = "mt_v1"

MITO_SAMPLE_COLUMNS = [
    "sample", "chrm_mean_depth", "chrm_median_depth", "nuclear_mean_depth",
    "mtcn", "ebv_copies_per_cell", "numt_floor", "haplogroup",
    "haplogroup_quality", "haplocheck_status", "contamination_level", "n_hom",
    "n_het", "n_low", "n_below_floor", "n_gatk_filtered", "status",
    "status_flags",
]  # fmt: skip
MITO_CALL_COLUMNS = [
    "pos", "ref", "alt", "variant_type", "region", "gene", "locus_class",
    "level", "alt_reads", "depth", "tier", "gatk_filter", "flags",
]  # fmt: skip
MITO_LINEAGE_COLUMNS = [
    "family_id", "sample", "father", "mother", "status", "haplogroup",
    "haplogroup_quality", "mother_haplogroup", "maternal_check",
    "maternal_compared", "maternal_mismatches", "siblings_compared",
    "sibling_mismatch",
]  # fmt: skip
MITO_TRANSMISSION_COLUMNS = [
    "family_id", "pos", "ref", "alt", "variant_type", "region", "gene",
    "locus_class", "sample", "father", "mother", "sample_status", "numt_floor",
    "called", "tier", "level", "alt_reads", "depth", "gatk_filter", "flags",
    "mother_level", "mother_alt_reads", "mother_depth", "shift", "transmission",
    "father_level", "transmission_flags",
]  # fmt: skip
MITO_SITE_COLUMNS = [
    "pos", "ref", "alt", "variant_type", "region", "gene", "locus_class",
    "n_samples", "hom_ac", "hom_an", "het_ac", "low_ac", "het_an",
    "max_het_level", "founders_hom_ac", "founders_hom_an", "founders_het_ac",
    "founders_het_an", "flags",
]  # fmt: skip
MITO_ARTEFACT_COLUMNS = [
    "pos", "ref", "alt", "low_carriers", "usable_samples", "share", "numt_rho",
    "reason",
]  # fmt: skip

#: Per sample: chrM depth, nuclear depth, mtCN, haplogroup (quality),
#: contamination, status. S1 (1001's father) is a cell line, S4 contaminated,
#: S5 hypermutated, S6 of low copy number. Family MTQ (added to DEMO's
#: pedigree by ``add_mito``) has a cell-line mother (MQ2) and a low-depth
#: child (MQ4). Invented values and IDs throughout.
MITO_SAMPLES = {
    "S1": (6200.0, 30.0, 413.3, "J1c2", 0.93, ".", "CELL_LINE", "EBV"),
    "S2": (2700.0, 30.0, 180.0, "H1c3", 0.96, ".", "OK", "."),
    "S3": (2625.0, 30.0, 175.0, "H1c3", 0.95, ".", "OK", "."),
    "S4": (2400.0, 30.0, 160.0, "U5a1", 0.88, "0.042", "CONTAMINATED", "haplocheck"),
    "S5": (3150.0, 30.0, 210.0, "K1a", 0.91, ".", "HYPERMUTATED", "n_het"),
    "S6": (825.0, 30.0, 55.0, "T2b", 0.90, ".", "LOW_MTCN", "mtcn"),
    "MQ1": (2550.0, 30.0, 170.0, "W3a", 0.92, ".", "OK", "."),
    "MQ2": (7800.0, 30.0, 520.0, "X2b", 0.94, ".", "CELL_LINE", "EBV"),
    "MQ3": (2700.0, 30.0, 180.0, "X2b", 0.94, ".", "OK", "."),
    "MQ4": (290.0, 30.0, 19.3, "X2b", 0.89, ".", "LOW_DEPTH", "depth"),
}

#: The quartet MTQ, appended to DEMO's pedigree: MQ1 father, MQ2 mother,
#: MQ3 and MQ4 their children.
MITO_QUARTET = [
    ("MTQ", "MQ1", "0", "0", "1", "1"),
    ("MTQ", "MQ2", "0", "0", "2", "1"),
    ("MTQ", "MQ3", "MQ1", "MQ2", "2", "2"),
    ("MTQ", "MQ4", "MQ1", "MQ2", "1", "1"),
]

#: The site columns: pos, ref, alt, type, region, gene, locus_class.
MITO_LOCI = {
    263: ("A", "G", "snv", "control", ".", "control"),
    302: ("A", "AC", "ins", "control", ".", "control"),
    4216: ("T", "C", "snv", "coding", "MT-ND1", "protein"),
    5460: ("G", "A", "snv", "coding", "MT-ND2", "protein"),
    9477: ("G", "A", "snv", "coding", "MT-CO3", "protein"),
    12684: ("G", "A", "snv", "coding", "MT-ND5", "protein"),
    16129: ("G", "A", "snv", "control", ".", "control"),
    750: ("A", "G", "snv", "coding", "MT-RNR1", "rRNA"),
    8860: ("A", "G", "snv", "coding", "MT-ATP6", "protein"),
    9150: ("A", "G", "snv", "coding", "MT-ATP6", "protein"),
    13708: ("G", "A", "snv", "coding", "MT-ND5", "protein"),
    15326: ("A", "G", "snv", "coding", "MT-CYB", "protein"),
    3243: ("A", "G", "snv", "coding", "MT-TL1", "tRNA"),
}

#: The transmission tables, both families: (pos, sample, called, tier, level,
#: filter, flags, transmission, transmission_flags). As ghfc-ngs#103 rules:
#: a would-be de novo or lost is ``uncertain`` with ``doubtful_call``
#: (filtered or flagged call), ``sample_not_ok`` or ``mother_not_ok``;
#: ``father_carrier`` marks a child's heteroplasmy the mother lacks and the
#: father carries at 1% or more.
MITO_TRANSMISSION = [
    # 1001: a homoplasmy all three carry, inherited from the mother.
    (263, "S1", "yes", "HOM", 0.998, "PASS", ".", ".", "."),
    (263, "S2", "yes", "HOM", 0.999, "PASS", ".", ".", "."),
    (263, "S3", "yes", "HOM", 0.997, "PASS", ".", "inherited", "."),
    # Length heteroplasmy, mother 30%, child 45%.
    (302, "S2", "yes", "HET", 0.30, "PASS", "length_heteroplasmy", ".", "."),
    (302, "S3", "yes", "HET", 0.45, "PASS", "length_heteroplasmy", "inherited", "."),
    # A clean de novo heteroplasmy: the mother's level from the counts.
    (5460, "S2", "no", "not_called", 0.002, ".", ".", ".", "."),
    (5460, "S3", "yes", "HET", 0.18, "PASS", ".", "de_novo", "."),
    # The cell-line father's heteroplasmy (greyed), also in the child; the
    # mother's trace is a low-support call under the floor.
    (4216, "S1", "yes", "HET", 0.25, "PASS", ".", ".", "."),
    (4216, "S2", "yes", "below_floor", 0.003, "PASS", "low_support", ".", "."),
    (4216, "S3", "yes", "HET", 0.06, "PASS", ".", "de_novo", "father_carrier"),
    # A mother's filtered call, not in the child: lost made uncertain.
    (9477, "S2", "yes", "HET", 0.12, "strand_bias", ".", ".", "."),
    (9477, "S3", "no", "not_called", 0.0, ".", ".", "uncertain", "doubtful_call"),
    # A heteroplasmy at a learned artefact site: de novo made uncertain.
    (12684, "S3", "yes", "HET", 0.07, "PASS", "artefact_site", "uncertain", "doubtful_call"),
    # A LOW-tier call only: hidden until the toggle is on.
    (16129, "S3", "yes", "LOW", 0.03, "PASS", ".", "uncertain", "."),
    (16129, "S2", "no", "not_called", 0.001, ".", ".", ".", "."),
    # A LOW-tier call at a site the annotation lists (MITOMAP Cfrm, ClinVar
    # P 2 stars): shown though LOW once the tables are annotated.
    (3243, "S3", "yes", "LOW", 0.04, "PASS", ".", "uncertain", "."),
    (3243, "S2", "no", "not_called", 0.002, ".", ".", ".", "."),
    # MTQ: the cell-line mother's heteroplasmy, absent in both children.
    (15326, "MQ2", "yes", "HET", 0.40, "PASS", ".", ".", "."),
    (15326, "MQ3", "no", "not_called", 0.0, ".", ".", "uncertain", "mother_not_ok"),
    (15326, "MQ4", "no", "not_called", 0.0, ".", ".", "uncertain", "sample_not_ok,mother_not_ok"),
    # Both children's heteroplasmy, absent in the mother.
    (13708, "MQ2", "no", "not_called", 0.0, ".", ".", ".", "."),
    (13708, "MQ3", "yes", "HET", 0.15, "PASS", ".", "uncertain", "mother_not_ok"),
    (13708, "MQ4", "yes", "HET", 0.11, "PASS", ".", "uncertain", "sample_not_ok,mother_not_ok"),
]  # fmt: skip

#: The cohort sites: pos -> (n_samples, hom_ac, het_ac, low_ac, max_het, fhom,
#: fhet, flags). AN is the cohort's ten samples, six of them founders.
MITO_SITES = {
    263: (10, 10, 0, 0, ".", 6, 0, "."),
    302: (3, 0, 3, 0, 0.45, 0, 2, "length_heteroplasmy"),
    750: (10, 10, 0, 0, ".", 6, 0, "homopolymer"),
    4216: (2, 0, 2, 0, 0.25, 0, 1, "."),
    5460: (1, 0, 1, 0, 0.18, 0, 0, "."),
    8860: (2, 0, 2, 0, 0.09, 0, 1, "numt_like"),
    9150: (1, 0, 1, 0, 0.06, 0, 1, "low_support"),
    9477: (1, 0, 1, 0, 0.12, 0, 1, "."),
    12684: (3, 0, 1, 2, 0.07, 0, 0, "artefact_site,recurrent_low"),
    13708: (2, 0, 2, 0, 0.15, 0, 0, "."),
    15326: (1, 0, 1, 0, 0.40, 0, 1, "."),
    16129: (1, 0, 0, 1, ".", 0, 0, "."),
    3243: (1, 0, 0, 1, ".", 0, 0, "."),
}
MITO_FOUNDERS = 6

MITO_ARTEFACTS = [
    (12684, 3, 10, 0.3, -0.81, "recurrent_low_numt_like"),
    (8860, 2, 10, 0.2, -0.74, "numt_like"),
]

_MITO_PARENTS = {"S3": ("S1", "S2"), "MQ3": ("MQ1", "MQ2"), "MQ4": ("MQ1", "MQ2")}
_MITO_FAMILY = {"S1": "1001", "S2": "1001", "S3": "1001", "S4": "1002",
                "S5": "AU-X-1", "S6": "AU-X-1", "MQ1": "MTQ", "MQ2": "MTQ",
                "MQ3": "MTQ", "MQ4": "MTQ"}  # fmt: skip
#: The families with family tables.
MITO_FAMILIES = ("1001", "MTQ")


def _mito_floor(mtcn: float) -> float:
    return round(max(0.01, 3 / (1 + mtcn)), 4)


def _mito_calls(sid: str) -> List:
    """A sample's calls at 1% or more (``calls.tsv``)."""
    return [
        t for t in MITO_TRANSMISSION if t[1] == sid and t[2] == "yes" and t[4] >= 0.01
    ]


def _mito_sample_row(sid: str) -> List:
    depth, nuclear, mtcn, hap, quality, contamination, status, flags = MITO_SAMPLES[sid]
    calls = _mito_calls(sid)
    by_tier = {k: sum(1 for t in calls if t[3] == k) for k in ("HOM", "HET", "LOW")}
    if _MITO_FAMILY[sid] not in MITO_FAMILIES:
        by_tier = {"HOM": 38, "HET": 2 if status != "HYPERMUTATED" else 41, "LOW": 3}
    return [
        sid, depth, depth - 25, nuclear, mtcn, "0.0" if status != "CELL_LINE" else "48.5",
        _mito_floor(mtcn), hap, quality, "YES" if contamination != "." else "NO",
        contamination, by_tier["HOM"], by_tier["HET"], by_tier["LOW"],
        sum(1 for t in MITO_TRANSMISSION if t[1] == sid and t[3] == "below_floor"),
        sum(1 for t in calls if t[5] != "PASS"), status, flags,
    ]  # fmt: skip


def _mito_locus(pos: int) -> List:
    ref, alt, vtype, region, gene, cls = MITO_LOCI[pos]
    return [pos, ref, alt, vtype, region, gene, cls]


def _mito_level(pos: int, sid: str) -> Optional[float]:
    return next((t[4] for t in MITO_TRANSMISSION if t[0] == pos and t[1] == sid), None)


def _mito_reads(level: float, depth: int = 2600) -> int:
    return round(level * depth)


def _mito_transmission_rows(fid: str) -> List[List]:
    rows = []
    for pos, sid, called, tier, level, gatk, flags, trans, tflags in MITO_TRANSMISSION:
        if _MITO_FAMILY[sid] != fid:
            continue
        father, mother = _MITO_PARENTS.get(sid, (".", "."))
        depth = 2600
        if mother != ".":
            m_level = _mito_level(pos, mother) or 0.0
            m_cells = [m_level, _mito_reads(m_level), depth, round(level - m_level, 4)]
            f_level = _mito_level(pos, father) or 0.0
        else:
            m_cells, f_level = [".", ".", ".", "."], "."
        rows.append(
            [fid, *_mito_locus(pos), sid, father, mother, MITO_SAMPLES[sid][6],
             _mito_floor(MITO_SAMPLES[sid][2]), called, tier, level,
             _mito_reads(level), depth, gatk, flags, *m_cells, trans, f_level,
             tflags]
        )  # fmt: skip
    return rows


#: The annotation bundle's columns (ghfc-ngs#117), appended after the
#: transmission and sites tables' own when ``mito_annotation`` is set.
MITO_ANNOTATION_COLUMNS = [
    "consequence", "codon_change", "aa_change", "gnomad_an", "gnomad_ac_hom",
    "gnomad_af_hom", "gnomad_ac_het", "gnomad_af_het", "gnomad_max_hl",
    "gnomad_filters", "helix_ac_hom", "helix_af_hom", "helix_ac_het",
    "helix_af_het", "helix_max_arf", "mitomap_genbank_af", "mitomap_status",
    "mitomap_disease", "mitomap_homoplasmy", "mitomap_heteroplasmy",
    "clinvar_id", "clinvar_sig", "clinvar_stars", "clinvar_disease",
    "apogee2_score", "apogee2_class", "mitotip_score", "mitotip_quartile",
    "pon_mt_trna_prediction", "pon_mt_trna_probability", "mlc_score",
    "mlc_mod", "phylotree_marker",
]  # fmt: skip

#: Invented evidence per position (the rest ``.``), shaped as the bundle
#: writes it. 3243 is listed (MITOMAP Cfrm, ClinVar P 2 stars) with MitoTIP
#: past its cut-off; 5460 a rare missense past APOGEE 2's; 9477 a missense
#: with ClinVar LP at 1 star (not listed) and two MITOMAP records; 263 and 750
#: common haplogroup markers; 4216 a common missense; 8860 an overlap-style
#: consequence pair.
MITO_ANNOTATION = {
    263: {"consequence": "upstream_gene_variant", "gnomad_an": "56434",
          "gnomad_ac_hom": "55800", "gnomad_af_hom": "0.9888",
          "gnomad_ac_het": "3", "gnomad_af_het": "5.3e-05", "helix_af_hom": "0.982",
          "mitomap_genbank_af": "0.976", "mitomap_status": "Reported",
          "mlc_score": "0.12", "phylotree_marker": "yes"},
    750: {"consequence": "non_coding_transcript_exon_variant",
          "gnomad_af_hom": "0.9813", "gnomad_af_het": "0.0001",
          "mlc_score": "0.2", "phylotree_marker": "yes"},
    3243: {"consequence": "non_coding_transcript_exon_variant", "gnomad_an": "56434",
           "gnomad_ac_hom": "0", "gnomad_af_hom": "0", "gnomad_ac_het": "12",
           "gnomad_af_het": "0.0002", "gnomad_max_hl": "0.4",
           "mitomap_status": "Cfrm", "mitomap_disease": "Invented disease A",
           "mitomap_heteroplasmy": "+", "clinvar_id": "900001",
           "clinvar_sig": "Pathogenic", "clinvar_stars": "2",
           "clinvar_disease": "Invented disease A", "mitotip_score": "16.2",
           "mitotip_quartile": "Q1", "pon_mt_trna_prediction": "pathogenic",
           "pon_mt_trna_probability": "0.9", "mlc_score": "0.9", "mlc_mod": "0.9"},
    4216: {"consequence": "missense_variant", "codon_change": "Tac/Cac",
           "aa_change": "Y304H", "gnomad_af_hom": "0.0912", "gnomad_af_het": "0.0003",
           "helix_af_hom": "0.0897", "apogee2_score": "0.08",
           "apogee2_class": "Likely-benign", "mlc_score": "0.3",
           "phylotree_marker": "yes"},
    5460: {"consequence": "missense_variant", "codon_change": "Gcc/Acc",
           "aa_change": "A331T", "gnomad_af_hom": "0.0004", "gnomad_af_het": "0",
           "apogee2_score": "0.62", "apogee2_class": "VUS+", "mlc_score": "0.6",
           "mlc_mod": "0.5"},
    8860: {"consequence": "missense_variant,synonymous_variant",
           "aa_change": "T112A,T112T", "gnomad_af_hom": "0.9", "mlc_score": "0.1"},
    9477: {"consequence": "missense_variant", "aa_change": "V91I",
           "gnomad_af_hom": "0.02", "mitomap_status": "Reported ; Reported",
           "mitomap_disease": "Invented disease B ; Invented disease C",
           "clinvar_id": "900002", "clinvar_sig": "Likely_pathogenic",
           "clinvar_stars": "1", "apogee2_score": "0.3", "mlc_score": "0.5"},
}  # fmt: skip


def _mito_annotation(pos: int) -> List[str]:
    values = MITO_ANNOTATION.get(pos, {})
    return [values.get(c, ".") for c in MITO_ANNOTATION_COLUMNS]


def add_mito(
    data: Path, cohort: Optional[str] = "DEMO", annotation: bool = False
) -> None:
    """The mito step's tables: every sample's, the family tables of 1001 and
    MTQ (appended to DEMO's pedigree) and, unless ``cohort`` is ``None``, the
    cohort's (``mt_v1``). ``annotation`` appends the bundle's columns to the
    transmission and sites tables, as ``mito_annotation`` does."""
    pedigree = data / "cohorts" / "DEMO" / "DEMO.pedigree.tsv"
    with open(pedigree, "a") as fh:
        fh.write("".join("\t".join(r) + "\n" for r in MITO_QUARTET))
    for sid in MITO_SAMPLES:
        mdir = sample_dir(data, sid) / "mito"
        write_tsv(mdir / f"{sid}.{MITO_LABEL}.tsv", MITO_SAMPLE_COLUMNS,
                  [_mito_sample_row(sid)])  # fmt: skip
        write_tsv(
            mdir / f"{sid}.{MITO_LABEL}.calls.tsv",
            MITO_CALL_COLUMNS,
            [
                [*_mito_locus(t[0]), t[4], _mito_reads(t[4]), 2600, t[3], t[5], t[6]]
                for t in _mito_calls(sid)
            ],
        )
    for fid in MITO_FAMILIES:
        _add_mito_family(data, fid, annotation)
    if cohort is None:
        return
    cdir = data / "cohorts" / cohort / "mito"
    samples = []
    for sid, family in _MITO_FAMILY.items():
        row = _mito_sample_row(sid)
        check = "PASS" if sid in _MITO_PARENTS else "NO_MOTHER"
        founder = "no" if sid in _MITO_PARENTS or sid == "S6" else "yes"
        samples.append([row[0], family, founder, *row[1:], check, "."])
    write_tsv(
        cdir / f"{cohort}.{MITO_LABEL}.samples.tsv",
        MITO_SAMPLE_COLUMNS[:1] + ["family_id", "founder"] + MITO_SAMPLE_COLUMNS[1:]
        + ["maternal_check", "sibling_mismatch"],
        samples,
    )  # fmt: skip
    n, f = len(MITO_SAMPLES), MITO_FOUNDERS
    extra = MITO_ANNOTATION_COLUMNS if annotation else []
    write_tsv(
        cdir / f"{cohort}.{MITO_LABEL}.sites.tsv",
        MITO_SITE_COLUMNS + extra,
        [
            [*_mito_locus(pos), ns, hom, n, het, low, n, mx, fhom, f, fhet, f, flags]
            + (_mito_annotation(pos) if annotation else [])
            for pos, (ns, hom, het, low, mx, fhom, fhet, flags) in MITO_SITES.items()
        ],
    )
    write_tsv(
        cdir / f"{cohort}.{MITO_LABEL}.artefacts.tsv",
        MITO_ARTEFACT_COLUMNS,
        [[pos, *MITO_LOCI[pos][:2], *rest] for pos, *rest in MITO_ARTEFACTS],
    )


def _add_mito_family(data: Path, fid: str, annotation: bool = False) -> None:
    fdir = family_dir(data, fid) / "mito"
    lineage = []
    for sid in [s for s, f in _MITO_FAMILY.items() if f == fid]:
        father, mother = _MITO_PARENTS.get(sid, (".", "."))
        if mother != ".":
            check = ["PASS", 39, 0]
            mother_hap = MITO_SAMPLES[mother][3]
        else:
            check, mother_hap = ["NO_MOTHER", ".", "."], "."
        siblings = [
            k
            for k, v in _MITO_PARENTS.items()
            if v == _MITO_PARENTS.get(sid) and k != sid
        ]
        lineage.append(
            [fid, sid, father, mother, MITO_SAMPLES[sid][6], MITO_SAMPLES[sid][3],
             MITO_SAMPLES[sid][4], mother_hap, *check, len(siblings),
             "no" if siblings else "."]
        )  # fmt: skip
    write_tsv(fdir / f"{fid}.{MITO_LABEL}.lineage.tsv", MITO_LINEAGE_COLUMNS, lineage)
    rows = _mito_transmission_rows(fid)
    if annotation:
        rows = [r + _mito_annotation(r[1]) for r in rows]
    write_tsv(
        fdir / f"{fid}.{MITO_LABEL}.transmission.tsv",
        MITO_TRANSMISSION_COLUMNS + (MITO_ANNOTATION_COLUMNS if annotation else []),
        rows,
    )
    members = [r for r in DEMO_PEDIGREE + MITO_QUARTET if r[0] == fid]
    (fdir / f"{fid}.{MITO_LABEL}.inputs.tsv").write_text(
        f"#inputs v1\n#step mito\n#label {MITO_LABEL}\n" + snapshot_rows(members)
    )


# ---------------------------------------------------------------------------
# ghfc-ngs mei step (MEGAnE): the cohort's candidates table
# ---------------------------------------------------------------------------

MEI_LABEL = "megane111"
MEI_COLUMNS = [
    "sample", "chrom", "pos", "mei_class", "subfamily", "subfamily_age", "gene",
    "transcript", "consequence", "location", "splice_distance", "worst_consequence", "me_strand",
    "orientation", "element_span", "element_length", "full_length", "tsd_length",
    "polya", "impact", "gnomad_af", "longread_af", "internal_af", "filter",
    "cn_conf", "rescue", "gt", "transmission", "masked", "known_pathogenic",
    "sample_flag", "composite_score",
]  # fmt: skip
SHANK3_ENSG = "ENSG00000251322"
#: S3, the 1001 child: a de novo Alu in a SHANK3 exon, an L1 from its father
#: (common in gnomAD-SV; intronic on MANE, in a minor transcript's 5' UTR), a masked SVA. S1 carries the L1 and an old Alu at a
#: ClinVar site in a UTR. S4 (1002) has an Alu in SHANK3 too: a gene hit in
#: two families. S5 (AU-X-1) an intergenic Alu, in a library the pipeline
#: flagged as noisy (``sample_flag`` and the samples table).
MEI_ROWS: List[Sequence] = [
    ("S3", "chr22", 51150000, "ALU", "AluYa5", "human_specific", SHANK3_ENSG,
     "ENST00000414786.6", "coding", "exon 5/22", ".", "coding", "+", "sense", "0-281", 281,
     ".", 15, "yes", "exonic", "0.0", "0.0", "0.166667", "PASS", "H", ".", "0/1",
     "absent_in_parents", 0, ".", ".", "6.1667"),
    ("S3", "chr2", 1000000, "LINE1", "L1HS", "human_specific", "ENSG00000138688",
     "ENST00000264380.9", "intron", "intron 3/71", 2100, "utr5", "-", "antisense",
     "5100-6032", 932, "no", 12, "yes", "genic", "0.2", "0.31", "0.333333", "PASS",
     "H", ".", "0/1", "inherited_father", 0, ".", ".", "3.3833"),
    ("S3", "chr1", 125000000, "SVA", "SVA_F", "human_specific", ".", ".",
     "intergenic", ".", ".", "intergenic", "+", ".", ".", ".", ".", 0, ".", "intergenic", "0.0",
     "0.0", "0.166667", "PASS", "L", "R2", "0/1", "absent_in_parents", 1, ".", ".", "3.6667"),
    ("S1", "chr2", 1000000, "LINE1", "L1HS", "human_specific", "ENSG00000138688",
     "ENST00000264380.9", "intron", "intron 3/71", 2100, "utr5", "-", "antisense",
     "5100-6032", 932, "no", 12, "yes", "genic", "0.2", "0.31", "0.333333", "PASS",
     "H", ".", "0/1", ".", 0, ".", ".", "3.3833"),
    ("S1", "chr7", 5000, "ALU", "AluSx", "old", "ENSG00000000004",
     "ENST00000000004.1", "utr3", "exon 4/4", ".", "utr3", "+", "sense", "0-290", 290,
     ".", 9, "yes", "exonic", "0.001", "0.0", "0.166667", "PASS", "H", ".", "0/1", ".", 0,
     "VCV000012345", ".", "5.1647"),
    ("S4", "chr22", 51150010, "ALU", "AluY", "young", SHANK3_ENSG,
     "ENST00000414786.6", "coding", "exon 5/22", ".", "coding", "-", "antisense", "3-280",
     277, ".", 14, "yes", "exonic", "0.0", "0.0", "0.166667", "PASS", "H", ".", "0/1", ".", 0, ".",
     ".", "6.1667"),
    ("S5", "chr3", 2000, "ALU", "AluYb8", "human_specific", ".", ".", "intergenic",
     ".", ".", "intergenic", "+", ".", "0-281", 281, ".", 11, "no", "intergenic", "0.0", "0.0",
     "0.166667", "PASS", "H", ".", "1/1", ".", 0, ".", "private_excess", "5.1667"),
]  # fmt: skip


MEI_SAMPLES = [
    ("S1", 1520, 4, 0), ("S2", 1490, 3, 0), ("S3", 1610, 6, 0),
    ("S4", 1505, 2, 0), ("S5", 2300, 560, 1),
]  # fmt: skip


def add_mei(data: Path, cohort: str = "DEMO", label: str = MEI_LABEL) -> Path:
    """The mei step's cohort candidates table (``<cohort>.<label>.candidates.tsv.gz``)
    and its samples table (``<cohort>.<label>.samples.tsv``)."""
    write_tsv(
        data / "cohorts" / cohort / "mei" / "megane" / f"{cohort}.{label}.samples.tsv",
        ["sample", "pass_calls", "private_calls", "private_excess"],
        MEI_SAMPLES,
    )
    return write_tsv(
        data / "cohorts" / cohort / "mei" / "megane"
        / f"{cohort}.{label}.candidates.tsv.gz",
        MEI_COLUMNS,
        MEI_ROWS,
        gz=True,
    )  # fmt: skip


# ---------------------------------------------------------------------------
# Parquet copies of the cohort tables (ghfc-ngs#140, modules/parquet/scripts/tsv_parquet)
# ---------------------------------------------------------------------------

#: The cohort tables ghfc-ngs copies to Parquet, under ``cohorts/<C>/``.
PARQUET_TABLES = (
    "wombat/*.results.tsv",
    "denovo/*.dnm.tsv",
    "roh/*.roh.tsv",
    "roh/*.roh_genes.tsv",
    "str/expansionhunter/*.genotypes.tsv",
    "svs/wisecondorx/*_aberrations.bed",
)
#: ``tsv_parquet``'s ID_COLUMNS: always text.
PARQUET_ID_COLUMNS = {
    "family_id", "FID", "fid", "sample", "sample_id", "IID", "IID1", "IID2",
    "child", "father", "mother", "barcode", "#CHROM", "CHROM", "chrom", "chr",
}  # fmt: skip


def _parquet_typed(column):
    """``tsv_parquet.typed``: Int64 when every value reads back as written,
    else Float64 when every value is a number, else as it is."""
    import polars as pl

    values = column.drop_nulls()
    if values.len() == 0:
        return column
    ints = values.cast(pl.Int64, strict=False)
    if ints.null_count() == 0 and (ints.cast(pl.String) == values).all():
        return column.cast(pl.Int64)
    if values.str.contains(r"^[+-]?[0-9]+$").all():
        return column
    floats = values.cast(pl.Float64, strict=False)
    if floats.null_count() == 0:
        return column.cast(pl.Float64)
    return column


def write_parquet_copy(
    table: Path, family_of: Optional[Dict[str, str]] = None
) -> Optional[Path]:
    """The Parquet copy ghfc-ngs writes beside ``table``: its columns, typed,
    ``.`` and empty cells null, sorted by family and sample. ``family_of``
    (sample -> family) adds the Wombat copy's ``family_id``, first. A table
    with no header gets none (the pipeline re-merges it first)."""
    import polars as pl

    first = table.read_text().split("\n", 1)[0]
    out = table.with_suffix(".parquet")
    if not first.strip():
        if table.read_text().strip():
            return None
        pl.DataFrame().write_parquet(out)
        return out
    df = pl.read_csv(
        table,
        separator="\t",
        infer_schema=False,
        quote_char=None,
        null_values=[".", ""],
    )
    if family_of is not None:
        df = df.with_columns(
            pl.col("sample").replace_strict(family_of, default=None).alias("family_id")
        ).select(["family_id", *df.columns])
    df = df.with_columns(
        [_parquet_typed(df[c]) for c in df.columns if c not in PARQUET_ID_COLUMNS]
    )
    keys = [
        c for c in ("family_id", "sample", "child", "IID", "barcode") if c in df.columns
    ][:2]
    df = df.sort(keys, maintain_order=True, nulls_last=True)
    df.write_parquet(out, compression="zstd", row_group_size=20_000)
    return out


def add_parquet_copies(data: Path, cohort: str = "DEMO") -> List[Path]:
    """Parquet copies of ``cohort``'s large tables, as ghfc-ngs#140 writes
    them. Opt-in: the readers then read the copies, not the TSVs."""
    cohort_dir = data / "cohorts" / cohort
    family_of: Dict[str, str] = {}
    pedigree = cohort_dir / f"{cohort}.pedigree.tsv"
    for line in pedigree.read_text().splitlines()[1:]:
        fields = line.split("\t")
        if len(fields) > 1:
            family_of.setdefault(fields[1], fields[0])
    written = []
    for pattern in PARQUET_TABLES:
        for table in sorted(cohort_dir.glob(pattern)):
            copy = write_parquet_copy(
                table, family_of if pattern.startswith("wombat/") else None
            )
            if copy is not None:
                written.append(copy)
    return written
