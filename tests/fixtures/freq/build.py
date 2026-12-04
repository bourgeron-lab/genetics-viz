"""Build the ghfc-ngs `freq` fixture (format 2) with ghfc-ngs's own freq_tables.

    uv run python tests/fixtures/freq/build.py /path/to/ghfc-ngs

Needs bcftools, bgzip and tabix on the PATH; CI has none, so the outputs are
committed (``tests/fixtures/freq/v2/``) and this script is only rerun when the
format changes. ``datagen.add_freq`` copies the version into a data directory.

Every ID is synthetic: datagen's DEMO families (1001, 1002, AU-X-1, members
S1-S6) and four families that only the accumulator holds (FX01-FX04).

What the fixture is for:

- 1001's Wombat variants (``datagen.WOMBAT_ROWS``) are in the families' rare
  splits, except chr2:2000, so its AN comes from the arrays (S4 has a mask gap
  there: AN 34, not 36);
- chr7:32100000 is carried by NovaSeq 6000 genomes only (1001 and FX01): the
  platform skew;
- chr1:1000 is carried by 1001 and by FX03 (CSA, so ``anc_other``, outside the
  group maximum);
- chr1:2000 AT>A is an indel of FX02, read at its anchor base;
- the members spread over every ancestry and platform group. S6 (MAGHREB, a
  child) has no platform label, so it counts in no platform group, and
  ``anc_maghreb.founders`` has nobody: an empty frame list and a zero-byte
  file, which read as zeros.

Beside ``v2/``, the families' shares (``shares/``) and the members' callable
masks (``masks/``) of datagen's three families, for the numbers outside a
family; ``datagen.add_freq`` puts them where the pipeline writes them.
"""

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABEL = "freq_v1"
COHORT = "DEMO"
#: Truncated chromosome lengths, just past the fixture's positions, so the AN
#: arrays stay small; chrX keeps PAR1 (10,001-2,781,479).
LENGTHS = {f"chr{i}": 5000 for i in range(1, 23)}
LENGTHS.update(chr7=33_000_000, chr22=51_000_000, chrX=71_000_000)

#: (family, sample, father, mother, sex 1/2, ancestry, platform)
MEMBERS = [
    ("1001", "S1", "", "", 1, "EUR", "novaseq_6000"),
    ("1001", "S2", "", "", 2, "EUR", "novaseq_6000"),
    ("1001", "S3", "S1", "S2", 1, "EUR", "novaseq_6000"),
    ("1002", "S4", "", "", 2, "AFR", "novaseq_x"),
    ("AU-X-1", "S5", "", "", 1, "EUR", "hiseq_x"),
    ("AU-X-1", "S6", "S5", "", 2, "MAGHREB", "unknown"),
    ("FX01", "P1", "", "", 1, "AMR", "novaseq_6000"),
    ("FX01", "P2", "", "", 2, "AMR", "novaseq_6000"),
    ("FX01", "P3", "P1", "P2", 2, "AMR", "novaseq_6000"),
    ("FX02", "Q1", "", "", 1, "EUR", "novaseq_x"),
    ("FX02", "Q2", "", "", 2, "EUR", "novaseq_x"),
    ("FX02", "Q3", "Q1", "Q2", 1, "EUR", "novaseq_x"),
    ("FX03", "R1", "", "", 1, "CSA", "mgi_dnbseq"),
    ("FX03", "R2", "", "", 2, "CSA", "mgi_dnbseq"),
    ("FX03", "R3", "R1", "R2", 2, "CSA", "mgi_dnbseq"),
    ("FX04", "T1", "", "", 1, "EUR", "hiseq_x"),
    ("FX04", "T2", "", "", 2, "EUR", "hiseq_x"),
    ("FX04", "T3", "T1", "T2", 1, "EUR", "hiseq_x"),
]

#: The rare split's records per family: (chrom, pos, ref, alt, {sample: GT}),
#: every other member 0/0. GQ 40, DP 30 unless the GT says otherwise.
RECORDS = {
    "1001": [
        ("chr1", 1000, "A", "C", {"S1": "0/1", "S3": "0/1"}),
        ("chr7", 32000000, "C", "T", {"S1": "0/1", "S3": "0/1"}),
        ("chr7", 32100000, "A", "G", {"S2": "0/1", "S3": "0/1"}),
        ("chr22", 50674000, "G", "A", {"S3": "0/1"}),
        ("chrX", 70000000, "T", "C", {"S2": "0/1", "S3": "1/1"}),
    ],
    "FX01": [
        ("chr7", 32100000, "A", "G", {"P1": "1/1", "P2": "0/1", "P3": "1/1"}),
    ],
    "FX02": [
        ("chr1", 2000, "AT", "A", {"Q1": "0/1", "Q3": "0/1"}),
        ("chr7", 32000000, "C", "T", {"Q2": "0/1"}),
    ],
    "FX03": [
        ("chr1", 1000, "A", "C", {"R1": "1/1", "R3": "0/1"}),
    ],
    "FX04": [
        ("chrX", 70000000, "T", "C", {"T2": "0/1"}),
    ],
}

#: Everyone callable everywhere, except S4 around chr2:2000.
GAPS = {"S4": ("chr2", 1500, 2500)}
#: The families whose shares and masks are kept: datagen's own.
DATAGEN_FAMILIES = ("1001", "1002", "AU-X-1")


def sh(cmd: str, cwd: Path) -> None:
    subprocess.run(cmd, shell=True, check=True, cwd=cwd)


def write_mask(work: Path, sample: str) -> str:
    name = f"{sample}.callable_gq20dp10.bed.gz"
    lines = []
    for chrom, length in LENGTHS.items():
        gap = GAPS.get(sample)
        if gap and gap[0] == chrom:
            lines += [f"{chrom}\t0\t{gap[1]}", f"{chrom}\t{gap[2]}\t{length}"]
        else:
            lines.append(f"{chrom}\t0\t{length}")
    (work / f"{sample}.bed").write_text("\n".join(lines) + "\n")
    sh(f"bgzip -c {sample}.bed > {name} && tabix -p bed {name}", work)
    return name


def write_vcf(work: Path, fid: str, samples: list[str]) -> str:
    header = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        *(f"##contig=<ID={c},length={n}>" for c, n in LENGTHS.items()),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    body = []
    for chrom, pos, ref, alt, gts in RECORDS.get(fid, []):
        cells = [f"{gts.get(s, '0/0')}:40:30" for s in samples]
        body.append(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:GQ:DP\t"
            + "\t".join(cells)
        )
    (work / f"{fid}.vcf").write_text("\n".join(header + body) + "\n")
    name = f"{fid}.rare.vcf.gz"
    sh(f"bgzip -c {fid}.vcf > {name} && tabix -p vcf {name}", work)
    return name


def main(ghfc_ngs: Path) -> None:
    script = ghfc_ngs / "modules" / "freq" / "scripts" / "freq_tables"
    if not script.is_file():
        sys.exit(f"no freq_tables under {ghfc_ngs}")
    py = sys.executable
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "ref.fai").write_text(
            "".join(f"{c}\t{n}\t0\t60\t61\n" for c, n in LENGTHS.items())
        )
        (work / "shares").mkdir()
        shares = []
        families = dict.fromkeys(m[0] for m in MEMBERS)
        for fid in families:
            members = [m for m in MEMBERS if m[0] == fid]
            ids = {m[1] for m in members}
            vcf = write_vcf(work, fid, [m[1] for m in members])
            rows = ["sample\tmask\tpx\tppar\tfounder\tancestry\tplatform"]
            for _, sid, father, mother, sex, anc, plat in members:
                founder = 0 if (father in ids or mother in ids) else 1
                px = 1 if sex == 1 else 2
                rows.append(
                    f"{sid}\t{write_mask(work, sid)}\t{px}\t2\t{founder}\t{anc}\t{plat}"
                )
            (work / f"{fid}.members.tsv").write_text("\n".join(rows) + "\n")
            sh(
                f"{py} {script} family --vcf {vcf} --members {fid}.members.tsv"
                f" --out-prefix shares/{fid}.{LABEL}",
                work,
            )
            shares.append(f"shares/{fid}.{LABEL}.share.tsv")
        sh(
            f"{py} {script} cohort --label {LABEL} --cohort {COHORT} --version 2"
            f" --shares {' '.join(shares)} --share-dirs shares --mask-dirs ."
            " --fai ref.fai --out v2",
            work,
        )
        out = HERE / "v2"
        for d in (out, HERE / "shares", HERE / "masks"):
            if d.exists():
                shutil.rmtree(d)
        # counts.parquet is the accumulator's numerator, which no reader needs
        shutil.copytree(
            work / "v2", out, ignore=shutil.ignore_patterns("counts.parquet")
        )
        (HERE / "shares").mkdir()
        (HERE / "masks").mkdir()
        for fid in DATAGEN_FAMILIES:
            for f in (work / "shares").glob(f"{fid}.{LABEL}.*"):
                if f.suffix == ".parquet" or f.name.endswith(".share.tsv"):
                    shutil.copy(f, HERE / "shares" / f.name)
            for m in MEMBERS:
                if m[0] == fid:
                    for ext in ("", ".tbi"):
                        name = f"{m[1]}.callable_gq20dp10.bed.gz{ext}"
                        shutil.copy(work / name, HERE / "masks" / name)
    print(f"wrote {out}, shares/ and masks/")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]).expanduser())
