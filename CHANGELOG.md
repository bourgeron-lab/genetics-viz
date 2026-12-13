# Changelog

All notable changes to genetics-viz will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.61.0] - 2026-12-13

### Changed
- **The cohort MEI tab loads in a fraction of a second, and uses a tenth of the memory.** The cohort's insertions table is kept as a Polars frame instead of a million Python dicts: on EAGER (1.1 million insertions, 729 genomes) the load went from 4.1 s to 0.08 s and from 1.9 GB to 184 MB. Filtering, ordering and the recurrent genes run on the frame, off the event loop, and only the rows shown become table rows. The family MEI sub-tab no longer builds the whole cohort's rows to keep its own. At most three cohorts' tables are kept in memory.
- **Search reads each cohort Wombat table once.** A table is kept until it or its Parquet copy changes (four at most): the next search over dataset_paper's 144 MB de novo table takes no time instead of 8.6 s. The rows, their badges and the curation are now built off the event loop, so a large search no longer freezes the app for other users.
- **The cohort De novo QC tab no longer freezes the app at each filter change.** It rebuilt every child's counts and turned the whole candidates table into rows each time, on the event loop: about 1 s on dataset_paper (665 children, 125,000 candidates). Both are now built once when the tab loads, and a filter change recomputes the shown children, summary, flags and curation check off the event loop, in 0.3 s.
- **Cohort tables are read from ghfc-ngs's Parquet copies when present** (ghfc-ngs#140, #141): the Wombat results, the de novo `dnm` table, the ROH `roh` and `roh_genes` tables, the STR genotypes and the WisecondorX aberrations. A copy is about ten times smaller, so it reads much faster over the share: CANDY_mpx's 58 MB Wombat de novo table went from 4.4 s to 0.6 s. The tables read the same either way. A copy is used unless it is more than ten minutes older than its table, as one left by an earlier run would be. Cohorts get their copies on their next run of those steps.

### Fixed
- **A cohort Wombat table written by a recent pywombat was taken for a headerless table.** Its header starts with pywombat's `acmg_*` columns, not `#CHROM`, so Search refused it and the Stats dialog could not count it (EAGER's re-merged de novo table). A header is now any first line naming `#CHROM`.

## [0.60.0] - 2026-12-13

### Added
- **A worse consequence on another transcript, in the MEI views** (ghfc-ngs#139). The step now reports the consequence on the gene's MANE Select transcript, so an insertion in a minor transcript's exon but in the MANE transcript's intron reads as intronic.
  - **New column "Other transcript"** (shown): a badge of the step's `worst_consequence` when another transcript has a more severe consequence than the one reported; empty otherwise, and for tables written before the column.
  - **Review dialog**: the Consequence line adds, for instance, "5' UTR on another transcript".

## [0.59.0] - 2026-12-12

### Added
- **Full-length L1, target-site duplication and poly(A) in the MEI views** (ghfc-ngs#137 and #138). A full-length L1 carries its own promoter and splice sites, and a target-site duplication with a poly(A) tail mark an insertion made the way L1, Alu and SVA insert themselves.
  - **New columns**: "Full length" (shown) and, under the column menu, "TSD (bp)" and "Poly(A)", from the step's `full_length`, `tsd_length` and `polya`. Tables written before them leave the columns empty.
  - **"Hide 5'-truncated L1"** leaves out L1 insertions the step found 5' truncated; Alu, SVA and L1s it could not tell are kept. Link key `mtrunc`.
  - **The review** adds "full length" or "5' truncated", the TSD length and whether the poly(A) tail is there to its "Inserted" line.

## [0.58.0] - 2026-12-12

### Added
- **Insertions near an exon, and gene constraint, in the MEI views.** An intronic insertion close to an exon can disrupt a gene, but until now the views offered no way to find one among thousands of intronic calls.
  - **"Max bp from exon"** keeps intronic insertions at most that far from an exon (the step's `splice_distance`); other consequences are kept. Link key `msd`.
  - **"Max LOEUF"** keeps insertions in genes whose gnomAD LOEUF, from GeneTrek, is at most the value; genes without one are left out. Link key `mloeuf`.
  - **A "Rare, at or near an exon" preset**: exonic, or intronic within 300 bp; from an active subfamily; below 1% in gnomAD-SV and the long-read catalogs; outside masked regions; not in a noisy library.

### Fixed
- **The cohort MEI tab could drop insertions in tier-1 genes when more than 5,000 rows matched.** It kept the 5,000 with the best pipeline score, which scores intronic insertions low, and only then sorted by gene tier. It now keeps the first 5,000 in the table's own order: ClinVar sites, then gene tier, consequence, rarity and score.

## [0.57.0] - 2026-12-11

### Added
- **Noisy libraries in the MEI views** (ghfc-ngs#133): the step now flags a sample whose library gives far more private insertions than the cohort's others (`sample_flag` `private_excess` on its rows, its counts in `<cohort>.<label>.samples.tsv`).
  - A **Library** column shows a "noisy library" badge on its rows; the review dialog says why.
  - A warning names each flagged sample with its counts, on its family's MEI sub-tab and on the cohort's MEI tab.
  - **The de novo preset leaves flagged samples out**; a "Hide noisy libraries" switch does the same in any view (`mnoisy` in the link). The other presets keep them.
  - Tables scored before ghfc-ngs#133 have neither the column nor the samples table: nothing is flagged.

## [0.56.0] - 2026-12-10

### Added
- **Corrected coverage on the copy-number views** (ghfc-ngs `cnv_cov_correct`, ghfc-ngs#119): ghfc-ngs now also writes each sample's coverage with regional GC and the coverage wave SVengers fitted divided out (`<ID>.cov_b250q1c`), and the controls cohort a panel of it (`cnv_panel/v<version>c/`, beside the raw one).
  - **The SV dialog's copy-number and read panels divide the corrected coverage by the corrected panel** when that panel is there and every sample shown has a corrected file; otherwise the raw coverage by the raw panel, as before, so a family is never drawn half one way and half the other. The panel label says which (`DEMO v1c`).
  - Karyotype and fit MAD still come from the cohort's fit table against the raw panel, the only one ghfc-ngs writes.
  - **The sample dialog's IGV coverage track** shows the corrected file when there is one, named "normalised, GC and wave corrected".
  - `copy_number.prefer_corrected` in `config/cnv.yaml` (default on) turns both off.
- **Mobile element insertions** (ghfc-ngs `mei` step, its cohort `candidates.tsv.gz`, ghfc-ngs#122 to #127).
  - **Family page: an MEI sub-tab in the SVs tab**, beside WisecondorX and Vedette, with the family's members' Alu, L1 and SVA insertions: consequence and exon, subfamily and its age, carrier and transmission, gene with its GeneTrek tier, orientation, inserted length, gnomAD-SV, long-read and cohort frequencies, ClinVar sites.
  - **Cohort page: an MEI tab** with every sample's insertions and the genes hit in two or more families.
  - **Presets**: rare at an exon (default), de novo candidates (absent in both parents, an active subfamily, rare, outside masked regions), known pathogenic site, rare, all; and filters for class, consequence, age, transmission, population and cohort frequency, masked regions, genesets and validation. Every choice is kept in the link.
  - **Review dialog**: what the step wrote, the family's calls at the site, IGV on the insertion with the carrier's and parents' reads (soft clips shown), links to UCSC, gnomAD SVs and ClinVar.
  - **Validations and diagnostics** of a new kind, MEI (`validations/meis.tsv`, `diagnostics/meis.tsv`), for curators and administrators; shown on the validation and diagnostic pages, the family's Diagnostics panel and its report.
  - Gene tiers come from GeneTrek, not from the pipeline.

## [0.55.0] - 2026-12-09

### Added
- **Evidence on the MT tabs** (ghfc-ngs `mito` step with `mito_annotation` set, ghfc-ngs#117): the family transmission table and the cohort sites and de novo tables gain an "Evidence" column group, hidden until "Evidence columns" is on: consequence and amino-acid change, gnomAD and HelixMTdb frequencies (homoplasmic and heteroplasmic), MITOMAP status and disease, ClinVar significance and stars, APOGEE 2, MitoTIP, MLC, and links to MITOMAP, ClinVar and gnomAD.
  - **Filters**: "Listed only" (MITOMAP Cfrm, or ClinVar Pathogenic or Likely pathogenic with 2 stars or more), "Rare in gnomAD" (homoplasmic and heteroplasmic AF under 0.5%) and "Predictor past cut-off" (APOGEE 2 > 0.5 for a missense, HmtVar ≥ 0.35 when the bundle has it, MitoTIP > 12.66, MLC ≥ 0.75, GREGoR's). Every cut-off is shown and editable.
  - **A listed allele is shown at the LOW tier** with "Show LOW tier" off: a low level in blood can hide a higher one in other tissues.
  - The review dialog lists the allele's evidence and links out.
  - Evidence only: no classification, nothing in the family report. Tables written without the bundle show as before.

## [0.54.0] - 2026-12-09

### Added
- **ACMG evidence computed by the pipeline** (ghfc-ngs `wombat_acmg_ruleset`, pywombat's `acmg_*` columns), on the family SNVs/Indels tab.
  - **An `ACMG (computed)` column**, in every view that shows MOI. Filled badges are the criteria applied without the curator: those pywombat scored (PP3 or BP4 at its calibrated strength, BP7, BA1), `PM2_Supporting` for a variant absent from gnomAD, and `PS2` for a call a curator validated as present and de novo. Outlined badges with a `?` are for the curator to decide: `PVS1?` for a loss-of-function candidate, `PS2?` for a de novo call nobody validated yet, `PM3?` for a second variant of the gene in trans or of unknown phase, `PM4?`, `BP3?`. Hover a badge for the reason. The twelve raw columns are in the column selector, under ACMG. A table built without a ruleset has no such column.
  - **The diagnostic dialog's checklist comes pre-filled**: the applied criteria are ticked, at the pipeline's strength, and saved as `:computed`; the others are outlined in amber with the reason and left for the curator to tick. Changing a ticked criterion's strength makes it the curator's.
  - **PS2 follows the validation**: validating a de novo call as present and de novo turns its `PS2?` into `PS2`, and ticks it in the dialog, on any Wombat table, with or without the pipeline's evidence.

### Changed
- **A variant's `acmg_*` columns are read from one transcript**, the MANE Select one, else the canonical one, else the first row, instead of being joined across transcripts like the other columns.

## [0.53.0] - 2026-12-09

### Added
- **Project parameters file**: a ghfc-ngs project can say what its cohorts share once, in `<PROJECT>.params.yml` beside `cohorts/`, read with each cohort's own file as one. The app now reads the two the same way: a label or a path the project file holds (`mito_label`, `cnv_panel_dir`, the WisecondorX settings of the family report) is found whichever file says it, and the Parameters tab shows the project's file, then the cohort's. "Parameters edited since the last run" compares both files with the checksums the run recorded for each (`params_sources`); a run on one parameters file is compared as before. A cohort whose project has no such file is unchanged.

## [0.52.0] - 2026-12-08

### Added
- **MT variant review**: each row of the family MT table opens a review of the allele: what the mito step measured in every member, the reads on chrM in IGV with the mother's beside the member's (other members on demand), a validation (present, absent or uncertain; maternal or de novo origin, as mtDNA comes from the mother; homoplasmic or heteroplasmic) and a diagnostic. MT validations and diagnostics have their own files (`validations/mito.tsv`, `diagnostics/mito.tsv`), and show in the table, the Diagnostics panel, the family report and the Validation and Diagnostic pages.
- **De novo heteroplasmies on the cohort MT tab**: the children's de novo calls across the cohort's families, following the individuals filter, with "Include uncertain" for the calls the step held back. Each family link opens the review.
- **Filters in the family MT table's header**: sample, class, region, tier, transmission, flags, filter and validation, and text on variant and gene.

### Changed
- **The family MT table opens on the coding region and the calls Mutect2 passed** (and members with no call, whose levels show the mother's side). Clear the header filters to see every row.
- **The cohort MT sites table opens on the heteroplasmic sites of the coding region** (tRNA and rRNA included). Homoplasmic sites and the control region are one switch and one select away.

## [0.51.0] - 2026-12-08

### Added
- **MT tab** (ghfc-ngs `mito` step, mtDNA), on the family pages and the cohort page, under Variants.
  - **Family pages**: one card per selected member (status, mtCN and NUMT floor, haplogroup, chrM depth, contamination, the maternal-lineage check), a line saying whether the maternal line is consistent, and the transmission table: one row per allele and member, the child's level beside the mother's, the shift, the transmission class and the father's level.
  - **Cohort page**: the samples (statuses, mtCN, haplogroups, counts by tier; they follow the individuals filter), the sites with filters (gene or position, region, class, heteroplasmic only, hide greyed) and the learned artefact sites.
  - **The LOW tier (1–5%) is hidden** until "Show LOW tier" is on: it is not calibrated yet. Calls Mutect2 filtered, artefact and NUMT-like sites, and every heteroplasmy of a cell line, contaminated or hypermutated sample are greyed, with the reason. Nothing is worded as pathogenic or reportable.
  - Readers see a maternal mismatch as "Pedigree relationship inconsistent", as in Sample QC.
  - **The ghfc-ngs #103 flags**: calls with low read support (`low support`: under 10 alternate reads, or a heteroplasmy under 100 reads) are greyed like artefact sites; a transmission the step made uncertain is greyed with its reason (`doubtful call`, `sample not OK`, `mother not OK`); `father carrier` (the father has the child's would-be de novo) is shown, not greyed. Each flag explains itself on hover. Greying hides nothing: the default view's rows are unchanged.

## [0.50.0] - 2026-12-05

### Added
- **Cohort frequencies outside the family** (ghfc-ngs `freq` step): on the family SNVs/Indels tab, AC, AN, AF and carrier families of the cohort without the family's own genomes, for all members and founders (Columns: "Outside family"), and an "Outside family" row in the variant dialog's cohort frequency card. A variant only this family carries reads AC 0 outside it, with a true AN.
  - AN outside the family needs its members' callable masks: when one is gone or has changed since the version, AN and AF outside are left empty and a line says so.
- **QC bundle for ghfc-individuals**: curators and administrators get "QC bundle for ghfc-individuals (.zip)" in the cohort Sample QC tab's Download menu, to upload on the register's Imports page. It holds ghfc-ngs's own cohort tables of the newest sampleqc and genomeqc labels, unchanged and for the whole cohort (not the tab's filters), the curators' acknowledgements of those flags without their notes (withdrawals included), and a manifest (labels, versions, when the tables were last written). The same data gives the same file, byte for byte. It is not part of "All tables (.zip)".

### Fixed
- **Cohorts with genome QC and no sample QC**: the cohort Sample QC tab was disabled for them. It now lists their genome QC flags, counted and per individual, with the DNA and library section, the Flags and genome QC downloads and the QC bundle for ghfc-individuals. The individuals' and families' Sample QC column and the home card's QC figure count the same flags.
- **Families with genome QC and no sample QC**: the family pages' Sample QC tab was disabled for them. It now lists their genome QC flags in Issues, which curators acknowledge as before, with the DNA and library section and the Flags and genome QC downloads, and says that sex, relatedness and contamination are not checked. The header's QC badge, the member icons and the tab's count include these flags. Families with sample QC are unchanged.

## [0.49.0] - 2026-12-04

### Added
- **Filter on the cohort frequencies** (ghfc-ngs `freq` step): a maximum founders' AF and a maximum number of carrier families.
  - **The family SNVs/Indels tab**: in the Filters card, kept in the page link. The family counts as one carrier family, so 1 keeps the variants private to it.
  - **Search**: per Wombat component, kept in the search link.
  - Variants the version does not count (chrY, chrM) are kept. Cohorts without frequencies do not show the inputs.

## [0.48.0] - 2026-12-04

### Added
- **Cohort allele frequencies with true denominators, from the ghfc-ngs `freq` step** (format 2). AN is the number of alleles called with confidence at the position in the cohort's genomes, not the pedigree size, so a variant no counted genome carries still has a frequency of 0 out of a real AN.
  - **The family SNVs/Indels tab** gets AC, AN, AF and carrier families, for all counted genomes and for founders, the ancestry group maximum (`grpmax`, as gnomAD's) and a platform skew column. The Standard View (and the other presets) show the founders' AF, the carrier families and the group maximum's AF instead of "carrier freq." when the cohort has frequencies; cohorts without them are unchanged. A line above the table names the version read, and says when the family is not counted in it.
  - **The variant dialog's "Cohort frequency" card**: the total and each ancestry group (European, African, Admixed American, North African, other) and platform group (HiSeq X, NovaSeq 6000, NovaSeq X, other), for all members and founders. A platform group whose AF stands far above the other platforms' (AC ≥ 3, at least 10 times their AF, Fisher p < 0.001) is highlighted as a possible batch artefact.
  - Always the version that `cohorts/<C>/freq/<label>/current` names (the label of the cohort's params, else the newest).
- New dependency: `zstandard`, to read the AN arrays.
- **Cohort frequencies in the cohort views.**
  - **Search**: the Wombat results get the same columns as the family tab, the presets show the founders' AF, carrier families and group maximum, and a line names the version.
  - **The cohort SNVs/Indels tab**: each de novo candidate gets the cohort AF, AN, founders' AC, carrier families and platform skew, in the table and the export. A de novo call that founders carry is more likely inherited.
  - **The variant page** (`/variant/…`) lists each cohort's frequency, including cohorts where no genome carries the variant: AC 0 out of a true AN says the cohort was looked at. Each cohort's own numbers, never pooled.

## [0.47.1] - 2026-12-03

### Changed
- **`/GEM` is public**: students of the GEM course open it without an account. It has its own header, the app's name and version only (every other page still needs a login), and a `noindex` tag. When the SSC folder cannot be read, the page no longer shows the server path (it goes to the log).

## [0.47.0] - 2026-12-03

### Added
- **`/GEM`: the SSC microarrays of a whole family, for the GEM course.** A temporary page, kept apart so that it can be removed whole (`pages/gem/` and the `ssc_arrays_dir` config key).
  - **The CNV calls of `0c_SSC_CNVs_byVariant.txt`** in a sortable table (FID, IID, member, chromosome, gene and inheritance filters). The eye opens the call's family on the call, with context on each side, and outlines it.
  - **A family ID shows every member's LRR and BAF**, stacked in one chart: father, mother, probands, siblings. Each member's calls are shaded (red de novo, blue from the father, pink from the mother), with the LRR running median and the GRCh37 genes underneath.
  - **The region box takes a chromosome, `chr:start-end`, a position or a gene** (GRCh37, Ensembl 75, bundled). Zoom in, zoom out, move, whole chromosome; drag, Ctrl + wheel or the slider zoom the chart, and the probes are read again for the new window. The link keeps the family and the region (`/GEM?fid=13580&r=2:51147294-51411532`).
  - Every logged-in role may open it. It reads the bedgraphs with tabix on the server; nothing is served to the browser.

## [0.46.0] - 2026-11-25

### Added
- **Diagnostics are classified on the ACMG/AMP five tiers** (#44): pathogenic, likely pathogenic, uncertain significance, likely benign, benign. "Likely pathogenic", what clinicians act on, could not be recorded before.
  - **Every kind gets the five tiers**: SNV, SV, STR, UPD and aneuploidy diagnostics. Records saved before keep their pathogenic, uncertain or benign: they are the P, VUS and B tiers and read unchanged.
  - **An optional ACMG criteria checklist in the SNV and SV diagnostic dialogs.** Tick the criteria that apply (Richards et al. 2015), change a strength where ClinGen does (PM2 is proposed at Supporting, PP3 can be Moderate…). The points add up live (Tavtigian et al. 2020: pathogenic from 10, likely pathogenic 6 to 9, uncertain 0 to 5, likely benign −1 to −6, benign from −7; BA1 is stand-alone) and set the classification. A curator can still record another class: the dialog says it is an override.
  - **The criteria are saved with the diagnostic** in three new columns at the end of the diagnostic files: `Criteria` (`PVS1;PS2;PM2_Supporting`), `Points` and `Ruleset` (`richards2015+tavtigian2020`). A diagnostic recorded without criteria leaves them empty. They show in the dialog's history and under the classification in the family report, with a footnote on the scale.
  - **Likely pathogenic counts as pathogenic for the family status**: a family marked solved with a likely pathogenic diagnostic is no longer told it has none, and one with a likely pathogenic diagnostic that is not marked solved is pointed out. The status never changes by itself. The home cards count P and LP together (`P·LP/VUS`), and the family report lists likely pathogenic findings and draws attention to them.
  - Badges in tables read `P`, `LP`, `VUS`, `LB` and `B`; the Families tab's Diagnostics column too (`P · 2`), with the classification in words in the tooltip. Filters, the Diagnostic pages and statistics, the Diagnostics panel and the cohort Individuals table follow the five tiers. Two curators recording two different tiers for one variant and sample still read "Curators disagree".
- **Aneuploidies can be validated and recorded as diagnostics.** The family report already found whole-chromosome gains and losses (WisecondorX) and atypical sex chromosomes (Sample QC karyotype), but nothing could be recorded about them.
  - **An Aneuploidy card at the top of the family SVs tab** lists them per member and chromosome (+21, XXY…), with their validation and diagnostic. Review opens the evidence (the share of the chromosome the calls cover, the WisecondorX segments, the X and Y copy numbers, the flag), a validation (present, absent or uncertain; gain or loss; mosaic; the ISCN karyotype, prefilled such as `47,XY,+21`; the origin) and the diagnostic.
  - **A Sample QC karyotype flag opens the same review**, and validating the sex chromosomes present or absent acknowledges the flag: it leaves the header badge, icons and counts.
  - The family report's aneuploidy section shows each curator validation, and a chromosome validated absent is no longer reported as found. Aneuploidy diagnostics appear in the report, the Diagnostics panel and the Diagnostic pages; the validations in the validation pages; the cohort SVs tab's whole-chromosome table gains a validation column.
  - X and Y are one record (`chrXY:ANEUPLOIDY`). Readers see "Sex chromosome anomaly", never the karyotype, as in Sample QC.
- **Gene tooltips show two more GeneTrek values**: the autism odds ratio of Rolland et al. 2023 (`Autism OR`) and the gene's highest median expression over the GTEx v11 brain regions (`Brain TPM`), beside LOEUF, s-het and EAGLE. **Triplosensitive** joins Haploinsufficient in the default profile's "Also in" sets; a saved profile keeps its own choice.

### Changed
- **Failed and refused logins are logged** (WARNING, with the username and the client address the app sees). Behind the F5 and Caddy that address is probably the F5's for every user, which would make the login backoff's 20 failures per address apply to everyone at once; the log line confirms it.
- **pypedigree 0.10** (was 0.5.2). Its fixes for pypedigree#40 and #41 are in; the drawings keep their own label spacing, which leaves more room than pypedigree's half an em on long dummy IDs.
- README: the features, the pages and the data directory layout follow what the app reads today.

### Removed
- **`/validation/wave/<sample>`** (#59). Nothing linked to it since the Waves page opens each sample in a dialog.
- The unused per-family DNM tab (`dnm_tab.py`, no caller since the De novo sub-tab) and an empty `components/tables.py`.

## [0.45.0] - 2026-11-24

### Added
- **Curators can ask for a ghfc-ngs run of a cohort.** genetics-viz does not start the run. It writes the request into the cohort directory, and the ghfc-ngs dashboard (ghfc-ngs-swiftbar) shows it to the person who runs the pipeline, who starts it, possibly with other steps, or dismisses it with a note. No cluster account or password goes through the app.
  - **Request a run** on the Workflow tab: the steps to run, among the params file's, or a normal run; `--clean-stale-families`; a reason; the command it becomes. Below it, every request of the last 30 days, with who asked, what was started (Slurm job, steps sent), the run's outcome from the run record, or why it was dismissed.
  - **Shortcuts**: "Request a QC run" on the cohort Sample QC tab (Sample QC and genome QC); "Request a run of <cohort>" beside a family's "Computed on an older pedigree" note, one per cohort listing the family, with the steps still on the older pedigree; "Request this run" in the Workflow tab's pedigree edits waiting, with `--clean-stale-families` when a family needs it.
  - **One open request per curator and cohort**: to change it, withdraw it and ask again. An administrator can withdraw anyone's.
  - The Workflow button counts the requests waiting.
  - **Curators and administrators only**, and only for a data directory with **Run requests** turned on (Admin → Directories, off by default): only the directories the dashboard polls should have it.

### Changed
- **The Workflow tab reads each step from its own last run.** A ghfc-ngs run asked for a few steps (`--steps sampleqc,genomeqc`) became the cohort's last run, so the tab showed every other step as "not in last run" and the pedigree as unchanged for all of them. ghfc-ngs now keeps each step's own last run (`last_run_by_step`, bourgeron-lab/ghfc-ngs#71), and the tab uses it; for a run record written before that, it rebuilds the same from the run history.
  - A step measured by an older run than the last says "as of" its date.
  - "The pedigree has been edited" names the steps whose last successful run read an earlier pedigree, and only those.
  - **A pedigree edit waits until every step that reads the pedigree has run again** (Sample QC, genome QC, STR, UPD, Wombat, de novo, among the cohort's steps): the Families tab's amber Pedigree badge, "To rerun", the Workflow tab's waiting families and the family status's "Reopened" no longer clear after a QC-only run. A run in progress counts for the steps it was asked for.

## [0.44.0] - 2026-11-20

### Added
- **The cohort pedigree can be downloaded** from the cohort's Sample QC tab: "Pedigree (current file)" in the Download menu gives the cohort's `.pedigree.tsv` as it is now, byte for byte, edits included.
- **A report of every pedigree edit made in the app, for curators.** "Pedigree edit history" in the same menu gives one HTML document, which you can print or save as PDF from the browser (A4, page numbers). It starts with a summary of the edited families: number of edits, first and last date, who made them, and whether a ghfc-ngs run has started since. Then, for each family, the pedigree tree before its first edit and after its last, with the added or changed members outlined in orange, and each edit with its date, curator, comment, the changes in ghfc-ngs's words, the rerun it needs and the Sample QC flags it addressed. Merges and renames are included. "All tables (.zip)" now holds both files too.

### Changed
- **Genome QC tests the reads' indels with the genome's own indels taken out.** ghfc-ngs (bourgeron-lab/ghfc-ngs#68) no longer tests `read_indels_per_kb` raw: it counts the person's germline indels as well as polymerase slippage, so it flagged African-ancestry genomes `READ_INDEL_EXCESS` for their ancestry. It writes `read_indels_per_kb_adj` in the cohort table and tests that. The DNA and library section shows it in the table, and it is drawn by class with the `READ_INDEL_EXCESS` samples in red. The raw rate is still drawn, without flags, and says it follows ancestry. A cohort table written before the change has no adjusted column, so the column is empty.
- **Genome QC follows the pipeline's flags and columns again.** ghfc-ngs stopped testing counts, which follow ancestry, and tests shares and compositions instead:
  - `HET_HOM_LOW` and `INDEL_COUNT_OUTLIER` are gone. An older cohort table that still carries one shows its raw code, in grey. Het/hom, SNV and indel counts are still drawn, without flags, and say why they are not tested.
  - `LOW_GQ_HET_EXCESS` (heterozygous calls lost to the GQ filter) and `INDEL_PROFILE_OUTLIER` (share of 1 bp indels or of indels in repeats, or the insertion/deletion ratio, either side) are worded and drawn on their metrics.
  - `LOW_VAF_HET_EXCESS` is drawn on the excess over what the depths give, `low_vaf_het_excess`, and no longer on the raw share, which follows depth. The expected share is read and drawn too.
  - The DNA and library table shows the tested metrics: the low-VAF excess, the low-GQ share and the indel shares, in place of het/hom, the raw low-VAF share and the indel count.
  - The family report says that variant counts are not compared.

## [0.43.0] - 2026-11-19

### Added
- **A family can be renamed.** The pedigree editor has a "Rename…" button next to "Merge…": the family gets a new ID in every cohort pedigree that lists it, and its validations, diagnostics, notes, acknowledgements, conclusion and status follow, as in a merge. ghfc-ngs builds the family again under its new ID, and the old directory is listed on the Workflow tab for removal. This corrects a merged family left with the suggested ID (the families' IDs joined).
- **A merged family can take back one of its old IDs.** A merge or rename may now use the ID of a family an earlier merge removed, even though its directory is still there. That directory holds results for fewer members, so ghfc-ngs needs `--clean-stale-families`, and the editor says so.

### Changed
- **Saving a merge under the suggested ID asks first.** The dialog reminds you that the ID cannot be changed later without a rename, and offers "Change it" or "Keep".

## [0.42.0] - 2026-11-18

### Added
- **A review status per family**, set by curators and shown to every role: not reviewed (the default), in review, candidate, partially solved, solved, unsolved, not analysable. On both family pages a chip beside "See report" shows it, with who set it and when. A curator clicks it to change the status, add a comment (shown to curators only) and read the history.
  - **The Families tab opens on it**: a Status column first, with a filter, and above the table a bar of the shown families by status and the yield ("Solved 12 of 40 reviewed (30%) · 83 analysable"). The yield leaves out families not analysable, and families with no affected member that nobody gave a status.
  - **The home page's cohort cards** show the same bar and yield.
  - **The family report** states the status under "Curator conclusion", without the comment.
- **A family to look at again is marked**, without its status changing: "Reopened" when its pedigree was edited after the status (waiting for ghfc-ngs, or ready to review), "Check" when a diagnostic was recorded after it, a pathogenic diagnostic contradicts it (solved without one, or one standing on a family not marked solved), a high QC flag was written after it, or steps were rerun for the family after it (family pages only). The tooltip says why; saving the status again clears the reasons about dates. The Families filter's "Reopened" and "Needs re-review" options list these families, and curators get a "to recheck" count on the Families tab.
- **Merging families moves their status** with the rest of the curation.
- **Pedigrees that disagree across cohorts are found.** The cohorts of a data directory share one `families/` directory, and ghfc-ngs builds a family from the rows of the cohort it runs. So a family two cohorts list differently is rebuilt by each, and its results are those of the cohort that ran last. On GHFC-GRCh38 this is the case for four families (C0733-011-021, AU-RD-LAR-016, 420498 and C0733-011-126). The app compares every cohort's pedigree, as ghfc-ngs reads it, and finds:
  - one family ID listed with other parents, sex or dummies, or other members, or used for two unrelated families (high);
  - the same people under another family ID (cohort-specific codes): 59 families on GHFC-GRCh38, CANDY_mpx against dataset_paper_20251010 (medium). Part of a family under another ID is also medium: dataset_paper's 820910 holds C000AQX without the parents CANDY_mpx has;
  - a sample with another sex or other parents in two families (high);
  - a phenotype that differs between cohorts, which a cohort per phenotype explains (information only).

  Every role sees, under the family's title, where else it is listed, with links. Curators also see what differs, and can mark a finding as explained with a note: a later change of the rows raises it again. Curators also get a warning on the home page with a list of every finding, the cohort's findings on its Workflow tab, a badge in the Families tab's Pedigree column, and "Check" on the family status for a high finding.
- **Families ghfc-ngs held are shown.** From ghfc-ngs#66, a run leaves a family as it was when another cohort lists it with other parents, sex or members, and records it in the run record. The cohort's Workflow tab lists them, with what differs for curators; the family page says which cohort's run held it; curators get a "Held" badge in the Families tab's Pedigree column.
- **The pedigree editor opens a family whose cohorts disagree.** It shows each cohort's rows side by side and asks which to edit; saving writes them into every cohort, so ghfc-ngs builds the family alike. A cohort's own phenotypes are kept unless the edit changes one. The edit lists what changes in each cohort (`NOHEAD: S3: father 0 -> S1, mother 0 -> S2`). Before, the editor refused such a family, even when only the phenotype differed.

### Fixed
- **"Seen in N families" counted a family once per cohort listing it.** A family listed by two cohorts, under the same ID or another (a cohort's own code), was counted twice on the SNVs/Indels tables and on the gene and variant pages. On GHFC-GRCh38, 25,876 variants were over-counted, 21,959 of them seen in at most three families, so a private variant could read as recurrent: most were families listed in both GHFC-NT and dataset_paper_20251010. A family now counts once per data directory, recognised by its members' barcodes. The variant counts are rebuilt once, at the first refresh after the update; until then the tables show the old figures.

### Changed
- **The home page reads the diagnostics off the event loop**: the per-phenotype table read every diagnostic file once per cohort while the page was built.

## [0.41.2] - 2026-11-18

### Fixed
- **The family report's aneuploidy section counted WisecondorX segments below threshold**, so a chromosome-long segment with no copy-number change read as a whole-chromosome gain or loss: family 88021200005 showed +14 for C0XYE8K (log2 ratio +0.005, z 5.0) and −21 for C0XYE8L (log2 ratio −0.015, z −5.2). The report now counts only calls past the permissive thresholds, as the SVs tabs and the cohort SVs tab's whole-chromosome events do.

## [0.41.1] - 2026-11-18

### Fixed
- **A pedigree edit was refused for any cohort ghfc-ngs had ever run**, with "A ghfc-ngs run of … is in progress". The editor took the presence of `.ghfc-ngs.progress.json` for a live run, but the pipeline never removes that file: a finished run leaves `success` or `failed` in it, and a killed one `running` with an update time that stops. A run now counts as live only when the file says `running` and was updated in the last 10 minutes (the pipeline rewrites it every 30 s). The refusal names the run, its Slurm job and its last update.

## [0.41.0] - 2026-11-18

### Added
- **A pedigree editor for curators**, from **Edit pedigree** on the family's Sample QC tab. It shows the pedigree now and after the changes side by side (changed members outlined in orange), with one row per member:
  - set a father or mother, or give a member a new dummy parent;
  - give several children shared dummy parents (full sibs), or one each (half sibs), when a parent is missing;
  - correct a sex or a phenotype;
  - swap two members (a sample swap): their rows and every parent reference.

  The changes are listed as the ghfc-ngs run summary words them (`S3: father S1 -> DUMMY_S3_F`), with the rerun they need. Errors block the save: a father recorded as female, a cycle, a dummy ID already in another family, a change of sequenced members (not supported yet). Warnings do not: children whose sibship is undecided, a parent with no row, a parent written `0.0`, which ghfc-ngs reads as an ID.

  Saving needs a comment. It writes every cohort pedigree that lists the family (other families' lines untouched) and the family's own pedigree file, so ghfc-ngs reruns the family's Sample QC, SNVs/Indels, de novo, UPD, STR and genome QC at its next normal run. It is refused while a ghfc-ngs run of the cohort is in progress, or if the file changed since the editor opened. Each edit keeps who, when, why, what, and the family's rows before and after, in the family directory. A history lists the earlier edits with their trees, and can restore the rows before one as a new edit.
- **The pedigree editor suggests what Sample QC supports.** It reads the family's observed relationships against the pedigree as ghfc-ngs's Sample QC does, and says how many contradict it now and with your changes. Each suggestion shows its evidence and its effect ("contradictions 1 → 0"), and Apply puts it in the draft:
  - a dummy for a declared parent who is not one;
  - a dummy of their own for half sibs declared full; the shared parent for full sibs declared half;
  - shared dummy parents for full sibs whose parent is missing, one each for half sibs (a father written 0 leaves this undecided, and the pipeline flags nothing);
  - the sex of an XX or XY karyotype, with a caution when the same sample's relationships fail too (more likely a sample swap);
  - a swap of two members, when it explains the pairs.

  Only changes that improve the agreement are offered (sibship ones when they do not worsen it). The flags a suggestion answers are recorded with the edit.
- **Edits across two families.** In the pedigree editor, "Another family" opens a second family alongside: those related to this one in the cohort's Sample QC come first, and only families in the same cohort pedigrees are offered. A member can then be **swapped** with a member of the other family, each barcode taking the other's place, or **moved** there. Moving a member keeps its children's sibship with a shared dummy. Both families are checked together and saved as one edit, each with its own record. Since their sequenced members change, both are marked for ghfc-ngs `--clean-stale-families`. Sample QC suggests the moves and swaps that its pairs across the two families support.
- **Merging families.** Two or more families that are one can be merged, from the pedigree editor's **Merge with…** or from the cohort Sample QC tab's new **Merge candidates**.
  - **Merge candidates** are groups of families whose members are first- or second-degree relatives of each other, for instance a project where every member was entered under a family ID of their own.
  - **The ID:** the merged family takes a new ID (suggested: the IDs joined by `_`, editable) or one of theirs.
  - **Before saving:** the merged family opens in the editor so its members can be linked. Sample QC reads the families as one and suggests the parent links it sees ("Make D K's father").
  - **Curation follows the family:** validations, diagnostics, notes, Sample QC acknowledgements and report conclusions move to the merged ID. Each file is copied into the edit's history first.
  - **For ghfc-ngs:** a new ID is a new family, built by a normal run; an existing ID gains members and needs `--clean-stale-families`. The old families' directories stay; the Workflow tab lists them, to remove once the merged family is built.
- **The Workflow tab lists the families waiting for a run** (curators). It shows the pedigree edits since the last ghfc-ngs run started and the rerun each needs. It compares each family's joint call with its pedigree, as ghfc-ngs does, and names the families that need `--clean-stale-families` (try `--dry-run` first).
- **The Sample QC tab says which results still read an older pedigree** (curators): the steps whose inputs differ from the current pedigree, and the last edit.
- **A Pedigree column in the cohort's Families tab** (curators): the date of the family's last edit, amber while no ghfc-ngs run has started since. Its "To rerun" filter keeps those families. With it, a curator's Families table scrolls a little in a 1,280 px window.

## [0.40.0] - 2026-11-17

### Added
- **The family report draws the pedigree** above the family table (section 1), with Alex Mathieu's [pypedigree](https://github.com/bourgeron-lab/pypedigree) ([#42](https://github.com/bourgeron-lab/genetics-viz/issues/42)). Black and white, standard notation: square, circle, diamond, affected filled. Dummy members and the missing parent of a one-parent child are dashed ("not sequenced"), MZ twins' dummy parents included. The observed sex chromosomes are written under an ID when they are atypical or differ from the declared sex. A key under the drawing names only what it uses. The drawing is sized from the family's layout (15 mm per unit, within the page width and 100 mm high), so a trio is about 5 cm wide. A pedigree pypedigree cannot draw leaves the table alone, as before.
- **A Tree view of the family members**, on both family pages: a **Table | Tree** switch in the member card's header draws the family with pypedigree in place of the table. Selection stays in the table (All and None work in both views): the tree fades the members not selected, colours the outline of a member with an open high or medium Sample QC flag (as the table's warning icon), and dashes the dummies and a missing parent. A key under it names only what it shows; **Enlarge** opens it full size. The view is remembered per browser, not put in the link: it changes nothing about what is shown.
- New dependency: `pypedigree>=0.5.2,<0.6` (it brings matplotlib, which the app never imports: parsing, layout and SVG do not load it).

### Changed
- **NiceGUI 4.0** (4.0.0) is now locked; the requirement is unchanged at `>=2.0.0`, so production's `uvx` install had already resolved it, and the weekly unlocked test passed on it. Leaving a cohort ROH or Polygenic Scores tab now logs one harmless console error from NiceGUI's Plotly resize code ("Resize must be passed a displayed plot div element"); the chart redraws normally on return. Typer 0.29, pytest-asyncio 1.5 and ruff 0.17.5 also come from Dependabot.

## [0.39.0] - 2026-11-15

### Added
- **A Families tab, the cohort page's default view**: one row per family, to pick the next one to review. Columns:
  - Family ID (link), structure (singleton, duo, trio, quartet, extended, no parents; dummies do not count), complete trios (children with both parents sequenced), affected / sequenced members;
  - family ancestry (the founders' regions, `EUR / AFR` when they differ) and the strongest FROH grade, from the cohort's ancestry and ROH tables;
  - Sample QC as one badge (worst unacknowledged severity, members flagged, the categories on hover) and a "Cell line" badge, acknowledged or not;
  - the worst de novo QC verdict among the children;
  - for curators, **To review**: strict de novo candidates of HIGH or MODERATE impact not validated (from the cohort de novo table, so a Wombat row the step did not assess is not counted), unsettled UPD candidates and open STR flags; and **Conclusion**, the date of the family's curator conclusion (its text on hover);
  - diagnostics: the strongest verdict and how many.

  Each column filters (structure, has a trio, 2+ affected, ancestry, FROH grade, QC category, de novo verdict, waiting for review, diagnostic verdict, no conclusion yet), and the filters are in the link (`fstruct=Trio`, `frev=1`…). **One scope for both tables**: the families filters keep their members, the individuals filters keep the families with a member left, and every analysis tab follows. The filter bar counts both ("1 of 3 families · 3 of 6 individuals"), and "Edit filters" goes back to the table last filtered. The ancestry, FROH and de novo columns are read off the event loop once the page is drawn.
- **The family page's previous / next arrows follow the Families tab**: once the table is filtered or sorted, they walk the families it shows, in its order, and the position sits between them ("3 of 52"). A family opened from elsewhere (Search, a gene page, a link), or a cohort page opened without filter or sort, keeps the old walk through every family by ID.

- **A cohort SNVs/Indels tab** (Variants): the denovo step's candidates of the children the filters leave, strict and of HIGH or MODERATE impact by default (switch and filters for strictness, impact and validation status), with gene badges, flags, origin, VAF, recurrence and the curators' validation and diagnostic; above them, **the genes hit in two or more families**. Each family links to its De novo sub-tab. A "Search inherited variants" button opens the Search page. Downloads: candidates, recurrent genes.
- **A cohort SVs tab** (Variants), from the cohort's WisecondorX table: the calls of the individuals shown (robust and 1 Mb or more by default; size from 100 kb to 10 Mb, permissive calls on request) with exonic genes and the curators' validation; **whole-chromosome gains and losses**, by the family report's rule; and **regions where same-direction calls of two or more families overlap**. The table is scanned lazily, keeping only calls past the permissive thresholds and 100 kb, so a cohort table of several GB is not read whole. Vedette has no cohort table yet, so it is not there.

- **Outliers on the cohort Polygenic Scores tab**: under the violins, the individuals shown whose z-score is beyond ±2 (or 2.5, 3) for the plotted trait, or for every trait, with family link, sex, phenotype, region, z and percentile (Φ(z), as in the family report), largest first. A Download lists them.

### Changed
- **The cohort De novo tab is now De novo QC** (still `tab=denovo`): the per-child rates, the literature comparison, the flags and the curation check. Its candidates download moved to the SNVs/Indels tab.
- **The cohort and family tabs are grouped, without icons.** A small caption over each group says what its tabs are for; the icons for ROH, UPD, STR or Polygenic Scores said nothing. Same groups, same order on both pages:
  - Browse (cohort page only): Individuals;
  - Checks: Sample QC, then De novo QC on the cohort page;
  - Variants: SNVs/Indels, SVs, STR, UPD;
  - Background: Ancestry, ROH, Polygenic Scores.

  The family pages put Sample QC first, the order a family is checked in, but still open on SNVs/Indels. The General tab lost its icon too. The family review badges now sit in line after their label, as the cohort page's do: floating, they covered the end of the shorter tabs' labels.
- **Workflow is a button on the cohort's title line**, with the run's status icon, not a tab: it is about the pipeline run, not the cohort. `tab=workflow` links still open it.

### Removed
- **The cohort Statistics tab** (carriers per geneset). `tab=stats` links open the individuals.

## [0.38.0] - 2026-11-14

### Added
- **The ghfc-ngs `genomeqc` step is shown in the Sample QC tabs** (label `gqc_v1`; run on CANDY_mpx_ghent, CANDY_mpx, PMS and dataset_paper_20251010 so far: 31 cell-line samples in dataset_paper_20251010, 2 in CANDY_mpx, none in the others). The step says what kind of DNA and library each sample is. A genome from an EBV-transformed cell line has the person's genotypes, so every somalier check passes, while its clonal somatic mutations read as de novo calls.
  - **Its flags join the Sample QC flags**: the family header badge and member icons, the tab's review badge, the Issues table, the cohort's Sample QC column, pills and flagged individuals, the home card's figure and the family report. Curators acknowledge them the same way. There are 11 flags:
    - `CELL_LINE`, `EBV_TRACE`;
    - low depth, duplicates, mismatches, indels in the reads, short inserts;
    - Ti/Tv, het/hom, low-fraction heterozygotes, indel count.

    The class outliers are judged within the sample's read length and library class (`seq_class`). On CANDY_mpx_ghent this adds `HET_HOM_LOW` on 88171200003 / C0XYED4, `LOW_VAF_HET_EXCESS` on 88171200009 / C0XYED8, and `EBV_TRACE` (shown as Info) on C0XYED6, C0XYED8 and C0XYED9.
  - **A "DNA and library" section** on both tabs:
    - the metrics table (class, EBV and mtDNA copies per cell, chr20 depth, duplicates, mismatches, insert size, indels in the reads, het/hom, Ti/Tv, low-fraction hets, indels);
    - a chart per metric with one row per class, drawing the class median and its 5-MAD fence;
    - a Download of the metrics;
    - for curators, links to each sample's samtools stats.
  - **A cell line stays visible after review.** The family header gets a "Cell line: <sample>" badge, and the section opens with a warning: the inherited genotypes are sound; de novo calls, UPD isodisomies and CNVs need confirmation on primary DNA. Acknowledging the flag takes it out of the counts, not this warning.
  - **Readers** get no EBV column or chart. `CELL_LINE` reads "DNA from a cell line", `EBV_TRACE` "Atypical DNA signal".
- **The de novo views read the denovo step's germline checks** (its cohort QC table, once the cohort has a genome QC). Each child is held to the children of its read length and library class, and gets:
  - `paternal_share` of its phased strict SNVs with a binomial p against the reference (germline mutations are about 77% paternal; a cell line's somatic calls phase half and half);
  - its spectrum cosine;
  - an expected germline share;
  - `qc_flags`: `CELL_LINE`, `NOT_GERMLINE_LIKE`, `SPECTRUM_OFF`.

  Where they show:
  - **SNVs/Indels → De novo**: a red banner for a cell-line or not-germline-like child, with the checks (e.g. "expected germline share 4%; paternal 47% of 522 phased strict SNVs (p = 1.2e-42)"). The table stays: inherited calls are sound, and a candidate that matters can be confirmed on primary DNA. The per-child summary gains a "Germline checks" column. The expected germline share is shown only for a high count or a flagged child.
  - **The family header's "De novo QC" badge** also lights for a flagged child whose count is in range: a polyclonal cell line can have a normal count.
  - **The cohort De novo tab** leaves cell-line children out of the comparison with the literature, and says so. Their bars in the rate chart are purple. The rate axis is set on the other children: on dataset_paper_20251010, C0011HW (AU-RD-DED-057) at 651 per Gb had flattened 653 children with a median near 28. The QC range lines are drawn only when the children shown share one class. The children's table and export gain the class, the QC flags, the germline share, the paternal p and the spectrum cosine.
  - On CANDY_mpx_ghent (all `rl150`, no flag): C0XYE9X (88171200006) has 93% paternal of 27 phased strict SNVs, p = 0.098, cosine 0.98.

- **A cell line's results carry a caveat wherever they are reviewed.** For a member whose DNA is from a cell line (genome QC `CELL_LINE`, acknowledged or not) a short red note appears:
  - on the UPD tab and in the UPD review: culture can cause copy-neutral loss of heterozygosity, which reads as an isodisomy;
  - on the SVs tab (following the member selection) and in the SV dialog: culture can cause gains and losses, and the B cell's rearrangements delete DNA at IGH, IGK and IGL;
  - in the diagnostic dialog, from every page: a de novo variant, a UPD or a CNV found in it needs confirmation on primary DNA.

  The dialogs open from pages without a cohort (Search, validation), so the note looks up every cohort holding the family. The wording is in `genome_qc.yaml` (`caveats`).
- **The family report** adds the caveat as the first footnote of the aneuploidy, UPD and diagnostics sections, and a "DNA source and library" paragraph to the Methods. Checked on dataset_paper_20251010 / AU-RD-DED-057, whose child C0011HW is a cell line.

### Fixed
- **The family Issues table sent each flag's evidence to readers' browsers.** The Evidence column was hidden for them, but its text (e.g. "S1 is not the father of S3") was still in the table's data. It is now left out of readers' rows.

## [0.37.1] - 2026-11-14

### Fixed
- **The cohort Sample QC tables were read from the wrong step once a cohort ran the ghfc-ngs `genomeqc` step.** That step writes `<cohort>.gqc_v1.{samples,flags}.tsv` in the same `qc/` directory as `sampleqc`, under the same names. Being newer, `gqc_v1` was taken as the Sample QC label. On CANDY_mpx_ghent (the first cohort to run it, 2026-11-14) the result was no flags and no pairs. Every view reading the cohort Sample QC tables lost them:
  - the cohort Sample QC tab and the individuals table's Sample QC column;
  - the cross-family part of the family Sample QC tab;
  - the family report.

  This hid the chr15 `UPD_CANDIDATE` of 88171200009 / C0XYEAK. A label now counts only when its `inputs.tsv` names the `sampleqc` step, or names no step.

### Changed
- The Workflow tab names the `genomeqc`, `upd` and `denovo` steps (they showed under their raw names).

## [0.37.0] - 2026-11-14

### Added
- **The ghfc-ngs `denovo` step is shown** (label `dnm_v2` on CANDY_mpx_ghent, the only cohort with its tables so far). The step annotates every candidate of the Wombat de novo table with region masks, a pileup of every family member's CRAM, the parent of origin (Unfazed) and flags. It counts each child's *strict* candidates (no flag but sibling shared) against the callable genome.
- **A De novo tab on the cohort page**, following the individuals filter:
  - **The cohort against the literature.** Strict SNVs and indels per callable Gb, the implied SNV mutation rate, the indel share, transitions, the phased and paternal shares, and the parental mosaic, child mosaic and sibling-shared shares as context. Each comes with its published range and sources (Kong 2012, Jónsson 2017 and 2018, Sasani 2019, Belyeu 2021, Porubsky 2025, Lecoquierre 2025, and others; `references` in `config/denovo.yaml`). On CANDY_mpx_ghent:
    - median 23.5 strict SNVs per callable Gb against 22.0–25.8 published, an implied rate of 1.17 × 10⁻⁸;
    - 79% paternal against 78–81%;
    - 66% transitions against 64.5–69%.
  - **Charts:**
    - strict candidates per callable Gb per child, with the published SNV rate and the QC range;
    - paternal share and transitions per child.
  - **The children's QC table**, linked to each family's De novo sub-tab.
  - **The flags:** how many candidates each marks, and how many it alone marks. For curators, also the validated de novo calls, absent calls and diagnostics among them.
  - **Curated de novo calls the strict set loses (curators)**: candidates validated present without an inherited mode, or with a diagnostic, that a flag keeps out of the strict set; and de novo validations with no candidate at all. CANDY_mpx_ghent has two:
    - 88171200002 / C0XYE9H, chrX:30696032 C>T, in a tandem repeat;
    - 88171200006 / C0XYED6, chr17:42699120 C>T, one alternate read in a parent.
    No diagnostic is lost.
  - **Badges:** children whose strict rate is out of the QC range (high in red, low in orange) and, for curators, the curated calls lost.
  - **Downloads:** the per-child QC and the candidates with their flags.
- **The family header warns when a child's de novo count is out of range** ("De novo QC: <child>"). The tooltip gives the rate, the range and the trio's sample QC flags; a click opens SNVs/Indels.
- **The variant dialog opened from the De novo sub-tab shows the step's evidence:**
  - the high-quality and raw reads of the child and each parent;
  - the child's VAF, binomial p and strand counts;
  - the siblings' reads, the parent of origin and the clusters;
  - each flag explained.

### Changed
- **The family page's Wombat tab is now SNVs/Indels** (link `tab=snvs`; `tab=wombat` links still open it). Its first sub-tab is **De novo**: the Wombat config the denovo step reads (its inputs name it; without the step, `de_novo_mutations` or the first `de_?novo` config). That config no longer has a sub-tab of its own. The other Wombat configs follow as before.
- **With the step's tables the De novo sub-tab shows only the strict candidates by default:**
  - "All candidates" shows the others, and a Flags menu hides each flag or keeps only it.
  - Each row carries its evidence: flag badges (each explained in a tooltip), strict, the child's alternate reads and depth, VAF, the parents' alternate reads, the siblings, the parent of origin and other families. A "De novo View" preset shows them.
  - The Wombat LCR, gnomAD and MNV exclusions are off by default there, as the step's masks replace them.
  - A per-child summary sits above the table (candidates, strict SNVs and indels, rate per Gb, QC verdict, paternal and maternal).
  - A banner lists the curated de novo calls the current filters hide, with "Show all candidates", and the family's de novo validations that are no longer candidates.
  - When the cohort's tables are as new as the family's, they are used: they know `RECURRENT`.
- **The SNVs/Indels review badge counts only strict candidates** (HIGH or MODERATE, never validated) when the step has run; otherwise it counts as before.
- The cohort page's tab padding is cut to 10 px so that ten tabs fit a 1,280 px window.

## [0.36.0] - 2026-11-12

### Changed
- **An icon on every family page tab, as on the cohort page**, on both family pages (`/cohort/<name>/family/<FID>` and `/family/<FID>`): the icon left of the label, labels in mixed case, tabs from the left of the row. Ancestry, Polygenic Scores, ROH, UPD, STR and Sample QC take the cohort page's icons; Wombat, SVs and General get their own. The row takes about 900 of the 1,185 px a 1,280 px window leaves, and the review badges stay at the top right of their label.

### Fixed
- **SV diagnostics are shown at their curated breakpoints**, in the family Diagnostics panel and the family report. Both used to show the caller's coordinates even after a curator validated the SV present with curated bounds, the coordinates the SV tables already show. A transmitted CNV is called with other breakpoints in each carrier, so its carriers stayed on separate lines. Carriers whose calls were curated to the same locus, with the same verdict, now share one line, with the genes of every call. The panel draws a curated locus in green, with each carrier's original call on hover. The report adds "Breakpoints curated on the reads" under it and still reads each carrier's validation under that carrier's own call.

## [0.35.0] - 2026-11-12

### Changed
- **The cohort page has one row of tabs, each with an icon**: Individuals, Statistics, Ancestry, Polygenic Scores, ROH, UPD, STR, Sample QC and Workflow. The analyses used to sit in a column beside the individuals table: once the table had nine columns (1,366 px wide), that column was 138 px wide in a 1,600 px window. The table and every analysis now get the full width, and the tab row stays in view under the page header while a long tab scrolls. It fits a 1,280 px window.
- **A filter bar under the tabs** shows how many individuals the filters leave ("N of M individuals") and one chip per filter set in the table. A chip's cross clears that filter (in the table too), "Clear all" clears them all, and "Edit filters" goes back to the table. Every tab but Workflow follows the filters, as the side panels did; Workflow hides the bar.
- **Cohort links name the tab `tab=`** (`stats`, `ancestry`, `pgs`, `roh`, `upd`, `str`, `qc`, `workflow`). Older links with `panel=` or `view=workflow` still open their tab, and the address is rewritten.
- The individuals table's UPD column no longer wraps its badges: it has the room.

### Added
- **Badges on the cohort tabs**, counted over the individuals the filters leave and updated with them:
  - **Individuals**: how many the filters leave, when any is set.
  - **Sample QC**: individuals by worst unacknowledged flag, high (red) and medium (orange). UPD candidate flags are left to the UPD tab when the cohort has one, as on the family page.
  - **UPD**: candidate chromosomes of High or Medium confidence no curator validated present or absent, high and medium apart.
  - **STR**: flagged genotypes of the newest catalog never validated, pathogenic range (red) and premutation range (orange), from the cohort's `flags.tsv`.
  - **Workflow**: the last run's status (success, running, failed, interrupted, stale) as the icon and colour of its chip. None without a run record.
  - UPD and STR are for curators and administrators only, as on the family page.

## [0.34.0] - 2026-11-10

### Added
- **Review badges on the family page's tabs**, as the UPD tab's: a count of what waits for a curator, on both family pages. Each count covers the whole family, not the member selection, and is computed off the event loop once the page is drawn.
  - **Sample QC**: unacknowledged high and medium flags; red if any is high, orange otherwise. `UPD_CANDIDATE` flags are left to the UPD tab when there is one. Every role sees it, as the header QC badge.
  - **Wombat**: de novo calls (configs matching `de_?novo`) of HIGH or MODERATE impact, one per variant and carrier, after the LCR, gnomAD and MNV exclusions, never validated. When Sample QC holds the de novo table back, the badge shows `!` instead of a count. In family 88171200009 (CANDY_mpx_ghent), 5 of the 190 de novo calls left after the LCR and gnomAD exclusions are HIGH or MODERATE.
  - **STR**: genotypes the pipeline flags (severity high or medium) never validated.
  - The Wombat, STR and UPD counts are for curators and administrators only: readers cannot settle them. The UPD badge was shown to every role.
  - A validation saved from the variant dialog or the STR locus dialog, an acknowledgement or a UPD review updates its badge.

## [0.33.0] - 2026-11-10

### Added
- **UPD tab on both family pages**, between ROH and STR, for the ghfc-ngs `upd` step (`families/…/upd/<FID>.<label>.{events,segments,members,windows}.tsv`). Its candidates are one row per member and chromosome that any step points at: the step's events (High and Medium by default, Low on demand), the ROH `upd_candidate_chrom` or a Sample QC `UPD_CANDIDATE` flag, plus every chromosome a curator validated. Each row has its sources, span, type (iso/het/mixed, whole or segmental, terminal), origin, the step's imprinting text as written, LOD, support and depth, and the recurrent and shared-with notes. The newest label written is shown, and a selector lists the older ones (EAGER has `upd_v2` and `upd_v3`). The tab's badge counts the candidates no curator has settled. Download: events, segments, members and windows. Readers see neither a declared parent the step excluded nor the parents' kinship.
- **Chromosome view in the UPD review dialog**, from `upd_v4`'s new `windows.tsv` (500 kb windows). Up: alleles only the mother has, and Mendelian errors against the father. Down: the same for the father. Then the het rate and the depth ratio, over lanes for the step's segments, the ROH runs, the Sample QC span, the validated span and the cytobands. A maternal UPD has no paternal-only allele, an isodisomy has no het call, and a deletion looks like an isodisomy at half the depth. Earlier labels have no windows and draw the lanes only. The tab also draws a genome overview: each member's windows coloured by parent of origin (het rate for members without parents), with the events outlined.
- **The UPD validation records what was validated.** `validations/upds.tsv` gains `Start End Composition Extent UpdLabel`, prefilled from the event. Older files gain the columns on their next save. The key is still `chr<N>:UPD`, so one validation still acknowledges the Sample QC flag and settles the ROH candidate.
- **Unsettled UPD flags are reviewed in the UPD tab.** The Sample QC Issues action on a `UPD_CANDIDATE` flag, and the ROH tab's UPD candidates, open the UPD tab with the review when no curator has validated it present or absent. Once validated, they open the review in place as before. In the cohort Sample QC panel, the family link of such a sample opens its UPD tab. A link `?tab=upd&upd=S3:2` opens a review.
- **UPD on the cohort page.** A right-hand UPD sub-tab follows the table's filters: individuals analysed by mode, events by confidence, reviewed candidates, events per chromosome stacked by confidence, and an events table whose family links open the review. A switch leaves out recurrent events. The individuals table gains a UPD column and filter (confidence, validated present or absent, not reviewed, no event, not analysed).

### Changed
- **The ROH `UPD? chrN` badge follows the validation**: `present` turns it into `UPD chrN · <origin>`, and `absent` drops it, also from the family report's ROH flags.
- **The family report's UPD section counts the upd step's High and Medium events.** A UPD only the step calls is no longer missing from it. It adds Type, Span (the validated values, else the event's) and Imprinting: C0XYEAK in family 88171200009 (CANDY_mpx_ghent) now reads a maternal isodisomy, segmental and terminal, chr15 80.0–101.9 Mb, where the report gave only the chromosome. The methods text describes the step (`methods_source` ghfc-ngs 9b821d8).
- The Diagnostics panel words a UPD with its validated composition and span (`chr15 · maternal · iso 80.0–101.9 Mb`).

## [0.32.0] - 2026-11-09

### Added
- **Dummy pedigree members.** A pedigree may now hold individuals who were never sequenced and exist only to link real members: the shared parents of MZ twins, or the grandparents joining an aunt to a cousin. Their ID starts with `DUMMY_` (`DUMMY_<barcode>_<path>`: the barcode of the real child they hang from, then `F`/`M` steps, as `DUMMY_B00IDL0_F` or `DUMMY_B00INOK_MF`), the same convention as ghfc-ngs. A dummy may have a row of its own (sex 1/2, phenotype `0`) or be named only in a child's father/mother column; both count. CANDY_mpx is the first cohort to carry them.
  - **Nothing is looked up for a dummy**: no CRAM, VCF column, coverage, STR, ROH, sample QC, PGS or validation, so no missing-file warning or empty column. The variant dialog no longer looks for a dummy parent's CRAM, and validating a child's call as inherited records no carrier row for a dummy parent.
  - **Counts are sequenced samples**: family members and founders, the cohort's samples, the home card, the cohort comparison of the Stats dialogs, the cohort carrier frequency.
  - **Marked wherever members are listed**: the member selector of both family pages lists them muted, under a dashed rule, with a "dummy" badge, and without a checkbox (they are never selected, so no tab reads them). Dummy fathers and mothers are muted in the selector and drawn as grey badges in the cohort table. The family report lists them greyed and italic after the sequenced members, "dummy, not sequenced" under the ID, with no status, and a footnote.
  - **The pedigree still resolves through them**: twins with dummy parents are siblings (the dialogs' relationship labels, the ROH tab's declared pairs). A dummy is never affected or unaffected.

### Changed
- A member whose parents are both missing or dummies counts as a founder (no sequenced parent), as the pipeline's tables already do. Twins with dummy parents are compared with the founders in the Stats dialogs, since they have no de novo calls.
- "Has father" / "Has mother" in the cohort table and Search's "Only samples with both parents" now mean a sequenced parent: a dummy one does not count. The labels say so.

### Fixed
- Validating a child's call as inherited could record a validation for the parent `-` (the placeholder of a missing parent): only a sequenced parent is recorded now.

## [0.31.0] - 2026-11-06

### Added
- **Data files by directory and role.** `/data-<N>` only checked that a session existed, so any logged-in user could read every data directory's files, curation and cohort tables included. Now:
  - an administrator can grant each user a list of data directories (Admin → Users, `data_directories` in the config); none means every one. The header, the default directory, links to another directory (`/goto/<N>`), the gene and variant pages and the refresh notices follow the grants, and a user left with none cannot log in;
  - readers and students get only the files the pages load themselves (IGV alignments, coverage bedgraphs and bigWigs, REViewer images): 403 for any table, curation file or QC file. Curators and administrators keep every file. The role wording of the tabs is no longer presentation only;
  - the role and the grants are read from the config at each request: a role change applies at once, and a removed user's session stops working.
- **Student role**: a reader without downloads (no Download buttons, no TSV from Search), for teaching (the GEM course).
- **Wombat de novo tables are held back when Sample QC finds a wrong relationship.** With a `NOT_PARENT`, `SAMPLE_UNRELATED_TO_FAMILY`, `SAMPLE_SWAP_CANDIDATE` or `MENDELIAN_INCONSISTENT` flag (`denovo_gate` in `sample_qc.yaml`), inherited variants read as de novo by the ten thousand. The de novo sub-tab then shows the QC warning and its row count, and loads only on **Load anyway**, off the event loop. A flag a curator explained does not hold it back; contamination still only warns.
- **Cohort carriers, carrier frequency and families seen**, in the family Wombat tables (and their SNV presets): the individuals of the cohort carrying the variant in its Wombat tables and their fraction of the pedigree, then the families carrying it across every cohort of the user's data directories, linked to the variant page, with the cohorts. From the gene index, which now keeps per-variant counts.
- **The publish workflow creates the GitHub release** from the CHANGELOG section once the package is on PyPI (titled by the annotated tag's message), and refuses a tag without a CHANGELOG entry. Releases had stopped at v0.15.0; v0.16.0 to v0.30.0 were created afterwards.

### Changed
- The somalier report link of the cohort Sample QC panel is shown to curators only, as the data route now serves it to them only.

### Fixed
- **Readers could ignore or restore an SNV validation**: the Ignore switch of the variant dialog is disabled for them, and the write checks the role (#54).
- **Readers could move a file to validate to the trash**: the button is for curators, and the move checks again (#55).
- **The SNV validation guide was missing from installed copies** ("Validation guide not found." in production): it is now inside the package, and the CI wheel check lists it (#56).
- Notes and wave scores are refused to readers by the writers themselves, not only by the hidden controls (#57).
- Diagnostic details (#37, rechecked):
  - when the MANE Select transcript had no c. notation, the c. of another transcript was labelled with the MANE ID; the MANE ID is now kept only for a row with one transcript;
  - an SV diagnostic saved from Search kept only the first six genes, without their overlap; it now records every gene, exonic or genic;
  - a Vedette diagnostic recorded the inheritance label ("none" for a founder, printed as such in the report); it now records the segregation in the report's words, and the genes with their exonic or genic overlap;
  - a WisecondorX call's genes came in a different order at each load; exonic genes now come first, in name order;
  - a diagnostic saved from a file to validate now reads the sample's sex and the family's phenotypes from the pedigree, so a male's chrX call is hemizygous.

## [0.30.0] - 2026-11-05

### Added
- **"Show non-PASS sites" switch in the Vedette tab.** Since Vedette v1.7.0 the family exports also hold the rare cohort sites Vedette filtered (mostly `CohortArtifact`), and v0.29.0 showed them as ordinary rows: 691 of the 6,899 rows of family C0733-011-301, 5 of them under High impact. They are now hidden unless the switch is on, which also shows the Filter column; it is kept in the page link.
- The Vedette tab reads what Vedette v1.9.0 adds, as soon as the families are re-exported with it:
  - **each carrier's own call** (PASS, filtered, or re-genotyped only), its SQ and evidence source: the Own call column and filter are the carrier's, no longer the event's, and breakpoint precision comes from Vedette instead of a guess from the size;
  - **the Parquet file**, read instead of the TSV when present: the SV dialog shows the own call in full (id, FILTER, bounds, pairs, split reads, CIGAR reads, copy ratio, model) without opening the sample's VCF;
  - **site keys**: validations and diagnostics of Vedette calls are keyed by the cohort site's `site_key`, which stays the same across Vedette releases while the row's refined bounds may not;
  - the cohort site's AF, samples merged, precise fraction, mean SQ, HWE p, CN discordance and reference AF (Columns menu and SV dialog), and the panel of normals.

## [0.29.0] - 2026-11-05

### Changed
- **The Vedette tab reads Vedette's new family export** (Vedette v1.4.0 and later), and still opens older files:
  - one row per event, as on Vedette's own page: cohort sites carried by the same members are shown once, with the sites behind them. Calls under the threshold in NDD genes, mosaic and chromosomal events are listed too, with a Kind column and filter;
  - complete gene lists, exonic genes bordered (the old file cut them after six), DNQ for de novo calls, an "Own call" column and filter (own call PASS, filtered, or carried through the cohort's re-genotyping only), and Vedette's impact level "Benign (ClinGen)";
  - members Vedette's QC flags (carrier load, de novo outlier, wavy coverage, …) are listed above the table;
  - caller, model and schema versions come from the export; validations record them.
- Coordinates follow Vedette's: first and last affected base. In the Vedette SV dialog, the start the reads suggest (and "Use as curated position" saves) is the first deleted base too, one after the last base kept; WisecondorX calls keep their convention. The frequency filter is now the cohort carrier fraction (the Rare and De novo presets: ≤ 1 %), and a row missing a value (no GQ on a mosaic event) is no longer filtered out by it.

### Fixed
- The SV dialog no longer misses a carrier's own Vedette call when the sample's VCF does not declare every optional field.

## [0.28.0] - 2026-11-04

### Added
- **Diagnostics record the variant's details when they are saved**, so the family report can give the clinician more than the key and the verdict (#37). From the row the diagnostic is saved from, in new columns after the existing ones in `diagnostics/snvs.tsv` and `svs.tsv`:
  - small variants (Wombat tab, Search): HGVS c. and p. on the MANE Select transcript (else the canonical one), with its RefSeq ID; zygosity; segregation (de novo, paternal, maternal, both); the other family members carrying it, with their phenotype; ClinVar significance; gnomAD AF and FAF95, or "absent"; whether it fits the gene's mode of inheritance in GeneTrek;
  - SVs: the genes overlapped with their overlap (WisecondorX), copy number (Vedette; estimated from the log2 ratio for WisecondorX autosomes), and for Vedette zygosity, segregation and carriers.

  The diagnostic dialog lists them before saving. STR and UPD diagnostics have none: the report already words them from their own files.
- **Family report**: the findings table has a "Genotype and evidence" column, and the HGVS and consequences under each finding. A diagnostic saved before this version says "Not recorded"; saving it again records the details.

### Changed
- The diagnostic files gain their new columns on the next save: the header line is extended in place, and older records stay as they are. ClinVar review status is not in the Wombat tables, so it is not recorded.

## [0.27.0] - 2026-11-04

### Added
- **Vedette tab** in the family page's SVs tab, next to WisecondorX: the family's Vedette calls (`svs/vedette/<FID>.vedette.tsv`), one row per carrier, with every member's genotype and copy number, inheritance, impact level and reason, genes and cohort frequency.
  - Presets: **Rare** (cohort AF ≤ 1 %, carrier GQ ≥ 20; the opening view), **De novo candidates**, **High impact**, **All calls**. Filters for type, size, AF, GQ, impact level, inheritance, genesets and validation status. All of it is kept in the page link.
  - The eye opens the SV dialog with Vedette's details: the carrier's own call before merging (FILTER, evidence source, precise or not, SQ, pairs, split reads, CIGAR reads), or a note that the carrier was only re-genotyped. Precise calls get narrow read windows.
  - **Validations go to `validations/vedette.tsv`**, keyed by locus like the other SVs, with the Vedette site id, caller version and model version, so they can be used to evaluate Vedette. They show on the Validation pages as type "Vedette". Diagnostics are shared with the other SVs.
- **Read Evidence draws deletions and insertions inside reads** (CIGAR, from 30 bp). Events under a few hundred bp are written that way, with no discordant pair or split read; a deletion's in-read evidence also suggests its breakpoints.

### Fixed
- In the SV dialog, "Use as curated position" in Read Evidence could fail to fill in the position (an error in the log instead of the confirmation).

## [0.26.1] - 2026-10-24

### Fixed
- **The app restarted every ~45 s after updating to 0.26.0**, showing "connection lost". Building the gene index for a cohort's WisecondorX table took up to 13 GB, the VM killed the app, and the build started over on every restart. Now:
  - each table is built in a separate, lower-priority process, so a table too large for the machine is skipped (until it changes, and listed under the gene pages' index line) instead of taking the app down;
  - the largest tables need far less memory: 650 MB instead of 13.4 GB for CANDY_mpx's WisecondorX calls, 4.6 GB instead of 14.7 GB for SPARK iWES-v3's 2 GB Wombat table;
  - progress is saved after each table, so a restart continues where it stopped.
- The gene page's consequence column now shows the consequences of that gene's transcripts only. The index is rebuilt once after updating.
- The gene index leaves out WisecondorX segments under every call threshold ("Below threshold"), which the SVs tab and Search hide by default.

## [0.26.0] - 2026-10-23

### Added
- **Gene and variant pages, across every cohort.** Type a gene symbol or a variant (`chr22:50674000:G:A`, `22-50674000-G-A`) in the new header box, on any page:
  - `/gene/<symbol>` lists the gene's small variants (one row per variant with its carriers, families, cohorts and validation tally, then one row per carrier), WisecondorX calls, STR genotypes past normal, ROH segments and diagnostics, from every cohort of every data directory. A previous symbol (`KIAA1109`) opens the current gene (`BLTP1`) and searches both.
  - `/variant/<variant>` shows who carries it, and every validation and diagnostic ever recorded for it, ignored ones included, even when it is in no cohort table.
  - A family of another data directory opens there: the link switches your data directory first.
- **Gene index.** The pages read a local index of the cohort tables, built at startup and checked every 30 min; only tables that changed are read again. It lives in `gene_index_dir` (default `.gene_index/` next to the config file). Families with no cohort-level table are not in it.

## [0.25.0] - 2026-10-22

### Security
- **Data files need a login.** The data directories (CRAMs, coverage, every TSV) were served to anyone who could reach the server. They now answer 401 without a logged-in session, 404 once a directory is removed on the admin page, and are sent with `Cache-Control: private`. Range requests still work for IGV.
- **Passwords are stored as salted scrypt** instead of unsalted SHA-512. Existing passwords keep working: each user's first login rehashes theirs and saves the config. No reset is needed.
- **Login backs off after repeated failures**: 5 free failures per username and 20 per client address, then a doubling wait of up to 15 min. Unknown usernames are treated like real ones, so the login does not reveal which accounts exist.
- **Validations, diagnostics and wave reviews record the logged-in user** as author, not the value of the readonly User box, which the browser could change.

### Added
- **Shareable links.** The address bar now keeps the view, so it can be sent to a colleague who opens exactly the same view:
  - family pages: the open tab, the selected members, the shown Wombat config with its filters, sort and page, and the SV call types;
  - cohort page: the Workflow tab, the right-hand panel tab and the individuals table's column filters;
  - Search: the whole form, run automatically when the link is opened. Sources are named by display name, so a link carries no server path.

  Only values that differ from the defaults are written, so links stay short (`?tab=roh`). Anything the page cannot show falls back to the default.
- **Login returns to the linked page.** Opening a link while logged out goes to the login, then to that page instead of the home page.

### Changed
- **STR tab: "Hide loci where every member is normal" is on by default.** The tab's Download follows the switch.
- **Rows validated "in phase MNV" count as present** in every validation filter. Every status selection used to hide them, including the default.
- **An empty Impacts selection filters nothing on Search**, as in the Wombat tab. It used to show no rows.
- **All validations** shows a present call's inheritance beyond de novo and homozygous (e.g. `maternal`), as the other pages do.
- A Wombat filter change goes back to the table's first page. Choosing an impact level refreshes the table once instead of once per checkbox.

### Fixed
- **Two curators saving at the same time could corrupt a curation file.** Validations, diagnostics, notes, wave reviews, Sample QC acknowledgements, UPD and STR validations and report conclusions now all go through one locked write. Before:
  - the first two saves to a new file could both write the header;
  - lines reached the file only after the lock was released, so the next writer could find it empty;
  - an ignore toggle or a note deletion emptied the file before locking it, so a save in between could be lost.
- **A note or comment starting with a quote lost it.** A comment containing `"` that went through an ignore toggle or a note deletion before this release was saved quoted, and now shows its quotes doubled.
- **Hidden directories under `cohorts/`** (a NAS `.snapshot`) were listed as incomplete cohorts.
- The family member boxes were always ticked, whatever the selection.

### Refactored
- Validation statuses and their consensus are defined once (`utils/validation_status.py`), and Wombat badges and filters are shared by the Wombat tab, Search and the per-file validation page (`utils/variant_rows.py`).
- The three largest files are split: `sv_dialog.py` (into `sv_details.py`, `sv_igv_views.py`, `sv_validation_panel.py`), `search.py` (`search_form.py`, `search_results.py`, `utils/search_rows.py`) and `wombat_tab.py` (`wombat_rows.py`, `wombat_filters.py`, `wombat_stats.py`).

### Note
- **Behind a proxy, the per-address login limit counts the proxy's address** unless uvicorn trusts the forwarded headers (`FORWARDED_ALLOW_IPS`, with `X-Forwarded-For` passed along). Otherwise every user shares one address, and 20 failures from anyone slow logins for everyone.
- Links keep filter values (and on Search, loci and gene names) in the URL query, so they appear in the server's access log, as family IDs in the paths already do.

## [0.24.1] - 2026-10-21

### Fixed
- **Family report: the findings table ran off the page.** An SNV's consequence was VEP's raw comma list (`downstream_gene_variant,missense_variant,…`), one unbreakable word. It now reads as words, most severe first, without up/downstream and other modifier terms when a coding one is there (`missense variant`). Every report table cell can also wrap now, so no long value widens a table past the page.

## [0.24.0] - 2026-10-21

### Added
- **Family report for the referring clinician.** Both family pages have two new buttons at the end of the title row, for curators and administrators only:
  - **See report** opens the report in a full-screen dialog;
  - **PDF** opens the browser's print dialog. The default file name is `<cohort>_<family>_report_<date>`, and each A4 page carries a confidentiality footer and page numbers.

  The report recaps the family in this order: the pedigree; the curator's conclusion; "Results at a glance"; ancestry, with PCA plots; Sample QC issues and their reviews; runs of homozygosity; four polygenic scores (autism, ADHD, epilepsy, intelligence), each a small distribution with every member's percentile; aneuploidy; UPD; and the curators' pathogenic and uncertain findings, with their validation and inheritance. It ends with short methods and the tool versions, and the pipeline version and commit of the run.
  - Aneuploidy combines the Sample QC karyotype for the sex chromosomes with WisecondorX gains or losses covering most of an autosome.
  - It is addressed to the clinician, not to patients, and says so on every page with a research-use disclaimer.
- **Curator conclusion per family**, written in the report dialog and printed at the top of the report. Saved in `reports/family_summaries.tsv`, one row per save; the latest one counts.

### Changed
- On the cohort family page, the previous/next family arrows now sit at the right end of the title row, after the report buttons.
- `jinja2` is now a direct dependency (it was already installed through NiceGUI).

## [0.23.0] - 2026-10-21

### Added
- **UPD validation and diagnostic.** A uniparental disomy is reviewed from the family ROH tab (a new "UPD candidates" strip under the summary) or from the Sample QC Issues table (the review action on a `UPD_CANDIDATE` flag). Both open the same dialog:
  - the ROH and Sample QC evidence for the child's chromosome;
  - the validation history, and for curators a form: present / absent / uncertain, parental origin (pre-filled from the flag), comment;
  - the diagnostic, through the shared diagnostic dialog.

  Records are keyed by family, child and chromosome (`chr2:UPD`), in `validations/upds.tsv` and `diagnostics/upds.tsv`. UPD is a validation and diagnostic kind, so the All and Statistics pages list it.
- **A validated UPD acknowledges its Sample QC flag**: present as confirmed, absent as explained; uncertain leaves it counting. The header badge, member icons, cohort column and panel, home card and exports follow.

### Changed
- **Family Diagnostics panel: STR and UPD lines say what was found.** An STR reads as its gene badge, an `STR` tag and the repeat count: the curated count when a validation recorded one, otherwise `~` and ExpansionHunter's longer allele. A UPD reads `UPD chr2 · paternal`. The raw key, motif and per-member genotypes are in the tooltip. The cohort and standalone family pages now share one panel.

### Fixed
- Diagnostic All always showed a "Type" filter note, even with every type selected.

## [0.22.0] - 2026-10-20

### Changed
- **STR: flags follow the pipeline's new severity tiers** (ghfc-ngs `expansionhunter`). A genotype is flagged when its severity is high (pathogenic) or medium (premutation, or a pathogenic call of low confidence). Intermediate alleles, carriers and common risk alleles are info and no longer counted as flagged. This applies to:
  - the "EH (n flagged)" count;
  - the cohort flagged table and its download;
  - "common in cohort";
  - the REViewer message.

  Tables written before the pipeline had severities keep the old rule until their family is rebuilt.
- **Sample QC: contamination is the pipeline's own CHARR** (Lu et al. 2023). It is drawn against 0.02 (medium) and 0.05 (high). somalier's estimate is shown and exported as `somalier_charr`.

### Added
- **STR:**
  - `premutation` as a status and threshold (FMR1 55–200);
  - a Severity column on the family table and the cohort tables;
  - a `?` on low-confidence alleles;
  - Confidence and Read length columns in the locus dialog;
  - High and Med. counts on the cohort Loci table.
- **Sample QC: the new flags are worded.** Readers get neutral labels:
  - `CONSANGUINITY` and `RELATED_BEYOND_PEDIGREE`: "Pedigree relationship inconsistent";
  - `MZ_TWIN_CANDIDATE`: "Possible identical twins";
  - `UPD_CANDIDATE`, in a new "Uniparental disomy" category;
  - `RELATEDNESS_UNRELIABLE`, under "Across families".
- **Sample QC: pairs whose flags are only information** (twins, consanguinity, a third degree across families) are drawn as:
  - grey diamonds in the relatedness plots;
  - "Mismatch (info)" in the pair table;
  - dashed edges in the cross-family network, which gains a Flag column.

### Note
- Acknowledgements are keyed by flag code. Consanguinity acknowledged under `UNEXPECTED_RELATED_IN_FAMILY` comes back as an unacknowledged `CONSANGUINITY` (info) once the pipeline reruns.

## [0.21.0] - 2026-10-20

### Added
- **TSV downloads on every tab.** Every cohort tab except Statistics, and every family tab, has a Download button.
  - The file holds what the tab shows: the individuals that pass the cohort table's filter, or the family's selected members, plus the tab's own selectors. Every column is included, not just the one plotted.
  - Per-sample files start with `FID, IID, sex, phenotype`. A family file and a cohort file of the same kind have the same columns.
- **What each tab exports:**
  - **Ancestry:** region labels, PC1–PC20 and the admixture proportions (`snp_coverage`, `admix_<component>`, read from the pipeline's `Q.tsv`).
  - **Polygenic Scores:** the region and every trait z-score, one row per sample.
  - **ROH:** F_ROH, the percentile against the reference group, F short, intermediate and long, pattern, grade and flags. The family tab also offers the segments, the genes in ROH and kinship, separately or as a zip.
  - **STR:** the cohort's flagged genotypes; on the family page, every genotype of the selected members with validation and diagnostic.
  - **Sample QC:** three tables, separately or as a zip:
    - flags, with the curators' acknowledgement (status, note, user, date);
    - sex karyotype and sample quality;
    - pairs.
  - **Wombat and SVs:** the table's rows and visible columns as currently shown.
- **Files follow the user's role, like the tabs.** Readers get the neutral wording, an "Atypical" karyotype and only the pedigree-declared pairs. They get no evidence, observed relationship, ROH category or parents' kinship, and no acknowledgement note that could name a relationship.

### Fixed
- The Locus and Disease filters of the family STR table now filter.
- Filtering the family Polygenic Scores table keeps its sort.

## [0.20.0] - 2026-10-20

### Added
- **Sample QC from the ghfc-ngs `sampleqc` step (somalier).** The app reads each family's and cohort's `qc/<id>.<label>.{samples,pairs,flags}.tsv` and shows:
  - relatives across families;
  - relationship errors inside a family (not the declared parent, half vs full sibs, unexpectedly related, duplicates);
  - sex mismatches and possible sex chromosome aneuploidies;
  - contamination and Mendelian errors.
- **Family page: a Sample QC tab.**
  - The issues, with relatives in other families linked to their family.
  - A kinship matrix (observed against pedigree) and the KING kinship / IBS0-IBS2 plot.
  - X/Y copy numbers with karyotype boxes, and chrX heterozygosity.
  - Contamination and Mendelian error plots against the cohort.
  - A QC badge in the family header opens the tab, and flagged members get a warning icon.
- **Cohort page.**
  - A Sample QC column with a filter in the individuals table.
  - A Sample QC panel that follows the filters, with a link to somalier's HTML report.
  - A cross-family network where "hub" samples, related to many families, stand out. These are more likely contamination or population structure than real relatives.
- **Home cards** show how many individuals have a high-severity QC issue.
- **De novo warning.** Wombat de novo tables warn when the family has a non-parent, swap, duplicate, contamination or Mendelian flag.
- **Curator acknowledgements.** A curator can mark a flag as explained (known twins, known consanguinity…) or as a confirmed issue, with a note, in `validations/sampleqc.tsv`. Acknowledged flags stop counting in the badges, the cohort column and counts, the home cards and the de novo warning; confirmed issues still trigger the de novo warning.
- Wording follows the ROH tab: readers get neutral labels, no evidence and only the pairs the pedigree declares related.

## [0.19.2] - 2026-10-20

### Added
- **Suggested breakpoints in Read Evidence.** Each side of the SV gets:
  - **An exact position** from the carrier's soft-clipped and split reads, with a confidence: strong, moderate or weak. Reads whose orientation doesn't fit the SV type count less.
  - **The interval** the discordant pairs allow, shaded green.
  - **For deletions and duplications, a check against the coverage**: it must step the right way at that position. When the reads give no position (repeat-mediated events), the coverage step is offered as an approximate one, dashed and marked "≈". Inversions and other balanced events are judged on reads alone.
- **"Use as curated position"** fills the curated start and end from the suggestion ("Use approximate position" for a coverage step).
- **The read views follow the curated position.** Any change to it re-centres IGV, Read Evidence and the Copy Number View.
- **A 25 bp read-depth line** over the copy number in Read Evidence (2 × depth / the sample's median depth, not corrected by the panel) shows the exact point where coverage drops or rises.
- **"Show MAPQ 0 reads"** in Read Evidence draws evidence from reads with mapping quality 0 (repeats, such as the 22q11.2 low-copy repeats), faded. They never count toward the suggestions.

### Changed
- **WisecondorX calls get ±5 kb windows at each breakpoint** (was ±1.5 kb), since their breakpoints can be off by more than 1 kb.
- Split-read links rise higher, as half-ellipses with steep ends.

## [0.19.1] - 2026-10-20

### Changed
- **Read Evidence draws only the evidence**: discordant pairs (with both read bodies), split reads, soft-clip clusters and mates on another chromosome. Concordant pairs are no longer drawn; the range their insert sizes normally fall in (2.5-97.5 percentile) is shaded instead.
- **Copy number on the Read Evidence plot.** Each sample and window is one plot. Insert size is on the left axis, and copy number on the right, from the normalised coverage divided by the control panel, as in the Copy Number View. A sample with coverage but no CRAM keeps its copy-number row.
- **Split reads** join their two aligned parts with an arc rising above them, so the link no longer hides the deletion and duplication lines.
- **Soft-clip clusters** (several reads clipped at the same position, as at a breakpoint) are drawn as bars at the foot of the plot.
- **Read Evidence comes first in the SV dialog**, with the Auto / Single / Split toggle. The Copy Number View is folded and drawn when opened.
- **Navigation rulers** under each Read Evidence window. The mouse wheel no longer zooms Read Evidence or the Copy Number View: it scrolls the dialog, and dragging pans.

### Fixed
- The cohort that built a CNV control panel (GHFC-NT) now uses that panel itself, instead of showing "no control panel".
- The Read Evidence legend no longer wraps into the first plot, and the insert-size axis ends on a round value.

## [0.19.0] - 2026-10-19

### Added
- **Copy number in the SV dialog.** When the carrier has the normalised coverage bigWig written by the ghfc-ngs `cnv_coverage` step, the SV dialog shows a "Copy Number View" in place of the IGV coverage view. It has one plot per sample (carrier, parents, any added member) with a shared zoom.
  - Copy number = expected ploidy × sample / median of the cohort's control panel (`cnv_panel_dir` in its params file, built by the `cnv_panel` step), PAR-aware on chrX/chrY.
  - Bins where the panel is unreliable are greyed.
  - Each sample's karyotype and fit to the panel are shown, highlighted when the fit is worse than the panel's own cut-off.
  - Without a panel, or for a karyotype the panel has no group for, the sample's own normalisation is shown, with the reason.
  - Samples without a bigWig keep the IGV coverage view.
- **Read evidence (samplot-like) in the SV dialog.** Read pairs are drawn at their insert size and coloured by orientation, as in IGV's "pair orientation & insert size" colouring:
  - deletion (`+-`, large insert);
  - duplication (`-+`);
  - inversions (`++`, `--`);
  - mates on another chromosome.

  Split reads and a coverage strip are drawn too, for each sample with a CRAM. This needs the new `reference_fasta` config key, the FASTA the CRAMs were aligned to.
- **Single window or one per breakpoint.** The IGV read view and the read evidence show a short SV in one window, and a long one (wider than IGV's 30 kb alignment window) at each breakpoint. An Auto / Single / Split toggle overrides the choice.
- The sample dialog's coverage track uses the normalised bigWig when there is one.
- Workflow tab labels for the `melt`, `cnv_coverage`, `cnv_panel` and `sampleqc` steps.

### Fixed
- The read view of an SV shorter than 3 kb no longer shows two overlapping windows.

## [0.18.2] - 2026-10-19

### Fixed
- **Cohort de novo tables without a header** (CANDY_mpx, CANDY_mpx_ghent, PMS: a blank line, then the rows) are read with the header of a family file of the same config. This fixes:
  - the family Stats dialog's "Compared with the cohort", which showed every sample at 0;
  - the Search page, which built no table on them;
  - the cohort page's Statistics panel.

  With no family header that fits, each says the file has no header instead of showing wrong results.
- **The Search page's default Wombat source** no longer depends on file listing order, and a table under the older `.annotated.` name is listed under its config name (`strict`, not `annotated.strict`), in Search and in the Statistics panel.

## [0.18.1] - 2026-10-19

### Added
- **Variants per sample in the family Stats dialogs** (Wombat sub-tabs and SVs → WisecondorX), to spot a sample with an abnormal number of calls, such as a child with dozens of de novo variants.
  - "Variants per Sample (current view)": one bar per selected member, following the table's filters (SNV/Indel for Wombat, call type for SVs).
  - "Compared with the cohort (unfiltered)": each member's raw count placed on the cohort's per-sample distribution for the same config, from the cohort-level Wombat results or WisecondorX BED. Shows the group's median [Q1-Q3], the member's percentile and a High/Low flag (outside Q1-Q3 by more than 1.5 × IQR), with a histogram per group.
  - Founders and non-founders are compared within their own group, every pedigree sample counting 0 when it has no call, so the parents' zeros do not make every child with a de novo call look like an outlier.

## [0.18.0] - 2026-10-15

### Changed
- **Gene badges open GeneTrek's table on the gene** (`?search=SYMBOL`) instead of its gene dialog (`?gene=`).

### Added
- **More GeneTrek links.** The family ROH tab's "Genes in ROH" Gene column and the STR `Locus` columns (family EH table, cohort loci and flagged genotypes) are gene badges, coloured by your tiers and linked to GeneTrek; an STR locus is shown under its id and linked as its gene (`FXN_A` as FXN).
- **An SV's `chr:start-end`** (SVs tab, Search results) opens GeneTrek's table on the genes the region overlaps, through the `#search=` fragment so a patient's locus stays out of server logs.

## [0.17.0] - 2026-10-15

### Added
- **Gene badges come from GeneTrek.** The genesets and their membership are read from GeneTrek's API (`genetrek_url` in the config, default the dev instance `https://genetrek-py.dev.pasteur.cloud/`), no longer from the packaged `genesets.yaml` / `genesets.tsv`, which are removed.
  - The whole GeneTrek table is downloaded once per GeneTrek release (about 4 MB) and cached in `genetrek_cache_dir` (default `.genetrek/` next to the config). The app checks for a new release every 6 hours and works offline on the last one.
  - Old and alias symbols resolve to the current gene: a VEP `KIAA1109` is coloured as `BLTP1`.
  - Clicking a badge opens the gene in GeneTrek (`?gene=SYMBOL`). The tooltip lists the gene's genesets by tier, how many other GeneTrek sets it is in, and its LOEUF, s-het, EAGLE class and mode of inheritance.
  - The "+N genes" badge opens GeneTrek's table on all of the cell's genes, and the SV dialog links its region to GeneTrek. Both use the `#search=` fragment, which never reaches a server log.
- **Gene badge settings in the Profile page.** Each geneset is assigned to Tier 1-4, Show (tooltip only) or Hidden; a gene takes the colour of its best tier, and each tier's colour can be changed. A live preview shows the result. Settings are saved server-side in `<config name>.preferences.yaml`; an administrator can make theirs the default for everyone.
- **Geneset filters offer GeneTrek.** The Search page and the family Wombat tab filter on the user's tiers ("Tier 1", "Tiers 1-2"...), every GeneTrek gene list, and the data directory's `params/genesets/*.tsv` as before, in one grouped, searchable menu.
- **MOI column** in the Wombat tab, the Search results and the variant dialog: whether each variant fits its gene's modes of inheritance (✓ consistent, ? possible, ✗ inconsistent), with the reasoning in the tooltip.
  - Modes are pooled from all of GeneTrek's inheritance sources.
  - Recessive genes: homozygous with carrier parents, compound heterozygous in trans or in cis, a single heterozygous variant. Second hits are looked for among the rows of the same table.
  - A male's chrX call outside the pseudoautosomal regions is read as hemizygous, and a dominant variant inherited from an unaffected parent is marked possible.

### Changed
- Gene badges of every table are sorted best tier first and capped at six (the Wombat tab and validation pages were not), with a readable text colour on any badge colour.
- Gene badge tooltips in tables are multi-line instead of one clipped line.

### Fixed
- **Wombat sub-tabs opened more than 30 s after the page loaded showed no table.** Tables now wait for their container with no timeout, and each sub-tab is built the first time it is opened.
- The family Wombat tab's geneset filter split `VEP_SYMBOL` on `,` only, so `&`-joined symbols never matched.

## [0.16.0] - 2026-10-13

### Added
- **STR diagnostics**, beside the SNV and SV ones.
  - The family STR tab's locus dialog lists each member's diagnostic at the locus. A button opens the SNV/SV review dialog, with its history, ignore toggles, and a save form for curators.
  - Diagnostics are saved to `diagnostics/strs.tsv`, keyed `<chrom>:<pos>-<end>:<LOCUS>` like STR validations. `Gene` is the locus's gene and `Impact` the member's pipeline status.
  - A diagnosed member's cell in the EH table carries a `Dx` badge.
  - The Diagnostic All and Statistics pages list STR beside SNV and SV, with a type filter. So do the cohort and home summaries and the family Diagnostics panel.
  - Diagnostic kinds are listed once, in `utils/diagnostic_files.py`.

### Fixed
- **REViewer images were never found.** The ghfc-ngs `EXPANSIONHUNTER_REVIEWER` step writes them to the sample's `str/expansionhunter/reviewer/`, not `str/expansionhunter/`. It also names each image after the catalog's LocusId, so a variant of a multi-variant locus (`FXN_A`, `NOP56_CGCCTG`) is drawn under its locus (`FXN`, `NOP56`). The dialog now falls back to that name.
- **A missing REViewer image now says why.** The pipeline draws flagged genotypes only, so the dialog reports "not flagged, not drawn", "REViewer not run yet", or "no REViewer image" (an anomaly).
- **Diagnostic writes refuse viewers server-side**, not only by hiding the save button. The ignore toggle is disabled for them.
- **An SV diagnostic saved from the search page was never shown again.** The search page saved it under `chr:start-end`, while every table, the search page's own included, reads SV diagnostics under `chr:start-end:dup|del`. It is now saved with the type suffix, as the SVs tab does. Diagnostics already saved without the suffix are not migrated and stay hidden until rewritten.

## [0.15.0] - 2026-10-12

### Added
- **STR tab on the family page**, with an **EH** (ExpansionHunter) sub-tab, for the ghfc-ngs `expansionhunter` step. Other STR callers will add sibling sub-tabs.
  - **One row per locus, one column per member.** Each allele is a badge: its repeat count, coloured by its class against the STRipy thresholds, with `·F` for flanking-only support and `·IR` for in-repeat reads. Hovering a badge shows the CI, read counts, coverage and cohort percentile. Loci are sorted most severe first, and a switch hides loci where every member is normal.
  - **Flags:** `↑` marks a child whose longest allele is above both parents' at a non-normal status. **"common in cohort"** marks a locus where at least 5% of the cohort is pathogenic, carrier or intermediate (ARX_2, XYLT1), which points at the catalog or the thresholds rather than the person.
  - **Cohort context:** the cohort's `loci.tsv` and `genotypes.tsv` add the founders' median, 99.9th percentile and maximum, and each member's percentile. They are read off-thread and cached on the file's stat. Without them the tab shows the family alone.
  - **Locus dialog:** a histogram of the founders' longest allele with the thresholds and the members marked, then each member's full call. Each member's REViewer image is shown when the pipeline has written `<sample>.<catalog>.<locus>.svg`. The name pattern is set in `config/str.yaml`.
  - A family with several catalog labels gets a selector.
- **STR panel on the cohort page**, beside Statistics, Ancestry, Polygenic Scores and ROH, following the individuals table's filters.
  - **Loci:** how many of the individuals shown are pathogenic, carrier or intermediate at each locus. Beside them, the founders' 99.9th percentile and maximum and the "common" flag, both computed over the whole cohort.
  - **Flagged genotypes:** each shown individual's flagged calls, with allele badges and cohort percentile, linked to the family.
  - A locus opens the founders' distribution with the shown flagged individuals marked, the 25 longest at most.
- **STR validation for curators.** The family STR tab's locus dialog lists the locus's validations and, for curators and administrators, has a form: member, present / absent / uncertain, inheritance, curated repeat count and comment.
  - Validations are saved to `validations/strs.tsv`, keyed `<chrom>:<pos>-<end>:<LOCUS>`. The same file layout as `snvs.tsv` and `svs.tsv` means the shared loader and badges read it unchanged.
  - The writer refuses viewers server-side, not only by hiding the button.
  - A validated member's cell in the EH table carries the ✓ / ✗ / ? / ⚡ badge.
  - The All validations and Statistics pages list STR beside SNV and SV, with a type filter and their own colour. An STR row opens its family page.
- `ExpansionHunter (STR)` label for the step in the Workflow status. An STR flag in the sample dialog's availability badges.

### Fixed
- **The standalone family page (`/family/<FID>`) listed no members for a pipeline-written pedigree.** ghfc-ngs writes `<FID>.pedigree.tsv` without a header, and the loader took its first member for one, so the page reported "No pedigree file found for this family." and every tab had no members. Family pedigrees now use the cohort pedigree's header detection: headerless files are read by position (FID, IID, father, mother, sex, phenotype), headed ones by column name as before.
- **A headerless cohort pedigree whose first family ID starts with `FID`** (`FID001`) lost its first member to header detection, which was a prefix test. A first line is now a header only when it names a known pedigree column.

## [0.14.0] - 2026-10-12

### Added
- **A test suite** of 186 tests, running in about 5 seconds, plus 3 known issues marked `xfail`. It runs on a synthetic data directory and reference bundle built per test, so it needs no access to the data mount.
  - **Unit tests:** pedigree loading, cohort discovery and change detection; ancestry and ROH file discovery and readings; the run record and parameters file; curation file read/write; config loading; the plot builders; and validation of every shipped YAML config.
  - **UI tests:** NiceGUI's user simulation logs in as each role and opens the home, cohort and family pages and every lazy tab. A test fails on any error the page logs. The ROH tests check that relationship readings reach curators only.
  - **Boot test:** a subprocess starts the real server and checks `/health`, the login page and the redirect.
- **Continuous integration** (`.github/workflows/ci.yml`), on every pull request and push to main:
  - ruff check and format;
  - the tests on Python 3.12 and 3.13 with the locked dependencies;
  - a `package` job that builds the wheel, checks it ships its config and static files, installs it **without the lock file** (as `uvx` does in production) and runs the whole suite against it.
- **A weekly upstream check** (`upstream.yml`) does that unlocked install every Monday and opens an issue when an upstream release breaks the suite. The Polars 2.0 failure of 0.13.1 came from PyPI, not from a commit, and would have shown up here first.
- **Gated publishing:** `publish.yml` runs the full CI before building, and refuses a tag that does not match the `pyproject.toml` version.
- **Dependabot** for the workflow actions and `uv.lock`.
- `--show` option to open a browser tab on start, for local use.

### Fixed
- **The server no longer tries to open a browser when it starts.** `ui.run` defaulted to `show=True`, including in production on a headless VM.
- **Multi-line diagnostic comments corrupted `diagnostics/snvs.tsv`.** The comment was written raw, so a newline split the record. The SNV and SV validation dialogs had the same problem with tabs. All curation writers now share one `clean_tsv_field`.
- **A float-stringified parent ID (`0.0`, `-9.0`) was kept as a real parent**, so the founder was not counted as a founder. Sex and phenotype were already normalised.
- **`load_config` crashed on an empty key** such as `data_directories:`, and an empty `ancestry_reference_dir:` became the literal path `None`.
- **A hot-added data directory could reuse a removed directory's static prefix**, while the removed directory's route stayed mounted.
- **`norm_chrom("Chr1")` returned `CHR1`**: only a lowercase `chr` prefix was stripped.
- **A bundle release candidate (`1.0.0rc1`) outranked its release** when choosing the default variant.
- `pyyaml` is now a declared dependency. It was imported throughout but only arrived through NiceGUI.

### Changed
- **Polars 2 is supported again.** The requirement is now `polars>=1.17,<3`, and the lock moves to 2.0.0, which is what a production install now gets. 0.13.1 had capped it below 2 as a stopgap.
  - **The audit:** every Polars call was checked against the 2.0 upgrade guide, and the behaviours the app relies on were probed on 1.37 and 2.0 with identical results.
  - **Test runs:** the suite passes on 2.0.0, on the newest 1.x and on 1.17.
  - **Real data:** a pass under 2.0 covered every family and cohort tab and a cohort search.
- **Row order is now explicit wherever it matters.** Polars 2 guarantees no output order for a join or `unique` unless asked; the app had kept its order by accident until now. The two ancestry joins request `maintain_order="left"`, and the WisecondorX de-duplication in search requests `maintain_order=True`. `join(maintain_order=)` arrived in Polars 1.17, which is the new floor.
- **CI tests Polars 1.x alongside the locked 2.x:** a `polars-1x` job runs the newest 1.x and the 1.17 floor.
- **Plotly 7** (7.1.0) is now locked; the requirement is unchanged at `>=5`. **NiceGUI 3.18** and other minor updates come from Dependabot.
- **Ruff's rules are pinned** in `pyproject.toml` (`E4`, `E7`, `E9`, `F`, the set enforced until now). Ruff 0.16 widened its defaults, which would have changed what CI enforces on an upgrade. Markdown files are excluded from formatting. Ruff is locked at 0.17.
- **The Wombat aggregation** (one row per variant and sample) was duplicated between the family tab and search. It is now `utils/wombat.py::aggregate_by_variant`, and it joins distinct values in first-seen order. Before, the order of a merged cell such as `GENEA,GENEB` could differ between runs and Polars versions.
- The 13 pre-existing ruff errors are fixed, so lint can gate CI.

## [0.13.1] - 2026-10-12

### Fixed
- **Every cohort showed "Unreadable pedigree file — "column_6" not found" once polars 2.0 was installed.** Production installs with `uvx`, which ignores `uv.lock` and took polars 2.0.0 on its release. Polars 2.0 numbers headerless columns from `column_0` instead of `column_1`, and the pedigree loader renamed them by those generated names. It now renames by position, so it works on both versions.
- **The Wombat tab failed on every family under polars 2.0** ("`concat` was removed in version 2.0"). `str.concat` is replaced by `str.join`, available since polars 1.0.
- **The cohort Ancestry and Polygenic Scores tabs were silently empty for GHFC-NT and dataset_paper_20251010**, on any polars version. In those cohorts' tables, the first rows of `family_id` are numeric, so polars typed the column as an integer, then failed on `C0733-008-000-039` / `AU-ANG-FER-MPX3`. `read_tsv_or_none` takes a `string_columns` option, and the ancestry, PGS and ROH readers use it for their identifier columns.

### Changed
- `polars` is capped below 2 until the code is audited against 2.x. The fixes above make the known breakages version-independent, but a major release can also change behaviour silently.

## [0.13.0] - 2026-10-12

### Added
- **ROH tabs on the family and cohort pages** for the new ghfc-ngs `roh` step (runs of homozygosity, `ancestry-pgs roh` ≥ 0.2.0). Every value is shown against the unrelated 1kGP+HGDP reference genomes of the person's own ancestry region, read from the bundle's `roh/` tier (`v<bundle>/bundle/roh/reference_froh.tsv.gz`), before the fixed published thresholds. Region comes first because the fixed thresholds alone would mislabel whole populations: among unrelated reference genomes, F_ROH > 0.03 holds for 150 of 682 South Asian and 61 of 126 Middle Eastern ones, against 17 of 665 European ones.
- **Family ROH tab**, with five blocks:
  - **Summary:** one row per member, with F_ROH and its percentile within the region, F by segment class, the population-vs-recent pattern, a grade, and flags for a UPD candidate chromosome or a failed call-rate check.
  - **Against the reference:** per reference group, a strip of the reference with the members on it (F_ROH, F long or F short + intermediate), and the population-vs-recent plane whose 95th-percentile lines delimit the pipeline's four patterns.
  - **Genome:** chromosomes 1–22 with each member's segments by length class and the reference hotspots shaded; a UPD candidate chromosome is outlined.
  - **Genes in ROH:** longest ROH first, with genes mostly inside reference hotspots hidden by default.
  - **Kinship:** KING kinship checked against the pedigree, so a declared parent–offspring or sib pair at the wrong degree is flagged as a mismatch.
- **Cohort ROH sub-tab** in the right-hand panel, following the individuals-table filters:
  - horizontal split violins per reference group, the cohort beside its reference, or the cohort alone by phenotype or sex;
  - the population-vs-recent plane for one group;
  - grade and pattern counts;
  - a list of flagged individuals linked to their family;
  - a full-width dialog with the founders' genome-wide ROH islands (`roh_windows.tsv`) against the reference hotspots.

  Only the cohort `froh` table is read: the cohort segment and gene tables run to 31 and 93 MB.
- **Role-dependent wording.** Viewers see neutral grades (Elevated / High / Very high / Mild) and only the kinship pairs the pedigree declares related. Curators and administrators also see the relationship each grade is typical of, the parents' kinship and expected F, and every kinship pair. A first-degree reading can reveal incest, which ACMG asks to be handled under an institutional policy. This is presentation only: the raw TSVs remain reachable through the data directory's static route.
- **`config/roh.yaml`** — grade thresholds and wording, pattern and segment-class colours, KING degree bounds. They mirror ancestry-pgs constants; no component hard-codes a threshold.
- `roh` in `config/pipeline_steps.yaml`, labelled "Runs of homozygosity".

### Changed
- Ancestry file discovery takes the set of result kinds as a parameter, so the `roh/` directories, which share the `<id>.apgs_b<bundle>_<tag>.<kind>.tsv` naming, reuse it.
- The chromosome backbone of the search statistics ideogram (bands, outline, Mb grid) moved into `utils/ideogram.py`, shared with the ROH genome view. Its output is unchanged.
- The phenotype and sex plot palettes moved from the cohort PGS tab into `utils/pedigree_labels.py`.

## [0.12.0] - 2026-09-22

### Added
- **A cohort is now any directory under `cohorts/`.** Directories whose `<NAME>.pedigree.tsv` is missing — or present but unparseable — are listed on the home page as *Incomplete Cohorts*: amber, non-clickable cards naming the file they need, instead of being silently skipped. Six such directories existed on the GHFC data directory and were invisible. `DataStore.cohorts` still holds only explorable cohorts, so the header dropdown, validation pages and search are unchanged; the rest arrive in `DataStore.incomplete_cohorts`, which distinguishes a missing pedigree from an unreadable one because the two need different fixes.
- **Full-width `General` / `Workflow` tabs on the cohort page.** `General` is the individuals table and the right-hand panels that follow its filters, unchanged. `Workflow` gathers everything about the pipeline run and exists only for a cohort with a `<NAME>.params.yml`.
- **Pipeline status, read from the workflow's own run record.** The ghfc-ngs workflow writes `.ghfc-ngs.state.json` into each cohort directory with per-step `{done, total, pct}` counts (schema: `COHORT_STATE.md` in bourgeron-lab/ghfc-ngs), and genetics-viz never recomputes them — re-deriving would duplicate the pipeline's planning logic, and a cold existence check costs ~5.6 ms over the CIFS mount, so a 2700-sample cohort would be a minute of stat calls. Home page cards gain a foldable **Status** item: a status chip and an "N/M steps complete" summary collapsed, per-step progress bars when opened. The Workflow tab shows the full record — run timings and duration, last successful run, pipeline version and commit, run history — with warnings for a stale `running` record (there is no heartbeat, so a killed run leaves one behind), counts measured before the run, and outputs a failed run may not have published. A step the record reports as `null` renders "not measured", never 0%: unmeasured and zero are different facts.
- **Drift detection.** The Workflow tab re-hashes the local pedigree and params file against the checksums in the record, flagging "the pedigree has been edited since this run". The paths inside the record are compute-cluster paths, so the local files are hashed instead.
- **The cohort's `params.yml` beside the pipeline's own reference for it**, two side-by-side panels under the status, each scrolling internally so the page never grows a long scrollbar. The parameters file is shown verbatim — these files carry a great deal of their meaning in comments. The reference is `documentation/params.md`, fetched at runtime from the public ghfc-ngs repository (stdlib `urllib`, 10s timeout, cached an hour — no new dependency) rather than vendored, since it changes often. Read outside its own repository, its repo-relative links are rewritten to absolute GitHub URLs opening in a new tab, with `/tree/main/` for the one directory link; its 73 in-page anchors resolve inside the panel via markdown2's `header-ids`, with clicks intercepted so the page neither jumps nor collects a URL fragment. A failed fetch degrades to a note naming the error plus a link to the original, leaving the rest of the tab intact.
- **`config/pipeline_steps.yaml`** — step labels, display order and run-status chip colours. Display metadata only: completion is measured by the pipeline, never recomputed here. A step the pipeline reports but this file does not know is shown under its raw name.

### Fixed
- **An unknown cohort name in the URL returned a 500.** `create_header` passed the name straight into a `ui.select` value; Quasar raises when the value is not among the options, which fired before the pages' own "cohort not found" branches could run, making them dead code. Those branches now work, and a pedigree-less cohort directory explains what it is missing instead of erroring.
- **The cohort cards lost most of their width to layout defects**, which the new Status panel made visible: `nicegui-card`'s own 16px padding doubled with the 16px on each `q-card__section` (32px a side), and because `nicegui-card` is a flex column with `align-items: flex-start` the sections did not stretch, coming out 274px wide in a 320px card — so nothing inside lined up with the card's edges. Sections now carry `w-full`, the card carries `p-0`, and padding is `pl-2 pr-3` to offset the 4px accent border. Usable content went from 250px to 296px with symmetric insets, and no element overflows at any container width from 360px up.
- **Two flex-sizing overflows on the new panels.** Long file paths escaped their card because `.nicegui-column` sets `align-items: flex-start`, so a child is sized by its content and `truncate` has no width to act on; those labels now carry `w-full`. Separately, the step rows' `whitespace-nowrap` counts gave the home card's Status expansion a 299px min-content width — a flex item will not shrink below its content, and that floor propagates up the ancestor chain — which forced the card section to 331px inside a fixed 320px card and clipped the phenotype table's last column. Every flex item in the chain now carries `min-w-0` and truncates, and the card's compact rendering drops the unit noun (`100% · 522/522` rather than `100% · 522/522 samples`); the Workflow tab, which has the room, keeps it.

### Changed
- Cohort discovery was hand-copied into `DataStore.load()`, `take_snapshot()` and `reload()`; all three now share one `_iter_cohort_dirs()` generator. `take_snapshot()` additionally watches `<NAME>.params.yml` and keys every cohort directory rather than only pedigree-bearing ones, so a directory appearing or gaining a pedigree is detected. The run record is deliberately *not* watched: the pipeline rewrites it on every run, and a reload re-parses every pedigree in the data directory — its reader caches on the file's own stat instead.

## [0.11.0] - 2026-09-21

### Added
- **Ancestry and Polygenic Scores tabs on the cohort page** — the right-hand Statistics panel becomes three tabs. Both new tabs read the cohort-level pipeline output and follow the filters applied to the individuals table.
- **Cohort Ancestry tab** — every cohort member on PC1×PC2 over the reference panel, which a checkbox (ticked by default) can hide. Points are coloured by predicted region and outlined red when flagged as outliers; the tooltip names the sample, region, population and confidence. Beside the plot, the region distribution as a pie plus a count/percent table. For EAGER that is 586 samples across 7 regions.
- **Cohort Polygenic Scores tab** — violins of the cohort's z-scores for a selected trait. The grouping axis is Phenotype, Sex or predicted Region; an optional split draws each group as two sex halves; and a region multiselect restricts which samples are included. Group sizes are printed on the axis and the individual points are overlaid, because filtering by region can leave groups of a handful of samples.
- **Bundle/filter-tag selector** on the cohort and family ancestry tabs, shown when a directory holds more than one variant.

### Fixed
- **The strictest filter-tag variant is now preferred.** Ancestry directories now hold two variants of the same bundle — `dp6gq15` and `dp10gq20` — and the tags were sorted as plain strings, so `dp6gq15` won because "6" sorts above "1" at the third character. The family tabs released in 0.10.0 therefore switched variant silently as soon as the second one appeared. Tags are now ranked by their depth and GQ thresholds.
- Pedigree sex and phenotype codes written float-stringified (`-9.0`, `1.0`, as the PMS cohort does) were not recognised as their integer equivalents, so they grouped as unknown.

### Changed
- The shared PCA plot builders moved from the family Ancestry tab into `utils/ancestry_plots.py`, and the phenotype label helpers from `home.py` into `utils/pedigree_labels.py`, so the cohort tabs reuse them rather than importing another page's private functions.
- The cohort violins are Plotly, the second deliberate exception to the project's ECharts default — ECharts has no violin series, and the sibling Statistics tab is already Plotly.

## [0.10.0] - 2026-09-17

### Added
- **Ancestry tab on the family page** — the family's samples projected onto the versioned `ancestry-pgs` reference panel. Four scatter plots: PC1×PC2 and PC3×PC4 over the full panel, then the same pair zoomed to a window covering the family plus every reference sample of the regions predicted for it (~13× magnification for a single-region family). The reference cloud is one series per region, so the legend toggles regions, and it is `silent` so it never steals a tooltip from a family point. Family samples are labelled diamonds filled with their predicted region colour, red-bordered when flagged as outliers. Above the plots, a table of predicted region, population, both confidences, kNN distances, local reference density and the outlier flag.
- **Polygenic Scores tab** — the per-family `pgs_zscore.tsv`, which the pipeline writes wide (one row per sample, ~100 score columns), transposed to one row per trait and one column per member, with a diverging colour scale on the z-scores and a text filter on the trait name.
- **`ancestry_reference_dir` config key** — root of the references tree. The bundle version subdirectory is derived per family from its own filename tag (`apgs_b1.0.0` → `v1.0.0`), so each family is plotted against the panel it was actually projected onto rather than a globally pinned one. The reference panel is cached per bundle and read once, not per page load.
- **`config/ancestry.yaml`** — colourblind-safe reference region colours and the PGS z-score colour scale.
- Both tabs carry existence probes and are disabled for families with no `ancestry/` directory, which is currently the majority. They are wired into the cohort-scoped and the standalone family page.

### Fixed
- **`save_config` no longer drops unknown top-level keys.** It rewrites the whole YAML from known fields, so `poll_interval` was already being silently deleted the next time an administrator added a user or a data directory; `ancestry_reference_dir` would have inherited the same fate. Both are now emitted when they carry information.
- A missing or unconfigured reference panel is treated as a degraded state rather than a failure: the Ancestry tab still plots the family's own samples and names the missing config key, instead of erroring.

### Changed
- CLAUDE.md structure listing corrected — the continuous-score config file is `config/continuous_scores.yaml`, not `config/score_colors.yaml`.

## [0.9.2] - 2026-09-16

### Added
- **Tabbed family information panel** — Notes and Diagnostics moved into a **General** tab, joined by **Ancestry** and **Polygenic Scores** placeholders. General opens by default, and a half-typed note survives a visit to another tab.
- **`/health` endpoint** — unauthenticated liveness probe reporting the running version from `importlib.metadata`, so a deployment can assert that the release it asked for is the one answering. Left unauthenticated on purpose so a pool monitor can use it instead of a bare TCP connect.

### Changed
- **Pedigree table is much shorter** — row pitch dropped from 73px to 29px and the table from 640px to 260px for an eight-member family, by removing the inter-row flex gap and using a dense checkbox.
- The member table became a shared `render_member_selector` component, so the standalone family page — which carried a near-verbatim copy with the same bugs — is fixed by the same change.

### Fixed
- **Pedigree table alignment** — the grid style was applied to the header row and each member row separately, making every row an independent grid sized to its own content. Six of seven columns drifted by up to 75px. A single grid container now holds every cell.
- **Diagnostics merged across curators** — a variant recorded by two curators appeared twice; it is now one row, with a tooltip listing each curator's own verdict and date.
- **Diagnostics merged across individuals** — a variant reaching the same verdict in several family members is one row listing every barcode in pedigree order. Members that reached *different* verdicts stay on separate rows.
- **Empty wombat files no longer log as failures** — wombat leaves a zero-byte file when a step had nothing to report (a family without two sequenced parents has no de novo mutations) and polars raises `NoDataError` on it, which was being caught by the handler meant for real failures and logging a traceback on every visit. A new `read_tsv_or_none` helper returns `None` for such a file, leaving `FileNotFoundError` to propagate.

## [0.9.1] - 2026-08-25

### Fixed
- **Pinned TanStack table-core to 8.21.3 on the CDN** — the jsDelivr URL was unpinned, so it resolved to whatever npm tagged `latest`. TanStack Table v9.1.2 became `latest` and dropped the `getCoreRowModel` export, so every table threw `TanStack.getCoreRowModel is not a function` at load time and never rendered.

## [0.9.0] - 2026-05-20

### Added
- **Top-level tab disabling** — the Wombat and SVs tabs on the family page are greyed out and unclickable when no data files exist for a family.
- **Sub-tab disabling** — within Wombat, sub-tabs whose DataFrame is empty are disabled rather than showing blank content, distinguishing "step ran but found nothing" from "step was not run".
- **Variant count badges** — enabled sub-tabs show a count, e.g. `config_name (42)`, so the volume is visible without opening the tab.
- **Smart default selection** — the first tab with actual data is auto-selected, skipping disabled ones.
- Lightweight `probe_wombat_data()` / `probe_svs_data()` helpers check for data existence without a full DataFrame load, so tab state can be decided before rendering.

## [0.8.1] - 2026-05-19

### Fixed
- **Deferred config save until the password dialog is closed** — in admin user management, `save_config()` ran before showing the generated password, so the app could reload before the administrator had copied it. The YAML write now happens only when the dialog is dismissed.

## [0.8.0] - 2026-05-19

### Added
- **Live data refresh** — filesystem changes are detected automatically; no restart when cohorts are added, removed or updated on disk.
- **Background polling** — one server-wide task checks all data directories every 30 seconds for new, removed or modified cohort pedigree files, using `asyncio.to_thread()` for the stat calls so the event loop stays responsive.
- **Toast notifications** — connected browsers are told what changed.
- **Manual refresh button** in the header for an immediate check.
- **Atomic reload** — `DataStore` rebuilds its cohort dict in a local variable before swapping, so concurrent page loads always see a consistent state.
- **`poll_interval: <seconds>`** config key to adjust the polling interval (default 30).

## [0.7.9] - 2026-04-08

### Added
- **Help menu in header bar** — small `help_outline` icon button (right side, before the user menu) with three options: Email (mailto to the Teams channel address with "Bug report" subject), Teams channel (opens the genetics-viz channel in a new tab), and Report bug (opens a new GitHub issue in a new tab).

## [0.7.8] - 2026-04-08

### Fixed
- **Family page member table** — rebuilt the member selection table using native NiceGUI CSS-grid layout instead of a static HTML table + JS DOM moves. The previous approach was fragile because Vue/NiceGUI reconciliation would revert the manual moves. Checkboxes and "only" buttons now render reliably inside their cells. Same fix applied to standalone family page.

## [0.7.7] - 2026-04-08

### Fixed
- **Family page member table checkboxes** — fixed timing bug where checkboxes and "only" buttons sometimes rendered below the table instead of inside the Select column. The DOM-move JavaScript now polls for both source elements and target cells with bounded retries.
- **DataTable container race condition** — replaced fragile MutationObserver with a bounded polling loop in `tanstack_table.py`. Fixes intermittent issue where the Wombat/SVs dataframe wouldn't render and required a page reload.

## [0.7.6] - 2026-04-07

### Changed
- **Cohort card phenotype table styling** — shortened phenotype labels (`2 (aff)`, `1 (unaff)`, `-9 (unk)`) with `whitespace-nowrap` to prevent wrapping; wrapped the table in a rounded border with a separator line between the header row and data rows.

## [0.7.5] - 2026-04-07

### Changed
- **Cohort card phenotype breakdown** — replaced the single Affected/Diagnosed columns with a per-phenotype table showing N samples, Pat/Unc counts, and diagnostic yield % for each phenotype category (2=affected, 1=unaffected, -9=unknown). Only categories with samples are displayed.

## [0.7.4] - 2026-04-07

### Changed
- **Cohort card diagnosed count** — now shows two numbers: pathogenic (red) / uncertain-only (amber), where uncertain-only counts samples with at least one uncertain diagnostic but no pathogenic. Percentage still based on pathogenic / affected.

## [0.7.3] - 2026-04-07

### Added
- **Family navigation arrows** — prev/next arrow buttons on the cohort family page header to navigate between families in the current project. Hidden for single-family cohorts; previous hidden on first family, next hidden on last.

## [0.7.2] - 2026-04-07

### Added
- **Family Notes panel** — new panel above Diagnostics on both cohort and standalone family pages for adding free-text notes to families or specific samples. Notes stored in `notes/notes.tsv` with hard delete support. Includes add form (with optional sample selector), delete button, info tooltip, and write protection.

## [0.7.1] - 2026-04-03

### Added
- **Version number in header** — displays version below the app name in the header bar
- **Cohort card statistics** — home page cohort cards now show affected count, pathogenic diagnostic count, and diagnostic yield percentage alongside families and samples
- **Diagnostic column in cohort table** — new Diagnostic column with colored badges (pathogenic/uncertain/benign) and multiselect filter (including NA for undiagnosed) on the cohort detail page

## [0.7.0] - 2026-04-03

### Added
- **Quick Search on home page** — search samples by barcode or families by FID with async O(1) sharded filesystem lookup; results show data availability badges and action buttons
- **Sample visualization dialog** — fullscreen IGV.js viewer with bedgraph (CNV), CRAM (alignments), and VAF tracks for any sample, with locus navigation input
- **Standalone family page** (`/family/{fid}`) — browse family data independently of any cohort/project, with data availability panel, member table, diagnostics, and analysis tabs (Wombat, SVs)
- **Standalone pedigree parser** (`utils/pedigree.py`) — parses per-family pedigree files with extended column name support (FatherBarcode, MotherBarcode, Pheno_*)
- **Data availability checker** (`utils/data_availability.py`) — checks existence of data files for samples and families

### Changed
- `show_sv_dialog()` and `show_variant_dialog()` accept optional `family_members_override` and `sample_parents_override` parameters for standalone pages without cohort context (backward compatible)
- **Sharding detection** — replaced "all children must be single-char" heuristic with try-sharded-first strategy to support hybrid directories with both shard buckets and direct entity folders

## [0.6.9] - 2026-03-24

### Added
- **CRAM split view re-centering** — when ROI is updated (via suggestion click, curated position refresh, or New Start/End buttons), the Read-Level Split View automatically re-centers both panes on the new boundary positions (±1500bp windows)

## [0.6.8] - 2026-03-24

### Fixed
- **IGV.js ROI display** — reverted from v3.8.0 to v2.15.13 (latest 2.x) due to ROI rendering incompatibility in v3. ROI overlays now display correctly again.

## [0.6.7] - 2026-03-24

### Fixed
- **IGV.js v3 ROI display** — ROI regions were not rendering because `loadROI()` became async in v3. Moved ROI loading from `createBrowser` config to explicit `await browser.loadROI()` calls after browser creation. Also wrapped dynamic `_update_roi()` in an async IIFE.

## [0.6.6] - 2026-03-24

### Added
- **SV suggestion inheritance preselection** — clicking a coordinate suggestion from a parent now auto-selects "paternal"/"maternal" in the inheritance dropdown
- **Dual overlap percentages** — SV suggestions now show both "ours" (overlap as % of current SV) and "theirs" (overlap as % of suggested SV) for at-a-glance size comparison

### Changed
- **IGV.js upgraded from v2.15.11 to v3.8.0** across all 6 page files (7 script tags)

## [0.6.5] - 2026-03-23

### Fixed
- **SV ideogram colors in stats dialog** — SVs from to_validate files with non-standard `call` column values (e.g. "primary") now correctly show GAIN/LOSS colors on the ideogram. Uses shared `infer_sv_type()` for consistent SV type detection across all code paths.

## [0.6.4] - 2026-03-23

### Added
- **SV coordinate suggestions** — panel between SV Details and CNV Coverage View suggesting curated coordinates from overlapping validated SVs; prioritizes parents, then family, then cohort; click to auto-fill curated position fields and update ROI

## [0.6.3] - 2026-03-23

### Fixed
- **SV validation display for GAIN variants** — validations on "gain" type SVs now display correctly in the validation file table. Root cause: inconsistent SV type inference between save (sv_dialog.py, checked only `call` column) and lookup (file.py, checked `wisecondorX` first). Extracted shared `infer_sv_type()` utility in `utils/wisecondorx.py` used by all callers.

## [0.6.2] - 2026-03-16

### Added
- **VAF View panel** in SV dialog — displays VAF bedgraph tracks (`*.vaf.bedgraph.gz`) as a collapsible panel between CNV Coverage View and Read-Level Split View, rendered as scatter points with fixed 0–1 Y-axis scale

## [0.6.1] - 2026-03-16

### Added
- **Sharded directory support** — two-level sharding for `samples/` and `families/` directories (`utils/sharding.py`), with auto-detection and backward compatibility for flat layouts

### Changed
- All sample/family path constructions now use `get_sample_path()`/`get_family_path()` and `get_sample_url()`/`get_family_url()` from the sharding module

## [0.6.0] - 2026-03-09

### Added
- **Authentication & authorization** — YAML-configured user accounts with SHA-512 password hashing and role-based access control (reader, curator, administrator)
- **Login page** — username/password login with session persistence
- **Profile page** — view current role and change password
- **Admin: user management** — add, remove, change role, and reset password from the web interface
- **Admin: data directory management** — add, remove, and set default data directory from the web interface
- **Multi-data-directory support** — per-user data directory selection via header dropdown; YAML config lists multiple directories with descriptions and default flag
- **YAML config file** — single config file replaces CLI data_dir argument; holds data directories, user list, and auto-generated storage secret
- **Write protection** — save operations (validations, diagnostics) gated by `can_write()` at both UI and backend level
- **Config model** (`config_model.py`) — dataclasses for config loading/saving with file locking and password helpers

### Changed
- **CLI** — accepts `config_file` (path to YAML) instead of `data_dir`
- **App init** — loads config, initializes multi-store registry, registers per-directory static files, sets storage secret from config
- **Header** — data directory dropdown replaces reload button; user menu with profile/logout added
- **Static file URLs** — migrated from hardcoded `/data/` to `get_static_prefix()` for per-directory routing
- **All page handlers** — auth guard added (`check_auth()` redirect at top of every page)
- **Validation/diagnostic saves** — username read from session instead of OS user; `can_write()` guards added

## [0.5.1] - 2026-02-26

Entry written afterwards, from the release commit (9eb8651).

### Added
- **Diagnostics**, beside validations. A curator records a verdict (pathogenic, uncertain, benign) with a comment for a variant and sample, from the SNV and SV tables, Search and the validation file page. Records are appended to `diagnostics/snvs.tsv` and `diagnostics/svs.tsv`, can be ignored, and several curators' verdicts that disagree read as conflicting.
- **Diagnostic column and badges** (P, ?, B, !) in the Wombat and SVs tabs, Search and the validation file page, colours in `config/diagnostic_badges.yaml`.
- **Diagnostic menu** in the header: **See All** (`/diagnostic/all`), every diagnostic of the data directory, and **Statistics** (`/diagnostic/statistics`).
- **Diagnostics panel** on the family page, listing the family's findings.
- **Cytobands for SVs**: an SV's range is shown with its cytoband range (`get_cytoband_range`).

## [0.5.0] - 2026-02-24

### Added
- **Exclude samples filter** — search Individuals panel: enter sample IDs (space/comma/blur) as deletable chips to exclude from results
- **SV support in statistics dialog** — SV deduplication, gain/loss classification in consequence chart, SV checkbox filter, variant type breakdown in subtitle
- **SV validation file support** — auto-detects SV format in validation files, loads `svs.tsv`, opens SV dialog instead of IGV
- **SV type inference** — extracts SV type from wisecondorX call, generic call, type column, or ratio sign
- **WisecondorX tooltips** — CNV call cells show ratio/zscore on hover in search results
- **Numeric column formatting** — integer columns display with thin-space (U+202F) thousands separator and proper Unicode minus sign
- **Column type config** — `type: int/float` in `column_names.yaml` auto-infers numerical sorting and number cell rendering

### Changed
- Sex and Phenotype dropdowns now on same row in search Individuals panel
- Validation file table preserves sorting and pagination across refreshes
- Statistics dialog subtitle shows variant type breakdown (SNVs, Indels, SVs)

### Fixed
- `KeyError: 'error'` on ratio Min/Max input fields — `props(remove="error")` was deleting the key from internal props dict

## [0.4.1] - 2026-02-18

### Added
- **Inheritance inference** — variant dialog auto-infers inheritance mode from VCF genotypes
- **Search TSV export** — download search results as TSV or save as validation file
- **Validation file stats** — stats dialog (chromosome distribution, consequence/status charts, ideogram) now available on validation file pages
- **Validation file badges** — gene, consequence, ClinVar, and score badges in validation file tables
- **Validation file column selector** — column visibility dialog with presets for validation pages
- **CRAM version check script** — `utils/check_cram_version.sh` checks IGV.js compatibility via magic bytes
- **FID column** added to all view presets

### Refactored
- Extracted `utils/locus.py` — centralized locus query parsing and filtering (from search.py)
- Extracted `utils/genesets.py` — shared geneset loading (was duplicated in 3 places)
- Extracted `utils/wisecondorx.py` — WisecondorX parsing, CNV classification, and color utilities (from svs_tab.py)
- Extracted `components/search_stats.py` — reusable stats dialog (from search.py)

### Changed
- Validation all/statistics pages now async with offloaded I/O

## [0.4.0] - 2026-02-17

Entry written afterwards, from the release commit (e3c9073).

### Added
- **SV validation in Search**: WisecondorX results carry their validation badges, and a curated position replaces the call's coordinates (green, with the original in the tooltip).
- **SV length** (`svlen`) column for SVs in Search and the SVs tab.
- **Refresh button** for the region of interest in the SV validation dialog.
- **Search filters per source**: Impacts, Validation and |ratio| for WisecondorX (absolute value, comma or dot), Validation for Wombat. The SV View preset is chosen for a WisecondorX-only search, the Mix View for a mixed one.
- **Move a file to validate to the trash**, with a confirmation, from its validation page (`to_validate/trash/`).

### Fixed
- WisecondorX validations were looked up under another key than they were saved with: the type (dup/del) is now inferred from the call classification on both sides.

## [0.3.0] - 2026-02-16

### Added
- **TanStack Table** - New high-performance DataTable component replacing NiceGUI ag-grid, with virtual scrolling, column sorting, and custom cell renderers
- **Cohort-wide Search** - Tabbed search parameters panel with Variants and Individuals tabs
  - Individual filters: sex, phenotype, and "only samples with both parents"
  - Filters use pedigree data from the Cohort object (no duplicate parsing)
- **Variant Statistics dialog** - Stats button on search results showing:
  - Stacked bar chart of variants per chromosome by validation status
  - Consequence distribution pie chart (highest priority per variant)
  - Validation status distribution pie chart
  - Interactive SVG ideogram with cytoband rendering and variant positions
  - SNV/Indel type filter checkboxes with live refresh
- **ClinVar `Likely_risk_allele`** term added to clinvar_colors.yaml
- **Column names config** (`column_names.yaml`) for display labels, groups, sorting, width, and drop flags
- **View presets** for quick column visibility switching
- **Gene scoring** utilities and score color coding
- **Stats panel** component for carrier frequency box/bar plots
- **CLAUDE.md** project-level instructions for Claude Code

### Changed
- **Pedigree parsing** now handles `-9` as missing/unknown (in addition to `0` and empty)
- **Pedigree header detection** strips leading `#` (supports `#FID` headers)
- **Search panel** uses dense Quasar props for a more compact layout
- Pedigree data loaded from the already-parsed `Cohort` object via `DataStore` instead of re-reading the file

### Refactored
- Extracted `utils/vep.py` - consolidated VEP consequence utilities from 3 files
- Extracted `utils/clinvar.py` - consolidated ClinVar utilities from 2 files
- Extracted `utils/view_presets.py` - view preset logic from wombat_tab
- Extracted `utils/cytobands.py` - cytoband/ideogram constants shared between wombat_tab and search
- Fixed `header.py` coupling - no longer imports from page components

### Fixed
- **TanStack table memory leak** - replaced global `_injected_pages` set with per-client attribute
- **MutationObserver timeout** - 30-second timeout prevents indefinite observation
- `Sample.is_founder` now correctly handles `-9` parent IDs

### Removed
- Dead code: `variant.py` (unused variant page)
- Dead code: `waves_backup.py` (obsolete backup)

## [0.2.0] - 2026-01-20

### Changed
- **Breaking Change**: New validation TSV format with `Comment` and `Ignore` columns
  - Use migration script: `utils/snvs_validations_migration_0.1.1_to_0.2.0.sh`
- Validation form now defaults to "present" status
- Validation/all page aggregates by Variant/Sample with unique user lists
- "in phase MNV" normalized to "present" for conflict detection but displayed distinctly

### Added
- Enhanced inheritance options: "not maternal", "not paternal", "homozygous"
- New validation status: "in phase MNV" for multi-nucleotide variants
- Comment field for free-text notes on validations
- Ignore functionality to exclude specific validations from statistics and conflict detection
- Interactive validation guide accessible via info button in dialog
- Validation history shows ignore toggle for each entry
- Ignored validations displayed with reduced opacity
- Statistics page excludes ignored validations and shows separate ignored count

### Fixed
- Fixed context issues when toggling ignore status from within dialog
- Fixed table refresh after validation changes

## [0.1.1] - 2026-01-19

Tagged on 2026-01-19; this entry used to be dated 2026-01-15, before the first commit.

### Added
- Initial stable release
- Core validation functionality
- IGV.js integration
- WAVES validation support
- Multi-cohort management
- Family structure visualization
- DNM and WOMBAT analysis tables
- Variant validation tracking with inheritance patterns

## [0.1.0] - 2026-01-18

Entry written afterwards. The first commit and tag: the application listed under 0.1.1, which only bumped the version.
