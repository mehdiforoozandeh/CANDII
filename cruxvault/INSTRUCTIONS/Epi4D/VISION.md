---
title: Epi4D vision
kind: vision
created: 2026-12-16
status: PI rulings 1 to 10 of 2026-12-16 are in force; no build plan yet
decisions: "[[DECISIONS]]"
request: "[[zero]]"
earlier_record: "[[BigDataSet-Dec01/SPEC]]"
---

# Epi4D vision

This file fixes the direction of the Epi4D dataset. The rulings are logged in `DECISIONS.md` in this folder. Sources are cited by short name (R1 to R5, A1 to A3, B1, B2, Max 28, SPEC, DESIGN, BACKGROUND). Section 16 gives each path.

## 1. The claim and the units

Epi4D is a corpus of genome-wide count tracks with 4 axes: cell type, assay, genomic position, and measurement. It is the training and test corpus for the large CANDI model and its competitors.

The claim (PI): a model trained on all data that existed at a date imputes the data that came after that date. The split is therefore by time, and the test is prospective, i.e. the model never sees data from after the cutoff.

| term | meaning |
|---|---|
| measurement | one genome-wide track: one experiment of one assay in one cell type, with its covariates (SPEC, section 1) |
| cell type | all biosamples with the same normalized name |
| cell state | a cell type under one condition in one study. In ENCODE and EpiATLAS it is the cell type. In ChIP-Atlas it is a (cell-type name, study, condition) triple that Max parsed from free text (Max 28, section 6) |
| size | cell types / assay types / measurements. Assay counts exclude the control; measurement counts include it |
| job-hour | one wall hour of a 4-CPU job |

## 2. Two versions (ruling 1)

- **Version 1, built now.** The core panel and the core experiments.
- **Version 2, later.** More transcription factors and histone marks, including assays with low cell-type coverage. ChIP-Atlas holds 802 targets with more than 5 experiments, 33,906 experiments in all (Max 28, section 6c).

## 3. Version 1 panel (ruling 2)

The panel is 15 assays plus the ChIP input control. All 16 stay.

Six assays have no usable ENCODE or EpiATLAS data after the cutoff. H3K79me2, H2AFZ and POLR2A have none. H3K4me2, H3K9ac and H4K20me1 have later data in one cell line only (BLaER1, one 2022 ENCODE deposit). Each of the six is tested only if ChIP-Atlas supplies later tracks. Otherwise it is reported as train-only.

The table counts measurements for ENCODE + EpiATLAS, capped at 3 per cell type x assay (R3, tables "A" of the capped set), and ChIP-Atlas bulk data of other labs from 2020 on (R3, tables "D"). The ChIP-Atlas count per assay inside the scope of section 4 was not measured.

| assay | train | validation | test | ChIP-Atlas experiments, 2020+ | ChIP-Atlas states (2+ marks), 2020+ |
|---|---|---|---|---|---|
| DNase-seq | 215 | 92 | 91 | 31 | 0 |
| ATAC-seq | 47 | 45 | 66 | 15,772 | 257 |
| H3K4me1 | 393 | 35 | 106 | 1,212 | 687 |
| H3K4me3 | 465 | 33 | 106 | 2,939 | 1,361 |
| H3K27ac | 373 | 36 | 109 | 6,225 | 1,759 |
| H3K27me3 | 394 | 31 | 111 | 2,022 | 922 |
| H3K36me3 | 423 | 35 | 102 | 428 | 195 |
| H3K9me3 | 391 | 27 | 105 | 1,031 | 415 |
| CTCF | 187 | 14 | 60 | 796 | 219 |
| H3K4me2 | 51 | 0 | 3 | 389 | 165 |
| H3K9ac | 98 | 0 | 3 | 346 | 145 |
| H4K20me1 | 42 | 0 | 3 | 26 | 3 |
| H3K79me2 | 49 | 0 | 0 | 113 | 49 |
| H2AFZ | 51 | 0 | 0 | 48 | 13 |
| POLR2A | 99 | 0 | 0 | 2,134 | 152 |
| control | 495 | 25 | 129 | 8,954 | not counted |

## 4. Sources and inclusion rule (rulings 5 and 6)

- **Sources.** ENCODE and public EpiATLAS through released BAMs, and ChIP-Atlas through its bigWig files.
- **Inclusion rule.** A cell state enters if it has 3 or more panel assays, in every source. ChIP-Atlas single-cell libraries are out.
- **Cap.** At most 3 measurements are kept per cell type x assay. The cap is applied inside each time band (agent decision).

## 5. The split (rulings 3 and 4)

| split | window |
|---|---|
| train | before 2018-07-12 |
| validation | 2018-07-12 to 2020-01-01 |
| test | from 2020-01-01 |

2018-07-12 is also the release date of the newest ChIP-seq or DNase-seq experiment in the training targets of Enformer, Borzoi and Flashzoi (R2, section 2b).

**Cell types on both sides.** A cell type with tracks on both sides of a boundary is split by track date. At 2018-07-12, 103 cell types of the capped set are on both sides, and they hold 767 of the 1,367 later measurements (R3, capped table "B").

**Three reporting strata.** Every result is reported for (1) tracks in new cell types, (2) new assays in known cell types, and (3) repeats of a (cell type, assay) pair that training holds. "Known" means present in train.

**Sizes.** ENCODE + EpiATLAS rows are from R3, tables "E"; the stratum rows are from the check script of section 16. ChIP-Atlas rows are from R3, last table "D", with ENCODE and Roadmap studies removed and each state dated by its first experiment.

| | train | validation | test |
|---|---|---|---|
| pool before the cap (12,140; 11,796 dated) | 283 / 15 / 8,232 | 96 / 9 / 862 | 110 / 12 / 2,702 |
| capped set (5,421; 5,140 dated) | 283 / 15 / 3,773 | 88 / 9 / 373 | 106 / 12 / 994 |
| capped, non-control tracks | -- | 348 | 865 |
| ... in new cell types | -- | 61 (16 cell types) | 455 (40 cell types) |
| ... new assay in a known cell type | -- | 78 | 194 |
| ... repeat of a training pair | -- | 209 | 216 |
| ChIP-Atlas cell states with 3+ panel assays (48 more undated) | 627 | 257 | 1,082 |
| ChIP-Atlas experiments in those states, controls not counted | 3,352 | 1,227 | 5,829 |

The capped set was capped over all dates. Its sizes with the cap inside each band were not measured; they lie between the first two rows. The split by track date will move some ChIP-Atlas experiments to a later band. The ChIP-Atlas state names are not harmonized with our cell types: 95 of our 330 cell types match a ChIP-Atlas name exactly (Max 28, section 2). The size of version 1 after the join is open.

**Undated experiments** stay out of validation and test (agent decision). 344 experiments of the pool have no date (R3).

**Similarity groups**, i.e. sets of related cell types from the cell and tissue ontologies, stop being the split unit. They stay as reporting strata and as training sampling weights (agent decision). 102 of the 106 groups had data by the end of 2016, so a time split by group gives a test set of 4 groups and 69 measurements (Max 28, section 4).

## 6. Count space (ruling 8)

Epi4D fixes one model space: the fragment-extended pileup of the ENCODE convention. Each read is extended from its 5' start by the fragment length. The bin value is the number of extended reads that cover the bin center, base 25i + 12. For ATAC-seq and DNase-seq, a 150 bp window centered on the cut replaces the read. The ruling of 2026-12-01 (SPEC, section 4) stands.

The table gives the four candidate spaces (B2, sections 1 to 3). L is the read length, d the fragment length, N the read count.

| space | value of a 25 bp bin | the PI's phrase | ENCODE, EpiATLAS | ChIP-Atlas, from the bigWig | confound inside the counts | route to the MACS2 p-value |
|---|---|---|---|---|---|---|
| read-overlap count | reads that touch the bin | "read count overlap", bin form | exact | approximate | read length: mass N(L+24)/25 | rescale, then approximate: Pearson 0.831, or 0.921 with a box spread |
| unextended coverage | reads that cover the bin center | "read count overlap", per-base form; the ChIP-Atlas native space | exact | exact | read length: mass N L/25, a 4.2x range from 36 to 150 bp; narrow peaks split in two lobes | approximate, same class |
| read-start count | 5' ends in the bin, per strand | "read start count" | exact | not attainable; the strand is lost | none from L or d | exact for observed data; a prediction needs a variance model |
| **fragment-extended pileup (chosen)** | extended reads that cover the bin center | "read start count extended by frag len"; for single-end reads also "read count overlap extended by frag len" | exact: 0 of 123,530,780 bins differ from MACS2 | approximate, by the recipe below | fragment length: mass N d/25; each paired-end fragment counts twice | direct: the count is the MACS2 pileup |

Reason (B2, section 4): the model output is already the MACS2 pileup, so every p-value comparison with other methods is direct, and the approximation stays in one flagged source.

- **ENCODE and EpiATLAS** are counted exactly from reads. The same scan also stores stranded read starts and unextended coverage.
- **ChIP-Atlas.** A bigWig is de-normalized to integer coverage: coverage x N / 1e6, where N = 1e6 / the smallest nonzero value. The **symmetric-extension recipe** then converts it: recover the read positions by differencing the coverage along the genome, place a box of a fixed per-assay fragment length on each read center, and sample at the bin center. The fragment length will come from the ENCODE distribution of the assay (agent decision; the ENCODE medians are 150 to 179 bp, B2). Every ChIP-Atlas track carries a pipeline covariate.

**Known limit** (B2, section 2: one simulation with single-end 50 bp reads and 200 bp fragments; no real data). The recipe keeps the mass and the background distribution. It blurs narrow peaks by about 3 bins: the summit ratio was 0.80 and the normalized error 0.27, against a replicate floor of 0.006. For peaks 2.4 kb wide the error was 0.017, against a floor of 0.033. The recipe check therefore reports the narrow assays (CTCF, POLR2A, H3K4me3) separately. A failure there reopens this ruling for those assays. The cut-centered window was not simulated.

## 7. ChIP-Atlas (rulings 5, 6 and 9)

**What it serves.** One bigWig, peak files and metadata per experiment. It serves no BAM, no p-value track and no count file. The bigWig is reads-per-million coverage of full reads at base resolution, from Bowtie2 with no MAPQ filter, `samtools rmdup` and no fragment extension (R1, sections 1 and 2).

**Ruling 5.** ChIP-Atlas bigWigs enter train, validation and test, on condition of the recipe check. ENCODE and Roadmap deposits in ChIP-Atlas are not counted twice. They are the calibration set: 9,980 linked experiments hold the same reads in both processings (R1, section 4).

**The recipe check (ruling 9; B2, section 4).** Three tracks are compared per experiment.

| | track | comparison |
|---|---|---|
| 1 | built from FASTQ by our convention, with pseudoreplicate halves, i.e. two random halves of the reads | the reference |
| 2 | our BAM passed through ChIP-Atlas-style coverage, then the recipe | 2 against 1 isolates the count-space loss |
| 3 | the real ChIP-Atlas bigWig, then the recipe | 3 against 2 isolates the pipeline |

| design item | value |
|---|---|
| 5 experiments | single-end 36 bp broad mark; single-end 50 bp H3K4me3; single-end 75 bp H3K27ac; paired-end histone mark; paired-end ATAC-seq |
| 2 experiments only | the H3K4me3 and the ATAC-seq |
| wide check, no FASTQ | the linked experiments; they also supply CTCF and POLR2A (agent decision) |
| strata | peak bins; flank bins within 1 kb of a peak; background; low-mappability bins; read layout; read length |

The pass rule is **proposed, to be frozen before any result is seen.** All rows must hold for track 2 against track 1, and for track 3 against track 1 outside low-mappability bins.

| metric | threshold |
|---|---|
| nonzero bases where coverage x N / 1e6 is within 0.01 of an integer | 0.999 or more |
| reads with a span other than the modal span | 5% or less |
| bases where rebuilt coverage equals the input | 99% or more |
| mass ratio, recipe over reference, per stratum | 0.95 to 1.05 |
| normalized error in peak bins | at most 2x the half-against-half floor |
| median summit ratio | 0.85 to 1.15 |
| background variance over mean | within 10% of the reference |
| MACS2 p-value: Pearson, and peak overlap F1 at -log10 p of 2 or more | 0.95 or more, 0.85 or more |

**Archive risk.** ChIP-Atlas is reprocessing all experiments with a new pipeline and plans to archive the current files after a dual-serving window of about 6 months (R1, section 2). Every bigWig in scope must be mirrored now.

## 8. The processing shift between train and test

Capped set, ENCODE + EpiATLAS (R3, capped table "C"; the validation column is from the check script):

| | train | validation | test |
|---|---|---|---|
| paired-end | 18.8% | 63.8% | 74.5% |
| read length 36 bp or less | 40.9% | 0.5% | 0.3% |
| median depth, million reads | 38.7 | 105.2 | 81.8 |
| ENCODE / EpiATLAS measurements | 2,472 / 1,301 | 333 / 40 | 972 / 22 |

The shift is the point of the benchmark, and it is a risk. In the ENCODE Imputation Challenge, the same kind of shift let the per-assay average beat 21 of 23 entrants (Max 28, section 4). Every headline number is therefore reported with the per-assay average baseline and per stratum. ChIP-Atlas will change the mix: its median depth is flat at 32 to 39 million reads, and its paired-end share rose from about 25% in 2015 to 73% in 2024 (Max 28, section 6b).

**Correction.** The earlier "run type" effect sizes are duplicate-removal effects for histone marks. Single-end duplicate removal keys on strand and 5' position, so it saturates in dense peaks. Paired-end removal keys on both mate positions. On 6 histone tracks, paired-end data with its own rule equaled single-end data with removal off within 0.04 log2 of peak height. Switching the single-end rule off moved H3K4me3 by 1.33 log2. For the one DNase-seq track, 0.70 log2 is unassigned. No ATAC-seq track has the arms (B1, sections 0 to 2).

## 9. Augmentation (ruling 10): rules first, views on proof

A **view** is an extra measurement made from the same reads with one covariate changed. A **fixed rule** is a formula in the architecture or in the counting convention.

| covariate | shift, train to test | handling in version 1 | evidence and limit (A3, sections 1 and 2) |
|---|---|---|---|
| depth | median 38.7 to 81.8 million reads | fixed rule, built: an offset on the input and on the predicted mean | the model followed a depth change on 16 of 16 targets; thinning cannot make deeper libraries |
| duplicate removal by the single-end rule | paired-end 18.8% to 74.5% | histone marks: fixed rule, the collision formula, kept fraction (1 - e^-rho) / rho, with rho the read density at removal. DNase-seq and ATAC-seq: decided by the 2 x 2 experiment | the formula gave 98% of the H3K4me3 effect from true counts; inside the small model it gave 51% for H3K4me3 and 0% for DNase-seq; it needs a PCR duplication factor per library |
| read length | 36 bp or less: 40.9% to 0.3% | fixed rule: the counting convention, plus a mappability input | a crop left coverage per read unchanged (ratio 0.997 to 1.007); the mappability input is untested in the model |
| MAPQ filter, extension, aligner | none inside ENCODE and EpiATLAS; all of ChIP-Atlas | the recipe, the pipeline covariate, and the natural pairs | no formula exists for the MAPQ filter |
| library strength | not measured | none | a 2.5-fold spread inside an assay; no recorded covariate predicts it |
| lab, platform | new labs map to "unknown" | recorded only | no data can teach an unseen lab |

**Covariates to record**, beside run type: the duplicate-removal rule (single-end position, paired-end fragment, `samtools rmdup`, off) and the read count before removal (B1, section 5).

**Views and their cost** (A3, section 3; the counts are for the 5,392 measurements of the 2026-12-04 build list). [m] is measured, [d] derived, [a] assumed.

| view | status in version 1 | applies to | job-hours each | total job-hours | extra download |
|---|---|---|---|---|---|
| pseudoreplicate halves | built on every ENCODE and EpiATLAS measurement | 5,392 | 0.075 [m] | 404 [d] | 0 |
| depth thinning to 50%, 25%, 10% | built on every one | 5,392 | 0.052 for all three [m] | 280 [d] | 0 |
| control mixing 25%, 50% | built, ChIP-seq only | 4,097 [m] | 0.07 [m, 16 units] | 287 [d] | 0 |
| ChIP-Atlas and ENCODE natural pairs | built, as pipeline counterfactuals | up to 9,980; in scope not measured | under 0.1 core-hour [m, one file] | under 250 [d] | 1.2 TB [d] |
| paired-end to single-end | DNase-seq and ATAC-seq only, and only on proof | 1,787 over all assays [m]; the accessibility subset not measured | 0.84 per replicate [m, 2 replicates] | 1,501 over all assays [d] | at least 7.7 TB [d] |
| crop to 36 bp, 50 bp | not built | 6,660 builds [m] | not measured | bound 6,660 [a] | 0 |
| no duplicate removal | not built | 1,041 [m] | 0.912 [m] | 949 [d] | unfiltered BAMs |
| MAPQ 0 | not built | 539 [m] | 1.108 [m] | 597 [d] | unfiltered BAMs |
| sum of the four built rows | | | | under 404 + 280 + 287 + 250 = 1,221 [d] | 1.2 TB [d] |

**Training rule.** A view and its source come from disjoint halves of the reads. Views that share reads made the model copy its input. With the two alignment-level views at 48% of the training rows and about 96% shared reads, the gap-closed score, a measure of covariate correction, fell from 0.377 to 0.018 (A3, section 0).

**The 2 x 2 experiment runs first** (B1, section 4). Its pass rule is proposed, to be frozen by the PI before any result is seen.

| item | value |
|---|---|
| cells | run type (single-end view, paired-end) x duplicate removal (on, off) |
| exist | three cells, on the 7 tracks of the earlier counterfactual study |
| new | "paired-end, removal off": one FASTQ re-run each for H3K4me3, H3K27ac and DNase-seq; two filter passes for one ATAC-seq experiment |
| cost | 3 x 13.4 = 40 hours of leader wall time, plus 1.7 job-hours |
| measure R | log2 ratio of top-1% peak height, paired-end off over single-end off |
| verdict "duplicate removal" | absolute R of 0.10 or less, and the correlation of the two arms not below the half-against-half correlation |
| verdict "run type" | absolute R of 0.25 or more, or the correlation below that floor by more than its seed spread |
| otherwise | add tracks |

The paired-end to single-end view is built for DNase-seq and ATAC-seq only on a "run type" verdict. A "duplicate removal" verdict for DNase-seq leaves that assay with a formula that failed for it (0% in the table above).

**Two evidence gaps.**
1. No experiment has tested whether the weight of a view matters or only its presence. The PI's supervisor asked this. The evidence points both ways: a synthetic-data share sweep was flat from 0.10 to 0.39, and the copy harm grew with the share (0.377, 0.272, 0.018 at 0%, 27%, 48%). The cheapest test changes one sampling share on existing data: 3 shares x 3 seeds = 9 small-model trainings (A3, section 4). Open.
2. Library strength, i.e. how far the peaks of a library rise above its background, is the dominant unpredictable factor. Views cannot teach it, because no recorded covariate carries it at test time.

## 10. Costs

| item | cost | source |
|---|---|---|
| ENCODE + EpiATLAS, view list of 2026-12-04 | 1.49 to 1.56 job-hours per measurement; 8,080 to 8,450 job-hours for 5,420 measurements; download 30.13 TB | R4, section 2 |
| the same under ruling 10 | 1.49 - 0.179 (no duplicate removal, MAPQ 0) - 0.271 (paired-end to single-end, until proof) = 1.04 job-hours per measurement; about 5,640 job-hours [d]. Download: not recomputed | R4, section 2 |
| ChIP-Atlas bigWig | about 120 MB per experiment; under 0.1 core-hour to read. Recipe cost at scale: not measured | R1, section 4 |
| full ENCODE pipeline from FASTQ | median 13.4 hours, maximum 30.6 hours, of pipeline-leader wall time per experiment; about 22 GB of FASTQ | `cruxvault/tasks/t111_re_run_the_48_eic_blind_tracks_pair.md`, lines 56 to 57 |

The 13.4 hour median was measured on the 50 leader jobs of the single-end reprocessing campaign. The 42 in R1 is the count of later runs that were planned with that figure (`cruxvault/tasks/t112_build_the_counterfactual_arms_for_t.md`, lines 65 to 68). The figure is wall time. Max 28 multiplies 17,735 x 13.4 and calls the product, about 240,000, "core-hours" in error (R1, section 4).

Three counts name nearly the same set: 5,421 is the capped scope, 5,392 is the build list after 29 measurements were set aside, and 5,420 is the basis of the 2026-12-04 budget (R4, sections 2 and 5).

Open: (1) the core-hours of a FASTQ run; (2) the cost of each competitor on the full corpus.

## 11. What the dates mean

ENCODE dates are submission dates. All other dates are public-release dates, which lag production by months to more than a year (R3; Max 28, section 3). The dates order data by year and not by month. 15,014 ChIP-Atlas panel experiments have no GEO date (R3). ENCODE ends on 2022-11-23 and EpiATLAS on 2020-09-01, so the test set is almost all ENCODE until ChIP-Atlas joins.

## 12. Leak checks

| model | status | source |
|---|---|---|
| sequence encoder of the settled design (Nucleotide Transformer v2) | trained on genomes and no tracks; no leak. Flashzoi is an ablation arm only | R2, section 1 |
| Borzoi family (Enformer, Borzoi, Flashzoi) | checked by ENCODE accession join, with the date as the fallback (agent decision). The 2018-07-12 date holds for ChIP-seq and DNase-seq only. 159 GEO ChIP, 10 GEO ATAC and 222 single-nucleus ATAC targets have no ENCODE accession; their overlap with ChIP-Atlas will be computed in the redraw | R2 |
| AlphaGenome | open. No date cutoff is documented, and its track lists were not obtained. Until the lists are joined, a comparison on the test set is not prospective | R2, section 4 |

## 13. What this file supersedes, and what stays

| in `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/` | status |
|---|---|
| the similarity-group split with its two test sets, and the balance rule (SPEC, section 6; old DECISIONS rows 13 to 15 and A1) | superseded by rulings 3 and 4 |
| the view list of 2026-12-04 (old DECISIONS rows 3 to 5; SPEC, section 3) | superseded by ruling 10 |
| "ChIP-Atlas: none in this build" (old DECISIONS row 9); the rule that processed signal does not qualify (SPEC, section 2) | superseded by ruling 5, for ChIP-Atlas bigWigs only |
| `BACKGROUND.md` line 54, "ChIP-Atlas holds p-values only" | wrong (R1, section 1) |
| the count convention (SPEC, section 4); released BAMs as the base for ENCODE and EpiATLAS; the cap of 3; the scope rule of 3 or more panel assays; the view constraints (old DECISIONS row 6); the reproducibility design (DESIGN, sections 2 and 3) | unchanged |

## 14. Next steps, in order

1. Mirror the ChIP-Atlas bigWigs in scope.
2. Run the recipe check on 2 to 5 experiments, with the pass rule frozen first.
3. Run the 2 x 2 run-type experiment, with the pass rule frozen first.
4. Join the dates into our catalogue, and harmonize the ChIP-Atlas cell-state names with our cell types.
5. Redraw the split by date, with the cap inside each band, and run both leak joins.
6. Build.

## 15. The PI's questions (`zero.md`)

| question | answer | section |
|---|---|---|
| How many assay types? | 15 plus control. 9 are testable from ENCODE and EpiATLAS alone. | 3 |
| What cutoff? | Train before 2018-07-12; validation to 2020-01-01; test after. | 5 |
| ATAC-seq on both sides? | Yes: 47 train, 45 validation, 66 test measurements. | 3 |
| H4K20me1: leave it out? | It stays. It is train-only unless ChIP-Atlas supplies later tracks. | 3 |
| Cell states that cross the cutoff? | Split by track date, with three reporting strata. | 5 |
| How big are train, validation and test? | 283 / 15 / 3,773, 88 / 9 / 373, 106 / 12 / 994 before ChIP-Atlas. Sizes after the ChIP-Atlas join: open. | 5 |
| Do we augment, and how much? | Rules first, views on proof: 3 fixed rules, 3 views on every ENCODE and EpiATLAS measurement, and the natural pairs. | 9 |
| Does the weight of a view matter, or only its presence? | Open. No experiment has tested it; 9 small trainings would. | 9 |
| Does ChIP-Atlas have p-values or counts? | Neither. It has reads-per-million coverage, which de-normalizes to integer coverage. | 6, 7 |
| Cost of measurements and augmentations? | About 1.04 job-hours per measurement under ruling 10; views in section 9. FASTQ core-hours and competitor cost: open. | 9, 10 |
| A test set the sequence encoder did not see? | The settled encoder saw no tracks. The Borzoi family is checked by accession join. AlphaGenome track lists: open. | 12 |
| Final assay list, two iterations? | Version 1 is the core panel. Version 2 adds low-coverage targets later. | 2, 3 |
| A chronological train, validation, test split? | Yes, with no exception so far. | 5 |
| ChIP-Atlas format and compatibility? | bigWig everywhere, converted to the fragment-extended pileup by the recipe, on condition of the recipe check. | 6, 7 |

## 16. Evidence

The reports and scripts are in `cruxvault/INSTRUCTIONS/Epi4D/evidence/`. They were copied there from the session of 2026-12-16.

| short name | file | holds |
|---|---|---|
| R1 | `evidence/R1_chipatlas.md` | ChIP-Atlas format, pipeline, links to ENCODE, archive plan |
| R2 | `evidence/R2_seq_encoder.md` | training targets of the sequence models |
| R3 | `evidence/R3_time_split.md` | every split count, the processing shift, the dates |
| R4 | `evidence/R4_costs.md` | pilot view costs, the build budget, storage and download rates (sections 2 and 6), the view-emulation gates that never ran (section 4) |
| R5 | `evidence/R5_panel_split_aug.md` | panel counts, the superseded split, earlier view results |
| A1, A2 | `evidence/A1_covariates_repo.md`, `evidence/A2_covariates_max.md` | sources for the covariate evidence, ours and Max's |
| A3 | `evidence/A3_covariate_value_ttc.md` | covariate value, handling class, view costs, the packages not chosen (section 4) |
| B1 | `evidence/B1_runtype_vs_dedup.md` | run type against duplicate removal; the arms and file names (section 1.1); the 2 x 2 design and the Nibi cache risk for its re-runs (section 4) |
| B2 | `evidence/B2_count_space.md`; simulation in `evidence/scripts/count_space_sim.py` | count-space definitions; the recipe, its decoder for reads of another span and its failure cases (section 2); the recipe-check design |
| check script | `evidence/scripts/vision_check.py` | recomputed the size table of section 5 and the validation column of section 8 from Max's `output/dates/measurement_dates.tsv` |
| Max 28 | `report.md` of sprint `28_2026-12-09_epi4d_split`, repo `mlibbrecht/01_2026-10-19_research`, `projects/03_2026-10-20_epi_imputation/sprints/` | the time-split proposal and the ChIP-Atlas survey |
| SPEC, DESIGN, BACKGROUND, old DECISIONS | `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/` | the record of 2026-12-01 to 2026-12-04 |
