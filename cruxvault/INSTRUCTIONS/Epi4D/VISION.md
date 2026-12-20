---
title: Epi4D vision
kind: vision
created: 2026-12-16
status: final, approved by Max Libbrecht on the condition of ruling 22; PI rulings 1 to 16 of 2026-12-16, rulings 17 to 19 of 2026-12-17, rulings 20 to 28 of 2026-12-18 and rulings 29 to 30 of 2026-12-19 are in force; no item is pending; the build plan comes next (ruling 23)
decisions: "[[DECISIONS]]"
request: "[[zero]]"
earlier_record: "[[BigDataSet-Dec01/SPEC]]"
---

# Epi4D vision

This file fixes the direction of the Epi4D dataset. The rulings are logged in `DECISIONS.md` in this folder. Sources are cited by short name (R1 to R7, A1 to A3, B1, B2, REPORT, METHODS, DIAGNOSIS, FRAGLEN, CAONLY, FRESH, FRESH2, SRCDET, MATEFIX, Max 28, SPEC, DESIGN, BACKGROUND). Section 16 gives each path.

ENCODE, EpiATLAS and ChIP-Atlas are planned as equal sources (ruling 11). Every size, table and figure shows all three. The split counts are from R6, which applied one set of rules to all three.

**Status (2026-12-19): final.** Max Libbrecht approved the plan on the condition that the ChIP-Atlas conversion recipe is reliable and passes our requirement checks (ruling 22). The PI confirmed each of the 15 items of the decision checklist as recommended (ruling 24). Rulings 1 to 30 are in force, and no item is pending. Ruling 29 froze the conversion recipe with the mate-aware paired-end step (section 6). The open problems of the recipe are known limits (section 7), and the gates that guard against them are requirements on the build plan (section 14). The next document is the build plan (ruling 23, section 14).

## 1. The claim and the units

Epi4D is a corpus of genome-wide count tracks with 4 axes: cell type, assay, genomic position, and measurement. It is the training and test corpus for the large CANDI model and its competitors.

The claim (PI): a model trained on all data that existed at a date imputes the data that came after that date. The split is therefore by time, and the test is prospective, i.e. the model never sees data from after the cutoff.

| term | meaning |
|---|---|
| measurement | one genome-wide track: one experiment of one assay in one cell type, with its covariates (SPEC, section 1) |
| cell type | all biosamples with the same normalized name |
| cell state | a cell type under one condition in one study. In ENCODE and EpiATLAS it is the cell type. In ChIP-Atlas it is a (cell-type name, study, condition) triple that Max parsed from free text (Max 28, section 6). The two units are different, and the names are not harmonized |
| unit | a cell type of ENCODE or EpiATLAS, or a cell state of ChIP-Atlas |
| size | units / assay types / measurements. Assay counts exclude the control; measurement counts include it |
| job-hour | one wall hour of a 4-CPU job |
| core-hour | one wall hour of one CPU core |

## 2. Two versions (ruling 1)

- **Version 1, built now.** The core panel and the core experiments.
- **Version 2, later.** More transcription factors and histone marks, including assays with low cell-type coverage. ChIP-Atlas holds 802 targets with more than 5 experiments, 33,906 experiments in all (Max 28, section 6c).

## 3. Version 1 panel (ruling 2)

The panel is 15 assays plus the ChIP input control. All 16 stay.

The table counts measurements after the redundancy rule, the scope rule and the cap (R6, section 5). E is ENCODE, P is EpiATLAS, C is ChIP-Atlas. An assay is **testable** with 10 or more test measurements in 5 or more units.

| assay | train E / P / C | validation E / P / C | test E / P / C | test total | test units, E+P / C | testable |
|---|---|---|---|---|---|---|
| DNase-seq | 241 / 0 / 7 | 123 / 0 / 4 | 114 / 0 / 0 | 114 | 56 / 0 | yes |
| ATAC-seq | 51 / 0 / 22 | 51 / 0 / 13 | 66 / 0 / 179 | 245 | 39 / 103 | yes |
| H3K4me1 | 227 / 197 / 522 | 45 / 12 / 135 | 132 / 9 / 718 | 859 | 78 / 515 | yes |
| H3K4me3 | 291 / 211 / 623 | 46 / 11 / 288 | 134 / 9 / 1,250 | 1,393 | 78 / 925 | yes |
| H3K27ac | 204 / 197 / 620 | 47 / 12 / 276 | 137 / 12 / 1,301 | 1,450 | 82 / 951 | yes |
| H3K27me3 | 231 / 189 / 441 | 36 / 11 / 233 | 136 / 9 / 841 | 986 | 83 / 640 | yes |
| H3K36me3 | 243 / 206 / 185 | 44 / 13 / 52 | 130 / 9 / 234 | 373 | 79 / 163 | yes |
| H3K9me3 | 220 / 193 / 130 | 37 / 12 / 87 | 131 / 8 / 472 | 611 | 79 / 307 | yes |
| CTCF | 198 / 0 / 75 | 26 / 0 / 46 | 68 / 0 / 179 | 247 | 47 / 130 | yes |
| H3K4me2 | 51 / 0 / 127 | 0 / 0 / 17 | 3 / 0 / 158 | 161 | 1 / 119 | yes |
| H3K9ac | 98 / 0 / 76 | 0 / 0 / 33 | 3 / 0 / 142 | 145 | 1 / 115 | yes |
| H3K79me2 | 49 / 0 / 35 | 0 / 0 / 8 | 0 / 0 / 57 | 57 | 0 / 45 | yes |
| POLR2A | 99 / 0 / 103 | 0 / 0 / 26 | 0 / 0 / 115 | 115 | 0 / 79 | yes |
| H2AFZ | 51 / 0 / 34 | 0 / 0 / 0 | 0 / 0 / 9 | 9 | 0 / 7 | no |
| H4K20me1 | 42 / 0 / 5 | 0 / 0 / 2 | 3 / 0 / 5 | 8 | 1 / 3 | no |
| control | 355 / 207 / 320 | 64 / 11 / 175 | 195 / 12 / 786 | 993 | 100 / 577 | yes |

- **13 of 15 assays are testable.** H2AFZ and H4K20me1 are reported as train-only.
- For H3K4me2, H3K9ac, H3K79me2 and POLR2A, 97% or more of the test measurements are ChIP-Atlas tracks. Their test depends on the conversion check of section 7.
- The ChIP-Atlas ATAC-seq measurements (22 / 13 / 179) and DNase-seq measurements (7 / 4 / 0) do not depend on the conversion check. We align them from FASTQ (ruling 17, section 7).

## 4. Sources and inclusion rule (rulings 5, 6, 11, 14 and 17)

- **Sources.** ENCODE and public EpiATLAS through released BAMs. ChIP-Atlas ChIP-seq through its bigWig files. ChIP-Atlas ATAC-seq and DNase-seq through FASTQ files that we align (ruling 17).
- **Inclusion rule.** A cell state enters if it has 3 or more panel assays, in every source. ChIP-Atlas single-cell libraries are out.
- **Cap.** At most 3 measurements are kept per cell state x assay. The cap is applied inside each time band (agent decision).
- **Which measurements the cap keeps (ruling 14): same donor, technical contrast.** The rule first keeps measurements of one donor that differ in run type, read length or depth, so that the model sees a covariate change while the biology stays fixed. It then fills the remaining picks with measurements that add a technical value not yet picked. Lab and source are not used. ChIP-Atlas records no donor, so for ChIP-Atlas the rule uses the technical contrast only. The rule is deterministic, and the number kept per unit, assay and band does not depend on it (R6, section 3a).
- **The cost of the cap.** In train, the cap drops 4,181 of the 8,232 ENCODE and EpiATLAS measurements. The PI was offered "no cap in training" and did not choose it. Ruling 24 confirmed the cap.

| source | pool in scope | units | after the cap inside each band |
|---|---|---|---|
| ENCODE + EpiATLAS | 12,140 experiments (11,796 dated) | 330 cell types | 5,972 |
| ChIP-Atlas | 12,255 experiments (11,478 dated) | 2,012 cell states, 510 cell-type names, 590 studies | 11,166 |
| all three | 24,395 (23,274 dated) | 2,342 | 17,138 |

A ChIP-Atlas control enters when its parsed name, study and condition equal an in-scope state: 1,457 controls in 995 states (R6, section 2). After the cap, 1,281 of the 11,166 kept ChIP-Atlas measurements are input controls: 320 train, 175 validation and 786 test (section 3). 384 of them are paired-end in the ChIP-Atlas metadata (`conversion_check/results/fresh2_kept_readlength.tsv`). Ruling 30 quotes 993 kept controls. That number is the test count of the control row over all three sources (195 + 12 + 786), and the ChIP-Atlas count is 1,281.

**Six tracks dropped at build time** (agent decision al, 2026-12-19). The 6 kept ChIP-Atlas single-end tracks whose runs have strongly different read lengths are dropped, because 2 of the 3 scored experiments of this class failed the pass rule (section 7, item 11). They are the rows of `conversion_check/results/fresh2_kept_readlength.tsv` with `variable_read_length` 1 and a mean read length more than 5% off the listed length. By the split table `evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz`, 3 are test tracks of one HepG2 cell state (H3K27ac, H3K4me1 and H3K4me3), and 3 are validation POLR2A tracks of three macrophage cell states. The tables of sections 3 to 8 are the split of R6 and still count these 6 tracks. After the drop, 10,935 kept ChIP-Atlas ChIP-seq and control tracks are converted. The HepG2 state then holds one panel assay (CTCF), which is below the scope rule. The build plan applies the drop before it redraws the split, so the redraw applies the scope rule to it (section 14).

## 4a. Redundancy rule (ruling 12)

One measurement is kept per set of reads. The BAM-backed copy wins: ENCODE, then EpiATLAS, then ChIP-Atlas (agent decision on the order). The rule is applied before anything is counted (R6, section 1).

| ChIP-Atlas panel experiments (115,504) | count |
|---|---|
| in an ENCODE or Roadmap GEO study (study method) | 11,955 |
| with a read-set link to ENCODE or EpiATLAS, or an ENCODE accession in the text (accession method) | 11,804 |
| found by both methods / study only / accession only | 11,377 / 578 / 427 |
| **removed** | **12,382** |
| ... with a BAM-backed copy in the pool of 12,140 | 10,742 |
| ... linked to an ENCODE or EpiATLAS record outside the pool | 967 |
| ... with no read-set link | 673 |

- The last two rows, 1,640 experiments, have no copy in the pool. They stay removed (agent decision on the two detection methods, logged in `DECISIONS.md`; the PI can reverse it).
- **Not detectable by accession.** 6,148 of 7,764 EpiATLAS records, including all 3,445 of BLUEPRINT, carry controlled-access accessions only. A keyword search found 5 ChIP-Atlas experiments of BLUEPRINT, none in scope. A sample-level test was not run.
- **Not collapsed.** Re-uploads inside ChIP-Atlas: at most 1,658 experiments over all of ChIP-Atlas.
- **ENCODE against EpiATLAS.** Records that share reads count once, and ENCODE is kept. 59 probable duplicate pairs between ENCODE and the Roadmap part of EpiATLAS cannot be linked and are still in the pool (R5).

## 5. The split (rulings 3 and 4)

| split | window |
|---|---|
| train | before 2018-07-12 |
| validation | 2018-07-12 to 2020-01-01 |
| test | from 2020-01-01 |

2018-07-12 is also the release date of the newest ChIP-seq or DNase-seq experiment in the training targets of Enformer, Borzoi and Flashzoi (R2, section 2b).

**Units on both sides.** A unit with tracks on both sides of a boundary is split by track date. 121 of the 324 dated ENCODE + EpiATLAS cell types hold more than one band. No ChIP-Atlas cell state does, because a state lies inside one study (R6, section 3).

**Sizes** (R6, section 4). Each cell is units / assay types / measurements.

| source | train | validation | test |
|---|---|---|---|
| ENCODE | 216 cell types / 15 / 2,651 | 88 / 9 / 519 | 106 / 12 / 1,252 |
| EpiATLAS | 116 cell types / 6 / 1,400 | 9 / 6 / 82 | 4 / 6 / 68 |
| ChIP-Atlas | 625 cell states (208 names) / 15 / 3,325 | 257 (91 names) / 14 / 1,395 | 1,082 (299 names) / 14 / 6,446 |
| **all three, plain sum of units** | **908 / 15 / 7,376** | **353 / 14 / 1,996** | **1,192 / 15 / 7,766** |
| all three, distinct cell-type names | 469 | 182 | 392 |

- ENCODE + EpiATLAS together hold 283 / 96 / 110 cell types and 4,051 / 601 / 1,320 measurements. The cap over all dates gave 3,773 / 373 / 994 (R3).
- The plain sum adds cell types and cell states, which are different units. The last row merges exact name matches: 39 of the 330 ENCODE + EpiATLAS cell types equal an in-scope ChIP-Atlas name.
- ChIP-Atlas is 45% of train, 70% of validation and 83% of test.

**Three reporting strata.** Every result is reported for (1) tracks in new cell types, (2) new assays in known cell types, and (3) repeats of a (cell type, assay) pair that training holds. "Known" means that the normalized cell-type name is in the train set of any source (agent decision, until the names are harmonized). Non-control measurements (R6, section 7):

| split | source | new cell type (names) | new assay in a known cell type | repeat of a training pair |
|---|---|---|---|---|
| validation | ENCODE | 69 (16) | 74 | 312 |
| validation | EpiATLAS | 6 (1) | 1 | 64 |
| validation | ChIP-Atlas | 488 (52) | 168 | 564 |
| validation | all three | 563 (69) | 243 | 940 |
| test | ENCODE | 452 (38) | 163 | 442 |
| test | EpiATLAS | 3 (1) | 15 | 38 |
| test | ChIP-Atlas | 3,080 (218) | 675 | 1,905 |
| test | all three | 3,535 (257) | 853 | 2,385 |

The name rule has two limits. Synonyms count as new cell types. A treated sample of a known cell line counts as known: every ChIP-Atlas "repeat" is in a new study and state.

**Undated experiments** stay out of validation and test (agent decision). Undated in scope: 92 ENCODE, 252 EpiATLAS and 777 ChIP-Atlas experiments (48 states). ENA dates were not fetched for ChIP-Atlas.

**Similarity groups**, i.e. sets of related cell types from the cell and tissue ontologies, stop being the split unit. They stay as reporting strata and as sampling weights (agent decision). They cover ENCODE and EpiATLAS only; ChIP-Atlas states have no ontology term yet. 102 of the 106 groups had data by the end of 2016 (Max 28, section 4).

## 5a. What differs between the repeats of a unit and assay

A **group** is one unit and one assay. The table takes the kept training measurements and counts the groups with 2 or more of them. Each cell gives the groups where the covariate takes more than one known value (section 16, within-group covariates). Source and lab are descriptive rows; the cap does not use them.

| covariate | ENCODE + EpiATLAS | ChIP-Atlas |
|---|---|---|
| groups with 2 or more measurements, of all groups | 1,101 of 2,245 (2,907 measurements) | 591 of 2,672 (1,244 measurements) |
| donor | 862 (78.3%) | not available |
| year | 632 (57.4%) | 0 (0.0%) |
| lab | 572 (52.0%) | not available |
| platform | 487 (44.2%) | not available |
| read length | 455 (41.3%) | 88 (14.9%) |
| run type (single-end or paired-end) | 427 (38.8%) | 0 (0.0%) |
| depth by 2x or more | 307 (27.9%) | 103 (17.4%) |
| source (ENCODE or EpiATLAS) | 271 (24.6%) | one source |
| none of the listed covariates | 49 (4.5%) | 432 (73.1%) |
| median depth ratio, larger over smaller | 1.73 | 1.35 |

- **ENCODE and EpiATLAS.** The most common pattern is donor alone: 17.0% of the groups. In 7.3%, source, lab, donor, platform, run type and year all differ. The measurement axis thus mixes a biological difference (donor) with technical ones, and they are confounded in many groups.
- **ChIP-Atlas.** A cell state lies inside one study, so its repeats are replicates with little recorded contrast. They serve as a noise floor.
- Almost all within-group covariate contrast in train therefore comes from ENCODE and EpiATLAS: 4,051 of the 7,376 training measurements, i.e. 55%.
- **Limits.** For ENCODE and EpiATLAS, the depth is known for both measurements in 69.8% of the groups and the read length in 82.4%. The ChIP-Atlas depth is the read count before mapping. The cap chooses which measurements are kept (section 4), so these shares describe the kept set and not the pool. Library strength is not a recorded covariate.

**Clean pairs: the learning signal for covariate correction (ruling 14).** A **clean pair** is two measurements of one group, in one split, from the same known donor, that differ in run type, read-length bin, or depth by 2x or more. A clean pair shows the model a technical change while the biology stays fixed. A **noise-floor pair** is two measurements of one donor with none of these differences. The counts are ENCODE and EpiATLAS groups (R6, section 3a).

| split | groups with 2 or more | clean pair in the pool | kept, earlier rule | kept, new rule | groups with a noise-floor pair, earlier / new rule |
|---|---|---|---|---|---|
| train | 1,101 | 168 | 118 | 168 | 136 / 215 |
| validation | 160 | 5 | 5 | 5 | 24 / 33 |
| test | 344 | 37 | 35 | 37 | 62 / 95 |

- The new rule keeps a clean pair in every group whose pool holds one. In train, the kept clean pairs differ in run type in 92 groups, in read length in 98 and in depth in 62.
- Ruling 14 quoted 239 groups in the pool and 174 under the earlier rule. Those counts treated an unknown run type or read length as a value. With that definition, the new rule keeps 237 of the 239. The other 2 are pairs of a known and an unknown value only.
- Only 168 of the 1,101 training groups hold a clean pair. The covariate-correction signal inside ENCODE and EpiATLAS is therefore small, and the views of section 9 stay its main source.

## 6. Count space and the conversion recipe (rulings 8, 20, 25, 28, 29 and 30)

Epi4D fixes one model space: the fragment-extended pileup of the ENCODE convention. Each read is extended from its 5' start by the fragment length. The bin value is the number of extended reads that cover the bin center, base 25i + 12. For ATAC-seq and DNase-seq, a 150 bp window centered on the cut replaces the read. The ruling of 2026-12-01 (SPEC, section 4) stands.

The table gives the four candidate spaces (B2, sections 1 to 3). L is the read length, d the fragment length, N the read count.

| space | value of a 25 bp bin | the PI's phrase | ENCODE, EpiATLAS | ChIP-Atlas, from the bigWig | confound inside the counts | route to the MACS2 p-value |
|---|---|---|---|---|---|---|
| read-overlap count | reads that touch the bin | "read count overlap", bin form | exact | approximate | read length: mass N(L+24)/25 | rescale, then approximate: Pearson 0.831, or 0.921 with a box spread |
| unextended coverage | reads that cover the bin center | "read count overlap", per-base form; the ChIP-Atlas native space | exact | exact | read length: mass N L/25, a 4.2x range from 36 to 150 bp; narrow peaks split in two lobes | approximate, same class |
| read-start count | 5' ends in the bin, per strand | "read start count" | exact | not attainable; the strand is lost | none from L or d | exact for observed data; a prediction needs a variance model |
| **fragment-extended pileup (chosen)** | extended reads that cover the bin center | "read start count extended by frag len"; for single-end reads also "read count overlap extended by frag len" | exact: 0 of 123,530,780 bins differ from MACS2 | approximate, by the recipe below | fragment length: mass N d/25; each paired-end fragment counts twice | direct: the count is the MACS2 pileup |

Reason (B2, section 4): the model output is already the MACS2 pileup, so every p-value comparison with other methods is direct, and the approximation stays in one flagged source. Under ruling 17, the approximation applies to ChIP-Atlas ChIP-seq only.

- **ENCODE and EpiATLAS** are counted exactly from reads. The same scan also stores stranded read starts and unextended coverage.
- **ChIP-Atlas ATAC-seq and DNase-seq** are aligned by us from FASTQ (ruling 17) and counted exactly from our reads.
- **ChIP-Atlas ChIP-seq.** A bigWig is de-normalized to integer coverage: coverage x N / 1e6, where N = 1e6 / the smallest nonzero value. The **conversion recipe** then converts it (METHODS, section 3, revision of 2026-12-19). The PI froze it for conventional ChIP-seq on 2026-12-18 (ruling 20, section 7). The source-detection test (section 8) then found a trace of the conversion in paired-end data, and ruling 28 reopened the recipe for paired-end data only. The PI froze the recipe again on 2026-12-19, with a mate-aware step for paired-end ChIP-seq (ruling 29; agent decision am). It has six steps. 3,700 of the 10,941 kept ChIP-Atlas ChIP-seq and control measurements (33.8%) are paired-end in the ChIP-Atlas metadata (`conversion_check/results/fresh2_kept_readlength.tsv`, column `layout_ca`), and step 4 differs for them.

  1. The decoder span L is set from the coverage itself, i.e. the read span that the decoder assumes. The decoded read count falls in a step each time L passes a common read span, and L is set just above the last large step.
  2. The decoder recovers the leftmost base of each read from the rises and falls of the coverage.
  3. A read that starts in the near-repeat mask of its read length is dropped. The mask holds every base where an error-free read of that length aligns with a mapping quality below 30, or with a second hit nearly as good as the best. Mapping quality (MAPQ) is the aligner's confidence in the reported position.
  4. Each read gets a strand from the reads near it (the local strand rule). The share of plus reads at a position comes from the counts of read starts in two 51 bp windows, one at the distance where the opposite-strand reads of its fragments would start, one at the mirror distance.
     - **Single-end ChIP-seq.** Every read gets its strand by the local strand rule. This step is unchanged since ruling 20.
     - **Paired-end ChIP-seq, the mate-aware step** (revision of 2026-12-19; ruling 29). The bigWig holds no strand and no mate information, so two reads can be paired only by position. (1) A read takes part only when its strand evidence is sparse: at most 2 reads in the two 51 bp windows of the local strand rule. (2) The reads are swept from left to right. A read pairs with the leftmost open read to its left when the implied fragment length, i.e. the distance from the left read's start to the right read's end, is 0.75 to 1.5 times the fragment length d of step 5. (3) The left read of a pair becomes a plus read, and the right read a minus read. (4) Every read that is not paired gets its strand by the local strand rule. Reads in peaks have dense strand evidence and are never paired, so the peak signal is that of the local strand rule.
     - Single-end ChIP-seq, ATAC-seq and DNase-seq are bit-identical to the recipe of ruling 20.
  5. Each read is extended from its 5' end by the fragment length d of its experiment, and the pileup is sampled at the bin center. d comes from the strand cross-correlation of the first 5 million reads of the experiment, i.e. the correlation of plus-strand and minus-strand read starts against their shift, which peaks at d. We stream these reads from the European Nucleotide Archive (ENA), align them, and apply the ENCODE rule. The fallback is a model of the MACS2 fragment length that ChIP-Atlas publishes per experiment. It is used when the stream gives fewer than 2 million reads, fails, or gives no peak, and for Mint-ChIP-seq. Ruling 25 fixed this route for the full scale; section 10 gives its cost. **An input control gets the d of its ChIP experiment** (ruling 30), because a control has no fragment-length peak of its own.
  6. The track carries two depths: N, and the read mass in uniquely mappable bins. Bins of low mappability are masked.

  Every ChIP-Atlas track carries a pipeline covariate.

**Known limits.** Mint-ChIP-seq, i.e. the barcoded, multiplexed ChIP-seq protocol that ENCODE lists under that name, is out of its scope (ruling 20). The first recipe placed a box on each read center. In one simulation (B2, section 2: one simulation with single-end 50 bp reads and 200 bp fragments; no real data), that recipe kept the mass and the background distribution, and it blurred narrow peaks by about 3 bins: the summit ratio was 0.80 and the normalized error 0.27, against a replicate floor of 0.006. The frozen recipe gives each read a strand and extends it in one direction. On the six ChIP-seq development pairs, the fixes of development (a fragment length per target, depth by mappable mass, and the strand rule) raised the median summit ratio from 0.63 to 0.94 (REPORT, "Which failures were fixed"). The cut-centered window was not simulated. The limits that remain after ruling 29 are listed in section 7, "Known limits of the recipe".

## 7. ChIP-Atlas: two routes, and the conversion check as the first gate (rulings 5, 9, 13, 17 to 20, 22 and 28 to 30)

**What it serves.** One bigWig, peak files and metadata per experiment. It serves no BAM, no p-value track and no count file. The bigWig is reads-per-million coverage of full reads at base resolution, from Bowtie2 with no MAPQ filter, `samtools rmdup` and no fragment extension (R1, sections 1 and 2).

**Two routes (rulings 5 and 17).**
- **ChIP-seq: the bigWig route (ruling 5).** ChIP-Atlas ChIP-seq bigWigs, with their input controls, enter train, validation and test, on condition of the **conversion check**, i.e. the test that the recipe of section 6 gives tracks compatible with the other two sources.
- **ATAC-seq and DNase-seq: the FASTQ route (ruling 17).** We align these ChIP-Atlas measurements from FASTQ: adapter trimming, then alignment, then our count track of section 6. They need no conversion, so the conversion check does not gate them. The route covers 225 kept measurements: 214 ATAC-seq (22 train, 13 validation, 179 test) and 11 DNase-seq (7 train, 4 validation, 0 test).

**Why the FASTQ route for the two cut-site assays** (cut-site assay: its reads mark where an enzyme cut the DNA). ChIP-Atlas aligns end-to-end with no adapter trimming. On the two development pairs, ChIP-Atlas mapped 54.5% of the ATAC-seq reads and 52.9% of the DNase-seq reads (REPORT, "What stays broken"). No recipe restores reads that are absent from the bigWig. After all fixes, the ATAC-seq bigWig was 4.0 times its noise floor on chr1, chr8 and chr21 (3.4 times genome-wide), and the background of both assays was about 2 times over-dispersed. Our alignment mapped 99.0% to 99.3% of the reads of three ATAC-seq experiments (R7).

**Measured cost of the FASTQ route** (R7; Fir; three paired-end ATAC-seq experiments at the 25th, 50th and 90th percentile of bases; 8 cores each). The timed jobs took 33 min, 1 h 42 min and 5 h 58 min. The projection to the 225 measurements uses 847 GB of FASTQ: 527 hours of 8-core jobs, i.e. 4,219 core-hours. The download is 235 of the 527 hours. The longest job is 16.3 hours, and no job is over 24 hours. Run as one job array, the wall time is the longest job plus the queue wait. The queue wait of our CPU jobs on Fir had a median of 22 min over the 14 days before 2026-12-16.

**Not measured for the FASTQ route** (R7): (1) the queue wait when 225 jobs request 1,800 cores at once; (2) the download rate with 225 concurrent streams; (3) single-end and DNase-seq experiments, because all three timed experiments are paired-end ATAC-seq; (4) the step from BAM to the count track.

**Ruling 13: the conversion check is the first gate.** Nothing large is downloaded or processed from ChIP-Atlas before it passes. Under ruling 17, the gate applies to ChIP-seq only. The check was designed to fetch its 2 to 5 experiments and a small sample of the linked experiments. As run, it scored 8 development pairs (6 of them ChIP-seq), 8 held-out ChIP-seq experiments and 13 fresh ChIP-seq pairs. A third round (2026-12-19, MATEFIX) added 5 fresh pairs, 3 input-control pairs and 3 pairs with strongly variable read length. The mirror of the 12,255 in-scope bigWig files comes after a pass. **The check passed for conventional ChIP-seq on 2026-12-18 (ruling 20, below), and Max Libbrecht approved the plan on that condition (ruling 22). Ruling 28 reopened the recipe for paired-end data, and ruling 29 froze it again with the mate-aware step (section 6; items 9 to 12 below). The mirror and the conversion are steps of the build plan (ruling 23).**

**The tension.** ChIP-Atlas is reprocessing all experiments with a new pipeline, and plans to archive the current files after a dual-serving window of about 6 months (R1, section 2). The mirror must finish before the archive. The build plan must therefore put the mirror early.

**The calibration set** is the 10,742 removed experiments with a BAM-backed copy in the pool (section 4a): the same reads in both processings.

**The conversion check design (ruling 9; B2, section 4).** Three tracks are compared per experiment.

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

Under ruling 17, the ATAC-seq experiment of this design gates nothing. Its result explains the FASTQ route.

**Development** (2026-12-16; REPORT). The recipe was developed on 8 pairs, one per assay class. It gained a fragment length per target from ENCODE, depth by mappable mass, and a local strand rule. The noise floor is the normalized error in peak bins of one random half of the reference reads against the other half. For the six ChIP-seq pairs, the median normalized error of the real ChIP-Atlas track fell from 2.75 to 0.43 times the noise floor. Five of the six pairs are below their noise floor. Those numbers are for chr1, chr8 and chr21. Genome-wide, the median error of the final recipe is 0.58 times the noise floor, and all six ChIP-seq pairs are below their noise floor (0.37 to 0.90 times). The recipe of that date was then frozen, and no held-out experiment was opened before the pass rule below was frozen.

The pass rule is **frozen** (PI, 2026-12-17; ruling 18). It was revised once before the freeze, after the development-set results and before any held-out experiment was opened. The rule applies to ChIP-seq, per held-out pair, outside low-mappability bins, for track 2 against track 1 and for track 3 against track 1. A pair passes when both deciding rows hold. The other six rows are reported with their bands, and a miss is flagged but does not fail the pair.

| metric | threshold | role |
|---|---|---|
| normalized error in peak bins | at or below the half-against-half floor | decides |
| background variance over mean, recipe over reference | 0.8 to 1.4 | decides |
| nonzero bases where coverage x N / 1e6 is within 0.01 of an integer | 0.999 or more | reported |
| reads with a span other than the modal span | 5% or less | reported |
| bases where rebuilt coverage equals the input | 99% or more | reported |
| mass ratio, recipe over reference, per stratum | 0.95 to 1.05 | reported |
| median summit ratio | 0.85 to 1.15 | reported |
| MACS2 p-value: Pearson, and peak overlap F1 at -log10 p of 2 or more | 0.95 or more, 0.85 or more | reported |

**What the revision changed, and why.** (1) The error row was "at most 2x the floor"; it is now "at or below the floor", which is stricter, and it decides. (2) The background row was "within 10% of the reference"; it is now 0.8 to 1.4. The local strand rule adds some variance to the background, and all six development pairs fall inside 0.83 to 1.38 genome-wide. (3) The other rows no longer decide. On the development pairs, several of their thresholds were above the value that the reference reaches against itself: the half-against-half p-value Pearson was 0.35 to 0.92, against a threshold of 0.95. The span row failed for paired-end data whose reads have several lengths, while the decoder still rebuilt 82% to 99% of the bases. The bands of the revised rule were set with the development pairs in view, so only the held-out pairs test the rule.

**Result of the conversion check** (rulings 18 to 20 and 28 to 30; REPORT, DIAGNOSIS, FRAGLEN, FRESH, FRESH2, MATEFIX). The reference was the ENCODE filtered BAM of the same reads, or our own alignment of the FASTQ for an experiment with no ENCODE copy. Below, "x floor" is the error divided by its floor. The error row passes at 1 or less.

1. **Held-out set: 4 of 8 ChIP-seq experiments passed** (2026-12-17; the recipe of 2026-12-16 under the frozen rule). Of the four experiments with an ENCODE copy, two failed: CTCF paired-end 101 bp (track 3 at 2.48 x floor, background ratio 1.403) and H3K9me3 single-end 51 bp (track 3 at 1.04 x floor). Of the four ChIP-Atlas-only experiments, two failed: H3K4me3 single-end 51 bp (track 2 at 2.24 x floor) and H3K9me3 single-end 36 bp (both tracks; the reference fragment length stopped at its search bound of 50 bp). Ruling 19 then required the recipe to be fixed until it passes reliably. It kept alignment from FASTQ as a fallback for a few experiments only. That route is not available for all 1,378 + 6,267 measurements of ChIP-Atlas ChIP-seq and controls in validation and test.
2. **Cause 1: reads of low mapping quality in repeats** (DIAGNOSIS). ChIP-Atlas keeps reads with MAPQ below 30, and ENCODE drops them. These reads pile up in a few repeat regions, for example pericentromeric satellites. An emulation of the ChIP-Atlas read set from ENCODE's unfiltered BAM reproduced both fails of the experiments with an ENCODE copy, and the MAPQ filter alone removed them. Fix: the near-repeat mask per read length (section 6, step 3). Genome-wide, track 3 of CTCF paired-end went from 2.48 to 0.92 x floor, and track 3 of H3K9me3 single-end 51 bp from 1.04 to 0.53 x floor.
3. **Cause 2: one fragment length per target** (DIAGNOSIS, FRAGLEN). A single experiment can differ from its target median. For the H3K4me3 ChIP-Atlas-only experiment, the reference d was 255 bp against the target median of 200 bp, and the track 2 mass ratio was 0.777, i.e. 200 / 255. Fix: d per experiment from the first 5 million reads (section 6, step 5). On conventional ChIP-seq, it was within 10% of ENCODE's d on 26 of 29 experiments; the target median was within 10% on 16 of 29. The fallback, the model of the MACS2 fragment length, was within 10% on 20 of 29. The fallback is also the route for Mint-ChIP-seq, where the cross-correlation failed. Track 2 tolerates a d error of 11% to 29%. On the 14 spent ChIP-seq pairs, i.e. pairs already used to choose the fixes, the mask and d per experiment together passed 13 of 14, against 10 of 14 with the mask alone. The one fail is the H3K9me3 single-end 36 bp experiment, whose reference d failed.
4. **Cause 3: reads of variable length** (FRESH, FRESH2). The decoder assumed one read span. In the first fresh batch, the reads of a Mint-ChIP-seq experiment had two spans, 58 bp and 76 bp, and the decoder made 1.36 reads per true read. Fix: the decoder span from the coverage (section 6, step 1). After the fix, track 2 decoded 0.997 to 1.006 reads per true read on all 7 pairs of the second fresh batch. On the Mint-ChIP-seq pair of the first batch, it decoded 1.00 reads per true read, and track 2 went from 1.22 to 0.48 x floor. On the 20 spent pairs, no pair that passed before failed after the fix (17 passed before, 18 after).
5. **Two fresh held-out batches** (FRESH, FRESH2). Each fix was written down before its batch was drawn, and the frozen rule was not changed. In the first batch, 4 of 6 pairs passed. In the second batch, 5 of 7 pairs passed. Two independent scripts agreed on every verdict.
   - **Conventional ChIP-seq passed 9 of 10 pairs.** The 1 fail (H3K9me3 single-end 36 bp, first batch) had a defective reference: the ENCODE BAM merged two more FASTQ files, 38.2% of its reads, that ChIP-Atlas never had. Against a reference of the experiment's own reads, both tracks passed at 0.71 and 0.65 x floor. That rescore is a diagnosis only, and the verdict stays fail. The second batch therefore required every FASTQ of the reference to belong to the experiment.
   - **Mint-ChIP-seq passed 1 of 3 pairs.** The pass is the pair of the first batch after the decoder fix, so it was no longer fresh. In the second batch, the H3K36me3 pair failed on its fragment length (the fallback gave 120 bp against ENCODE's 240 bp). The H3K27ac pair failed track 3 at 1.02 x floor, for a cause that was not found.
6. **Ruling 20** (PI, 2026-12-18). The recipe is frozen for conventional ChIP-seq: the recipe of 2026-12-16, plus the near-repeat mask, the fragment length per experiment, and the decoder span from the coverage. Mint-ChIP-seq is out of the recipe's scope. 0 of the 10,941 kept ChIP-Atlas ChIP-seq and control measurements were found to be Mint-ChIP-seq (ENA text; no kept measurement has an ENCODE link). Any track that is later identified as Mint-ChIP-seq is dropped. **The conversion check therefore passed for conventional ChIP-seq. Max Libbrecht approved the plan on this condition (ruling 22). The source-detection test of ruling 21 then found a trace in paired-end data (section 8), and ruling 28 reopened the recipe for paired-end data only (section 6). Ruling 29 closed it (item 12).**
7. **Two classes not checked by ruling 20, and the cost of d.** Both classes were scored in the third round (item 11).
   - Input controls. Ruling 20 scored no control.
   - ChIP-Atlas-only experiments with strongly variable read length. 2,306 of the 10,941 kept measurements (21.1%) have variable read length in the ENA metadata. In 6 of them, the mean read length differs from the listed length by more than 5%. Ruling 20 scored none of them.
   - The cost of d per experiment at full scale. Ruling 25 chose the route (section 6, step 5). Per experiment, it took 478 to 1,089 s of wall time on 16 CPUs (FRESH). The projection for about 11,000 tracks is about 2.3 TB streamed from ENA, none of it stored, and 6,500 to 29,000 core-hours, depending on how the jobs are packed (FRAGLEN). Some streams stopped early, for a cause that was not checked, and the ENA rate at the full scale was not tested.
8. **Residual differences on the fresh pairs** (`results/fresh_metrics.tsv` and `results/fresh2_metrics.tsv`, the rows of track 3 with the local strand rule and the low-mappability mask, of the 10 conventional pairs). On the real ChIP-Atlas track, the background variance ratio was above 1 in 10 of 10 pairs: 1.04 to 1.67, median 1.13. The value 1.67 is the pair with the defective reference; the other nine were 1.04 to 1.27, inside the band of the frozen rule. The mass ratio in peak bins was below 1 in 9 of 10 pairs: 0.87 to 1.02, median 0.98. This row is reported and does not decide. Nine of the 10 pairs passed both deciding rows. Still, each of the two differences had the same sign in 9 or 10 of the 10 pairs. A converted track can therefore differ from an exact track in a small systematic way. Ruling 21 (section 8) adds three safeguards against it.
9. **The paired-end trace: cause, fix and regression** (ruling 28; MATEFIX, sections 2 to 4). The source-detection test of section 8 found the trace.
   - **Cause test.** Each arm changed one thing in the true reads of the reference. The claimed cause is the lost coupling of the two mates of a fragment: the recipe drew the strand of each read independently. It was confirmed on 2 of 3 paired-end pairs. First, the reference with independent strand draws reproduced the trace (AUC 0.98 and 0.95 at 25 kb windows). Second, the recipe given the true strands lost the trace: 0.98 to 0.60 (H3K27ac) and 0.95 to 0.46 (CTCF). On the POLR2A pair, the true strands removed only part of the trace (0.81 to 0.72). Its recipe d is 85 bp against a reference d of 100 bp, which is the likely second cause; this was not tested. A single-end control pair showed no trace in any arm.
   - **Design** (agent decision am). 22 candidate rules were measured on 5 spent paired-end pairs, on chr1, chr8 and chr21. The rule of section 6, step 4 was chosen because its AUC was closest to 0.5 at both window sizes (0.55 and 0.56 on track 3) while the error and the background ratio stayed as before. Pairing without the sparse-evidence gate raised the error in peaks to up to 2.8 times the floor.
   - **Regression on the spent pairs** (genome-wide; 9 main paired-end pairs, 3 Mint-ChIP-seq paired-end pairs, and 3 single-end pairs as a bit check). 13 of 15 pairs passed before and 13 after, and no pair that passed failed. On the paired-end tracks, the error over the floor changed by at most 0.006, and the background ratio rose by at most 0.068 and stayed inside 0.8 to 1.4 on every pair that passed. The 3 single-end pairs were bit-identical on 115 of 115 stored arrays. The share of reads that the step paired was 0.04 to 0.46 per pair (track 2).
10. **Third fresh batch** (MATEFIX, section 6). The revised recipe was written into METHODS before the draw, and the pass rule did not change. The batch is ENCODE-linked conventional ChIP-seq under the selection rule of the second batch. The broad-mark paired-end class had 10 eligible rows, and all 10 failed that rule, so the batch holds no broad mark. Two independent scripts agreed on every verdict.

   | pair | recipe d / reference d, bp | track 2 x floor, background | track 3 x floor, background | share of reads paired, track 3 | verdict |
   |---|---|---|---|---|---|
   | CTCF, paired-end 101 bp | 151 / 125 (fallback: the stream stopped early) | 0.22, 1.08 | 4.26, 1.01 | 0.39 | fail |
   | POLR2A, paired-end 76 bp | 82 / 95 | 0.43, 0.90 | 0.53, 1.23 | 0.05 | pass |
   | H3K27ac, paired-end 101 bp | 346 / 360 | 0.47, 0.99 | 0.53, 1.08 | 0.28 | pass |
   | H3K27ac, paired-end 101 bp | 356 / 350 | 0.63, 0.97 | 0.93, 0.94 | 0.20 | pass |
   | H3K4me3, single-end 36 bp (control of no change) | 166 / 160 | 0.36, 1.13 | 0.38, 1.14 | not paired-end | pass |

   **4 of 5 pairs passed, and 3 of 4 paired-end pairs.** The CTCF fail is not from the mate-aware step: track 3 failed with every strand rule (raw error 13.4 to 14.0 against a floor of 2.77), and with the reference d (4.58 x floor), while track 2 passed. This reference has almost no signal (half-against-half Pearson correlation 0.077). The cause was not found.

   **Conventional ChIP-seq over the three fresh batches: 13 of 15 pairs passed** (`results/fresh_verdict.tsv`, `results/fresh2_verdict.tsv`, `results/matefix_fresh3_verdict.tsv`; Mint-ChIP-seq pairs not counted). First batch: 4 of 5. Second batch: 5 of 5. Third batch: 4 of 5. The two fails had two different causes. (1) H3K9me3 single-end 36 bp, first batch: a defective reference (item 5). (2) CTCF paired-end 101 bp, third batch: track 3 of the real ChIP-Atlas file, cause not found.
11. **Two extra checks** (MATEFIX, section 7; not part of the paired-end verdict).
   - **Input controls: 0 of 3 passed with the recipe d, and 1 of 3 with the reference d.** The 3 were K562 controls with an ENCODE copy: single-end 50 bp, single-end 75 bp and paired-end 101 bp. ENCODE records no fragment length for a control BAM, so the reference d came from the cross-correlation of the BAM (59, 170 and 177 bp). The fragment-length streams failed for all 3, so the recipe d was the fallback, 150 bp. The pass rule fits controls badly. A control has almost no peaks, so the error in peak bins rests on few bins (3,116 to 283,965) and is noisy. The reference d of 59 bp is near the lower search bound and is likely a failed estimate. With that d on both sides, the first control passed. The paired-end control failed on track 3 also with the reference d (1.28 x floor), for a cause that was not examined.
   - **Strongly variable read length: track 2 passed on 3 of 3, and the pair on 1 of 3.** The 3 were single-end ChIP-Atlas-only experiments, each with runs of different read lengths (POLR2A; H3K4me3 and H3K27ac with runs of mean length 49 and 96 bp). The reference was our alignment of all runs. The decoder span rule handled the mixed lengths: track 2 decoded 0.990 to 0.995 reads per true read. Track 3 of the two histone experiments failed on the background ratio only (0.51 and 0.63), with its error under the floor. These two bigWig files hold 1.6 times the reads of our reference. A fresh pair with a similar read gap (1.40) passed, so the gap alone does not explain the low ratio. The cause was not found.
12. **Rulings 29 and 30** (PI, 2026-12-19). Ruling 29 froze the recipe with the mate-aware paired-end step. Each further round of diagnosis had fixed one cause and found another, and the anchor set and the three-way report guard the conclusions (section 8). The open problems are the known limits below, and the build plan must hold three gates against them (section 14). Ruling 30 keeps the ChIP-Atlas input controls. A control gets the fragment length of its ChIP experiment (section 6, step 5), and the build pilot scores about 10 control pairs with a rule made for controls. The PI did not drop the controls, because 786 of the test measurements are ChIP-Atlas controls (section 3).

### Known limits of the recipe (ruling 29)

These limits are facts of the frozen recipe. The requirements of section 14 guard against them.

1. **The trace remains in some experiments.** On the spent paired-end pairs, the trace fell to near chance (section 8). On the fresh paired-end pairs, the source-detection AUC of the real ChIP-Atlas track at 25 kb windows was 0.53 and 0.56 for the two H3K27ac pairs, 0.77 for the CTCF pair, and 0.92 for the POLR2A pair. In the POLR2A pair, the recipe d (82 bp) is close to the read length (76 bp), and the step paired only 5% of the reads. The spent POLR2A pair is the same case (4% paired). The single-end trace, a small loss of autocorrelation near one fragment length, is unchanged by the fix and was not examined.
2. **One fresh paired-end CTCF pair failed** on the real ChIP-Atlas track (4.26 x floor), with every strand rule and with the reference d. The cause was not found.
3. **Input controls passed 0 of 3** under the pass rule of the check, which fits controls badly (item 11). Ruling 30 keeps them and requires a check made for controls in the build pilot.
4. **Fragment-length streams from the sequence archive failed or stopped early for 7 experiments** in the third round: the CTCF fresh pair, the 3 controls, and the 3 experiments with variable read length. The archive returned an error page or closed the stream, so these experiments took the fallback d. The cause was not checked. The 3 streams of the experiments with variable read length ran alone and still stopped early.
5. **Two of the three experiments with strongly variable read length failed** on the track 3 background ratio (0.51 and 0.63), for a cause that was not found. Agent decision al drops the 6 kept tracks of this class (section 4).
6. **Mint-ChIP-seq is out of scope** (ruling 20). 0 kept tracks were found to be Mint-ChIP-seq, and a track found later is dropped. The metadata cannot see a paired-end run whose two mates have different fixed lengths, the Mint-ChIP-seq layout, so the decoder span rule must find such runs from the bigWig.
7. **Paired-end broad marks were not tested in a fresh batch.** All 10 eligible pairs of the third batch failed the selection rule. The only paired-end broad-mark pairs of the check are two H3K36me3 pairs, and both are Mint-ChIP-seq.
8. **Classes never scored.** The "other mark" class (H3K79me2, H3K4me2, H3K9ac, H2AFZ, H4K20me1) had no eligible pair in any fresh batch. Single-end reads of 100 bp or longer were not scored.

## 8. The processing shift between train and test (rulings 21, 26, 28 and 29)

Kept measurements (R6, section 8). The ENCODE and EpiATLAS depth is the catalogue read count, known for 32% to 86% of the rows. The ChIP-Atlas depth is the read count before mapping, a different quantity.

| split | source | measurements | paired-end | read length 36 bp or less | median reads, million |
|---|---|---|---|---|---|
| train | ENCODE | 2,651 | 12.7% (22.7% unknown) | 57.0% | 45.1 |
| train | EpiATLAS | 1,400 | 31.6% | 11.9% | 30.9 |
| train | ChIP-Atlas | 3,325 | 25.1% | 21.4% | 32.0 |
| train | all three | 7,376 | 21.9% | 30.8% | 33.9 |
| validation | ENCODE | 519 | 62.6% | 0.8% | 137.1 |
| validation | EpiATLAS | 82 | 91.5% | 0.0% | 66.6 |
| validation | ChIP-Atlas | 1,395 | 23.9% | 4.2% | 28.6 |
| validation | all three | 1,996 | 36.8% | 3.1% | 34.2 |
| test | ENCODE | 1,252 | 72.1% | 0.4% | 81.4 |
| test | EpiATLAS | 68 | 100.0% | 0.0% | 90.3 |
| test | ChIP-Atlas | 6,446 | 41.5% | 3.8% | 31.9 |
| test | all three | 7,766 | 46.9% | 3.2% | 35.5 |

- Over the three sources, the depth does not shift, and the paired-end shift is smaller than inside ENCODE.
- The pipeline is the largest shift: 45% of train and 81% of test pass through the ChIP-Atlas pipeline and the recipe. The ChIP-Atlas ATAC-seq and DNase-seq measurements are not in these shares, because we align them (ruling 17).
- Not available for ChIP-Atlas from the bigWig: the fragment length (the bigWig has no strand; the recipe estimates it per experiment from the first 5 million reads, section 6), the read count after a MAPQ filter, the lab (the study is a proxy), and the platform (not parsed).

The shift is the point of the benchmark, and it is a risk. In the ENCODE Imputation Challenge, the same kind of shift let the per-assay average beat 21 of 23 entrants (Max 28, section 4). Every headline number is therefore reported with the per-assay average baseline, per stratum and per source.

**Ruling 21: a residual trace of the conversion** (PI, 2026-12-18). The conversion check bounds the error of each converted track against its noise floor. It cannot exclude a small systematic difference that all converted tracks share, such as the background over-dispersion of section 7 (result, item 8). A model can learn such a difference as a source signature, i.e. a feature that tells a converted track from an exact one. 45% of train and 81% of test are converted tracks. A source signature can therefore change a test score in a way that does not hold on exact tracks.

What already limits the risk:
- The converted form is in training (45% of train). The test does not present a processing that training lacks.
- Every ChIP-Atlas track carries a pipeline covariate (section 6), so the model knows which form it reads and which form it predicts.
- The split is by date and not by source (section 5). All three sources are in train and in test.
- The natural pairs (section 9): the 10,742 calibration experiments hold the same reads in both processings, and they teach the pipeline difference in training.

**Against the ENCODE Imputation Challenge.** In the challenge, all 51 blind experiments were paired-end, and about 90% of the training tracks were single-end (A2, section 2b). The processing of the blind set was thus nearly absent from training. A corrected blind truth, made by a single-end reprocessing, came only after the scoring (A2, section 1). In Epi4D, the converted form is 45% of train, and the anchor set below holds test experiments in both forms.

**Three safeguards (ruling 21).**
1. **A source-detection test.** A classifier is trained to separate converted tracks from ENCODE-processed tracks of the same experiments, on the scored pairs of the conversion check. It was run on 2026-12-18, and again after the mate-aware step on 2026-12-19. The results are below.
2. **An anchor set in the test split.** The anchor set is ChIP-Atlas ChIP-seq test experiments that we also align from FASTQ with the ENCODE read filters, as for the reference of the ChIP-Atlas-only experiments of the conversion check (fastp, Bowtie2, MAPQ 30, flag 1804, Picard duplicate marking; CAONLY). Each anchor experiment then has two forms, the converted track and the exact track, and every model is scored against both. The size is 300 experiments (ruling 26).
   - **Allocation (ruling 26).** Each testable ChIP-seq assay gets at least 20 anchor experiments. An assay whose test set is 97% or more ChIP-Atlas gets 40, because for these four assays the anchor set is nearly the only exact test. The control, the train-only assays, and ATAC-seq and DNase-seq (already exact, ruling 17) get none. The anchors are drawn at random inside each assay, from the conventional ChIP-seq test experiments with FASTQ in ENA, before any model is scored. That gives 7 x 20 + 4 x 40 = 300 experiments.
   - **What agreement means.** On the anchor set, the value of each metric on the converted form and on the exact form agree within the noise floor of that metric, i.e. its spread over training seeds. The ranking of the models is the same on both forms, except for pairs of models whose difference is within that floor.
   - We will also score each anchor pair by the frozen pass rule of section 7. This enlarges the conversion check from 10 fresh conventional pairs to 300 pairs of the test split.
3. **A reporting rule.** Every headline result is given three ways: on all test, on the ENCODE and EpiATLAS test subset, and on the anchor set in both forms. A claim that holds on converted tracks only is not made.

| assay | test, ChIP-Atlas | test, ENCODE + EpiATLAS | anchor experiments |
|---|---|---|---|
| H3K4me1 | 718 | 141 | 20 |
| H3K4me3 | 1,250 | 143 | 20 |
| H3K27ac | 1,301 | 149 | 20 |
| H3K27me3 | 841 | 145 | 20 |
| H3K36me3 | 234 | 139 | 20 |
| H3K9me3 | 472 | 139 | 20 |
| CTCF | 179 | 68 | 20 |
| H3K4me2 | 158 | 3 | 40 |
| H3K9ac | 142 | 3 | 40 |
| H3K79me2 | 57 | 0 | 40 |
| POLR2A | 115 | 0 | 40 |
| **all 11** | **5,467** | **930** | **300** |

The test counts are from section 3. The anchor experiments are 5.5% of the ChIP-Atlas ChIP-seq test measurements of these assays.

**Result of the source-detection test** (2026-12-18; SRCDET). The test used the 22 main pairs of the conversion check: conventional ChIP-seq with a sound reference, 13 single-end and 9 paired-end. Each track was cut into windows of 2.5 kb (100 bins) and 25 kb (1,000 bins), and each window was described by shape features with the mean removed (normalized features). A logistic-regression classifier was validated leave-one-pair-out, i.e. it never saw the experiment that it scored. The main comparison is the real ChIP-Atlas track through the recipe (track 3) against the ENCODE reference thinned to the same depth. AUC, the area under the ROC curve, is the chance that a converted window outranks a reference window; 0.5 is chance.

| comparison | pairs | AUC, 2.5 kb windows | AUC, 25 kb windows |
|---|---|---|---|
| control: one half of the reference reads against the other half | 22 | 0.499 | 0.498 |
| main: converted track against reference, all pairs | 22 | 0.555 | 0.622 |
| main, single-end pairs | 13 | 0.528 | 0.565 |
| main, paired-end pairs | 9 | 0.681 | 0.872 |
| conversion alone: our BAM through the recipe (track 2) against reference | 22 | 0.551 | 0.604 |
| pipeline alone: track 3 against track 2 | 22 | 0.521 | 0.558 |
| scale: paired-end against single-end ENCODE references | 22 | 0.716 | 0.890 |
| scale: two ENCODE experiments of one assay, inside one pair | 28 couples | 0.968 | 1.000 |

Each value is a median AUC over held-out pairs (`conversion_check/results/srcdet_auc_summary.tsv`, `srcdet_auc_lopo.tsv`), except the two scale rows. The paired-end against single-end row is a pooled AUC over all 22 references (`srcdet_layout.tsv`). The two-experiment row is trained and tested inside one couple, on two halves of the chromosomes (`srcdet_within.tsv`), so it is an upper bound.

- **A trace exists, and it is mostly in paired-end data.** On single-end pairs the AUC is 0.528 and 0.565, near the control. On paired-end pairs it is 0.681 and 0.872. The paired-end value is of the same size as the difference between paired-end and single-end ENCODE references, 0.716 and 0.890, a processing difference that training already holds.
- **The trace comes from the count-space conversion.** The conversion alone gives nearly the same AUC as the main comparison. The ChIP-Atlas pipeline alone gives 0.521 and 0.558. Depth is not the tell: against the full-depth reference, the AUC was 0.556 and 0.623.
- **The paired-end signature** (25 kb windows, Cohen's d, i.e. the mean difference over the pooled standard deviation). The share of odd bin values among nonzero bins rose from 0.478 to 0.536 (d 2.00, higher in 8 of 9 paired-end pairs). The share of zero bins fell from 0.172 to 0.122 (d -0.61, lower in 9 of 9). In single-end pairs, the one consistent sign is a small loss of autocorrelation at a lag of 7 bins, about one fragment length (d -0.20, 13 of 13 pairs).
- **The cause.** The reference extends each of the two mates of a fragment by d. When the fragment length is close to d, the two boxes nearly coincide, so the counts move in steps of 2. The recipe of ruling 20 decoded the two mates as independent reads and gave each its own strand, so this mate coupling was lost. The mechanism was first inferred from the features. The cause test of section 7 (item 9) then confirmed it on 2 of 3 paired-end pairs.
- **Whole chromosomes.** With one feature vector per chromosome, the main median AUC was 0.756, and the pipeline-only comparison 0.773 (`srcdet_chrom_auc.tsv`). By layout, the median was 0.991 for the 9 paired-end pairs and 0.715 for the 13 single-end pairs (recomputed from the same table; SRCDET quoted 0.975 and 0.739, and MATEFIX rounds the first to 0.990). At this level the ChIP-Atlas read set also separates, through a small excess of mass near the near-repeat mask.

Ruling 28 followed from this result. It reopened the recipe for paired-end data, and the mate-aware step of section 6 is the fix.

**Result after the mate-aware step** (2026-12-19; MATEFIX, section 5; `conversion_check/results/matefix_srcdet_auc.tsv`, `matefix_srcdet_chrom.tsv`). The code and the pairs of the test did not change. The 12 paired-end pairs were rebuilt with the revised recipe. The 15 single-end pairs kept their tracks, which are bit-identical. The classifier was then trained again on all main pairs. Median AUC over held-out pairs, normalized features, logistic regression:

| comparison | layout | before: 2.5 kb / 25 kb windows | after: 2.5 kb / 25 kb windows | before: whole chromosomes | after: whole chromosomes |
|---|---|---|---|---|---|
| main: converted track against reference | paired-end, 9 pairs | 0.681 / 0.872 | 0.512 / 0.521 | 0.991 | 0.437 |
| main: converted track against reference | single-end, 13 pairs | 0.528 / 0.565 | 0.548 / 0.628 | 0.715 | 0.741 |
| conversion alone: track 2 against reference | paired-end | 0.682 / 0.889 | 0.500 / 0.505 | 0.958 | 0.752 |
| pipeline alone: track 3 against track 2 | paired-end | 0.530 / 0.580 | 0.534 / 0.574 | 0.813 | 0.836 |
| control: one half against the other | all | 0.499 / 0.499 | 0.499 / 0.499 | 0.497 | 0.497 |

- **The paired-end trace fell to near chance** at the level that the test can see: 0.512 and 0.521 at the two window sizes, and 0.437 for whole chromosomes. A second classifier (shrinkage linear discriminant analysis) gave 0.507 and 0.473. The excess share of odd bin values fell by 81% (0.057 to 0.011 at 25 kb windows), and the deficit of zero bins by about half (0.046 to 0.023). Per pair at 25 kb windows, the AUC fell from 0.55 to 0.98 before to 0.44 to 0.67 after.
- **A residual paired-end trace remains** in the zero share (half of the deficit), and on one H3K27ac pair (0.67 at 25 kb windows).
- **The single-end AUC rose although no single-end track changed** (0.565 to 0.628 at 25 kb windows). The classifier is trained on all main pairs. With the paired-end trace gone, it fits the single-end trace, a small loss of autocorrelation near one fragment length. The single-end trace is therefore larger than the first test showed. The fix did not cause it, and it was not examined.
- **The three Mint-ChIP-seq pairs stayed detectable** (0.72 to 0.80 at 25 kb windows). They are out of scope (ruling 20).

**Per-pair scores of the third fresh batch** (MATEFIX, section 6; `conversion_check/results/matefix_fresh3_srcdet.tsv`). The classifier was trained on all 22 main pairs after the fix. These pairs were built only with the revised recipe, so they have no score before the fix.

| fresh pair | converted track against reference: 2.5 kb / 25 kb windows | conversion alone: 2.5 kb / 25 kb windows |
|---|---|---|
| CTCF, paired-end | 0.51 / 0.77 | 0.51 / 0.74 |
| POLR2A, paired-end | 0.86 / 0.92 | 0.85 / 0.89 |
| H3K27ac, paired-end | 0.55 / 0.56 | 0.55 / 0.57 |
| H3K27ac, paired-end | 0.49 / 0.53 | 0.47 / 0.49 |
| H3K4me3, single-end | 0.61 / 0.78 | 0.61 / 0.79 |

The two H3K27ac pairs are near chance. The POLR2A pair stays detectable, because few of its reads were paired (known limit 1, section 7). The CTCF pair has the opposite sign of the old trace: its share of odd values is below that of the reference (0.488 against 0.519 at 25 kb windows).

**Not checked.** Whether the trace changes the results of a trained model; the AUC is only the upper limit of what a separate classifier finds. Input controls, ATAC-seq and DNase-seq, single-end reads of 100 bp or longer, and the "other mark" class (no pair). Two experiments of the same cell type (no two pairs share one). Windows other than 2.5 kb and 25 kb, and nonlinear classifiers. The anchor set (safeguard 2) and the quality-control score per converted track (section 14) are the guards for these gaps.

**Correction.** The earlier "run type" effect sizes are duplicate-removal effects for histone marks. Single-end duplicate removal keys on strand and 5' position, so it saturates in dense peaks. Paired-end removal keys on both mate positions. On 6 histone tracks, paired-end data with its own rule equaled single-end data with removal off within 0.04 log2 of peak height. Switching the single-end rule off moved H3K4me3 by 1.33 log2. For the one DNase-seq track, 0.70 log2 is unassigned. No ATAC-seq track has the arms (B1, sections 0 to 2).

## 9. Augmentation (ruling 10): rules first, views on proof

A **view** is an extra measurement made from the same reads with one covariate changed. A **fixed rule** is a formula in the architecture or in the counting convention.

| covariate | shift, train to test | handling in version 1 | evidence and limit (A3, sections 1 and 2) |
|---|---|---|---|
| depth | three sources: median 33.9 to 35.5 million reads; ENCODE: 45.1 to 81.4 | fixed rule, built: an offset on the input and on the predicted mean | the model followed a depth change on 16 of 16 targets; thinning cannot make deeper libraries |
| duplicate removal by the single-end rule | paired-end 21.9% to 46.9%; ENCODE: 12.7% to 72.1% | histone marks: fixed rule, the collision formula, kept fraction (1 - e^-rho) / rho, with rho the read density at removal. DNase-seq and ATAC-seq: decided by the 2 x 2 experiment | the formula gave 98% of the H3K4me3 effect from true counts; inside the small model it gave 51% for H3K4me3 and 0% for DNase-seq; it needs a PCR duplication factor per library |
| read length | 36 bp or less: 30.8% to 3.2% | fixed rule: the counting convention, plus a mappability input | a crop left coverage per read unchanged (ratio 0.997 to 1.007); the mappability input is untested in the model |
| MAPQ filter, extension, aligner | ChIP-Atlas pipeline share: 45% of train, 81% of test | the recipe, the pipeline covariate, and the natural pairs | no formula exists for the MAPQ filter; the near-repeat mask of the recipe removes its main effect (section 7) |
| library strength | not measured | none | a 2.5-fold spread inside an assay; no recorded covariate predicts it |
| lab, platform | new labs map to "unknown" | recorded only | no data can teach an unseen lab |
| donor | not a model covariate (ruling 15) | stored in the metadata as a grouping key only: for the cap (section 4) and for noise-floor pairs (section 5a) | donor is biology, and an unseen donor has no learned value, so the covariate cannot help on a new cell type |

**Covariates to record**, beside run type: the duplicate-removal rule (single-end position, paired-end fragment, `samtools rmdup`, off) and the read count before removal (B1, section 5). Donor leaves the covariates given to the model (ruling 15). It stays in the stored metadata as a grouping key.

**Views and their cost** (A3, section 3). The read-level views need reads, so they are built on ENCODE and EpiATLAS measurements. The counts are for the 5,392 measurements of the 2026-12-04 build list; they were not recomputed for the 5,972 of section 5. A ChIP-Atlas bigWig allows depth thinning only; its cost was not measured. [m] is measured, [d] derived, [a] assumed.

| view | status in version 1 | applies to | job-hours each | total job-hours | extra download |
|---|---|---|---|---|---|
| pseudoreplicate halves | built on every ENCODE and EpiATLAS measurement | 5,392 | 0.075 [m] | 404 [d] | 0 |
| depth thinning to 50%, 25%, 10% | built on every one | 5,392 | 0.052 for all three [m] | 280 [d] | 0 |
| control mixing 25%, 50% | built, ChIP-seq only | 4,097 [m] | 0.07 [m, 16 units] | 287 [d] | 0 |
| ChIP-Atlas and ENCODE natural pairs | built after the conversion check passes, as pipeline counterfactuals | 10,742 with a BAM-backed copy in the pool | under 0.1 core-hour [m, one file] | under 270 [d] | 1.3 TB [d] |
| paired-end to single-end | DNase-seq and ATAC-seq only, and only on proof | 1,787 over all assays [m]; the accessibility subset not measured | 0.84 per replicate [m, 2 replicates] | 1,501 over all assays [d] | at least 7.7 TB [d] |
| crop to 36 bp, 50 bp | not built | 6,660 builds [m] | not measured | bound 6,660 [a] | 0 |
| no duplicate removal | not built | 1,041 [m] | 0.912 [m] | 949 [d] | unfiltered BAMs |
| MAPQ 0 | not built | 539 [m] | 1.108 [m] | 597 [d] | unfiltered BAMs |
| sum of the four built rows | | | | under 404 + 280 + 287 + 270 = 1,241 [d] | 1.3 TB [d] |

**Training rule.** A view and its source come from disjoint halves of the reads. Views that share reads made the model copy its input. With two views at 48% of the training rows, the gap-closed score, a measure of covariate correction, fell from 0.377 to 0.018 (A3, section 0).

**The 2 x 2 experiment** (B1, section 4). Its pass rule is frozen as written below (ruling 27). The experiment is a step of the build plan, and it runs before any view of this kind is built.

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

**Two evidence gaps.** Both are open evidence gaps, and neither blocks the build plan.
1. No experiment has tested whether the weight of a view matters or only its presence. The evidence points both ways: a synthetic-data share sweep was flat from 0.10 to 0.39, and the copy harm grew with the share. The cheapest test is 3 shares x 3 seeds = 9 small-model trainings (A3, section 4). This gap is open.
2. Library strength, i.e. how far the peaks of a library rise above its background, is the dominant unpredictable factor. Views cannot teach it, because no recorded covariate carries it at test time.

## 10. Costs

| item | cost | source |
|---|---|---|
| ENCODE + EpiATLAS, view list of 2026-12-04 | 1.49 to 1.56 job-hours per measurement; 8,080 to 8,450 job-hours for 5,420 measurements; download 30.13 TB. For the 5,972 measurements of section 5: not recomputed | R4, section 2 |
| the same under ruling 10 | 1.49 - 0.179 (no duplicate removal, MAPQ 0) - 0.271 (paired-end to single-end, until proof) = 1.04 job-hours per measurement; about 5,640 job-hours [d]. Download: not recomputed | R4, section 2 |
| the mirror of the ChIP-Atlas bigWig files (a step of the build plan) | about 120 MB per experiment [one file measured; R1]. The 34 ChIP-Atlas bigWig files of the conversion check were 123 to 881 MB, median 425 MB [m; ENCODE-linked experiments, not a random sample]; 12,255 in-scope experiments x 425 MB = about 5.2 TB [d]; under 0.1 core-hour each to read | R1, section 4; R6, section 2; column `ca_bw_bytes` of `conversion_check/results/dev_pairs.tsv`, `heldout_list.tsv`, `fresh_list.tsv`, `fresh2_list.tsv`, `matefix_fresh3_pairs.tsv`, `matefix_control_pairs.tsv` |
| the recipe on the 10,941 ChIP-Atlas ChIP-seq and control measurements (10,935 after the drop of section 4) | 241 to 325 s of wall time per bigWig on one core, 9.5 to 9.6 GB of memory [m, without the near-repeat mask and without the mate-aware step]; 10,941 x 241 to 325 s = about 730 to 990 core-hours [d] | REPORT, "Cost per bigWig" |
| the fragment length per experiment, the same measurements (ruling 25: cross-correlation of the first 5 million reads, MACS2 fallback) | 478 to 1,089 s of wall time per experiment on 16 CPUs [m, 6 experiments]; for about 11,000 tracks, about 2.3 TB streamed and not stored, and 6,500 to 29,000 core-hours, depending on how the jobs are packed [d] | FRESH, section 6; FRAGLEN, section 9 |
| ChIP-Atlas ATAC-seq and DNase-seq from FASTQ (ruling 17) | 225 measurements, 847 GB of FASTQ. Measured on 3 paired-end ATAC-seq experiments; projected: 527 hours of 8-core jobs, i.e. 4,219 core-hours, of which the download is 235 hours; longest job 16.3 hours; queue wait median 22 min. Not measured: the items of section 7 | R7 |
| the anchor set of rulings 21 and 26: 300 ChIP-Atlas ChIP-seq test experiments aligned from FASTQ (section 8) | alignment and filters: 13 min 19 s to 39 min 56 s of wall time per experiment on 16 CPUs, i.e. 3.6 to 10.6 core-hours [m, 4 ChIP-seq experiments on Fir]; for 300 experiments about 1,100 to 3,200 core-hours [d]. FASTQ: 1.3 to 4.9 GB per experiment [m]; for 300 about 0.4 to 1.5 TB [d]. Not measured: the download inside compute jobs (the four FASTQ files were fetched on the login node, because the ENA connection dropped in compute jobs), and the step from BAM to the count track | CAONLY, "Cost" and "Failed attempts" |
| the conversion check | done (2026-12-18; third round 2026-12-19). For the first fresh batch and the spent pairs, 40 to 46 min per pair on 40 CPUs held for 86 to 96 GB of memory. The run time of the third round is not reported | FRESH, section 6; MATEFIX |
| the source-detection test | done (2026-12-18; rerun 2026-12-19). Rebuild of the arrays of 27 pairs: 26 to 44 min per pair on 30 CPUs and 120 GB; 61 GB of arrays kept on Fir | SRCDET, sections 3.2 and 9; MATEFIX, section 5 |
| full ENCODE pipeline from FASTQ | median 13.4 hours, maximum 30.6 hours, of pipeline-leader wall time per experiment; about 22 GB of FASTQ | `cruxvault/tasks/t111_re_run_the_48_eic_blind_tracks_pair.md`, lines 56 to 57 |

The 13.4 hour median was measured on 50 leader jobs and is wall time. Max 28 multiplies 17,735 x 13.4 and calls the product "core-hours" in error (R1, section 4).

5,421 (the scope capped over all dates), 5,392 (its build list) and 5,420 (the budget basis) name nearly the same set (R4, sections 2 and 5).

Not measured: (1) the core-hours of a full ENCODE pipeline run from FASTQ; (2) the cost of each competitor on the full corpus; (3) for the 10,941 ChIP-Atlas ChIP-seq and control measurements, the recipe run time with the near-repeat mask and the mate-aware step, the ENA stream rate at full scale, and the share of streams that fail; (4) for the FASTQ route of ruling 17, the queue wait and the download rate at 225 jobs, single-end and DNase-seq runs, and the step from BAM to the count track.

## 11. What the dates mean

ENCODE dates are submission dates. All other dates are public-release dates, which lag production by months to more than a year (R3; Max 28, section 3). The dates order data by year and not by month. 15,014 ChIP-Atlas panel experiments have no GEO date (R3); 777 of them are in scope (R6). ENCODE ends on 2022-11-23 and EpiATLAS on 2020-09-01. From 2023 on, every measurement is a ChIP-Atlas track (R6, section 6).

## 12. Leak checks

| model | status | source |
|---|---|---|
| sequence encoder of the settled design (Nucleotide Transformer v2) | trained on genomes and no tracks; no leak. Flashzoi is an ablation arm only | R2, section 1 |
| Borzoi family (Enformer, Borzoi, Flashzoi) | checked by ENCODE accession join, with the date as the fallback (agent decision). The 2018-07-12 date holds for ChIP-seq and DNase-seq only. 159 GEO ChIP, 10 GEO ATAC and 222 single-nucleus ATAC targets have no ENCODE accession; their overlap with ChIP-Atlas is a join of the redraw in the build plan (section 14) | R2 |
| AlphaGenome | not done. No date cutoff is documented, and its track lists were not obtained. Until the lists are joined, a comparison on the test set is not prospective | R2, section 4 |

## 13. What this file supersedes, and what stays

| in `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/` | status |
|---|---|
| the similarity-group split with its two test sets, and the balance rule (SPEC, section 6; old DECISIONS rows 13 to 15 and A1) | superseded by rulings 3 and 4 |
| the view list of 2026-12-04 (old DECISIONS rows 3 to 5; SPEC, section 3) | superseded by ruling 10 |
| "ChIP-Atlas: none in this build" (old DECISIONS row 9); the rule that processed signal does not qualify (SPEC, section 2) | superseded by ruling 5 for ChIP-Atlas ChIP-seq bigWigs, and by ruling 17 for ChIP-Atlas ATAC-seq and DNase-seq from FASTQ |
| `BACKGROUND.md` line 54, "ChIP-Atlas holds p-values only" | wrong (R1, section 1) |
| the pick rule of the cap (spread over lab, run type, read length, donor and source) | superseded by ruling 14 |
| the count convention (SPEC, section 4); released BAMs as the base for ENCODE and EpiATLAS; the cap of 3; the scope rule of 3 or more panel assays; the view constraints (old DECISIONS row 6); the reproducibility design (DESIGN, sections 2 and 3) | unchanged |

## 14. What comes next (ruling 23)

The work has three stages, in order.

1. **This file is final.** No item is pending (ruling 29).
2. **A build plan.** It fixes the clusters (Nibi, Fir, Solar, or a parallel build that is merged), the steps, the checkpoints, the time estimates, the verification, and the quality control. It orders at least these steps:
   - mirror the 12,255 in-scope ChIP-Atlas bigWig files, before ChIP-Atlas archives them;
   - run the pilot of requirement (c) below, with the control pairs of requirement (d), before any step at full scale;
   - compute the fragment length per experiment (ruling 25), and convert the 10,935 kept ChIP-Atlas ChIP-seq and control tracks by the recipe, i.e. the 10,941 of R6 without the 6 tracks of section 4, dropping any track that is identified as Mint-ChIP-seq;
   - align the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ (ruling 17);
   - run the 2 x 2 run-type experiment under its frozen pass rule (ruling 27);
   - join the dates into our catalogue, harmonize the cell-state names across the three sources, and apply the redundancy rule;
   - redraw the split by date, with the cap inside each band and with the dropped tracks removed, and run both leak joins;
   - draw the 300 anchor experiments (ruling 26), align them from FASTQ, and score each anchor pair by the frozen pass rule;
   - build the corpus.
3. **Execution of the build plan.**

No large download, file processing or build step starts before the build plan is written.

### Requirements on the build plan (rulings 23, 29 and 30)

The build plan must hold these items. Each one answers a known limit of section 7 or a ruling.

| | requirement | answers |
|---|---|---|
| (a) | **A quality-control score per converted track:** the source-detection score and the background ratio. The thresholds are fixed before the pilot, and the plan says what happens to a track that fails them. | ruling 29; known limits 1, 2 and 5 |
| (b) | **A retry rule for failed fragment-length streams**, and a log of the method that gave each track its fragment length (stream and cross-correlation, or the fallback model, with the reason). | ruling 29; known limit 4 |
| (c) | **A pilot of about 100 tracks before full scale**, spread over assay, layout (single-end and paired-end) and read length. It measures the rates of the table below and applies (a) and (b). | ruling 29 |
| (d) | **About 10 input-control pairs in the pilot**, scored with a rule made for controls: the background ratio and the genome-wide correlation against the ENCODE copy. The rule is fixed before the pilot. | ruling 30; known limit 3 |
| (e) | **The anchor set of 300 test experiments**, aligned from FASTQ and scored on both forms, and the three-way report of every headline result (section 8). | rulings 21 and 26 |
| (f) | **The 2 x 2 run-type experiment** under its frozen pass rule (section 9). | ruling 27 |
| (g) | **The alignment of the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements** from FASTQ (section 7). | ruling 17 |

**Measured rates for the build plan.** [m] is measured, [d] derived. A rate that was not measured is marked so.

| rate | value | source |
|---|---|---|
| alignment from FASTQ with the ENCODE read filters, ChIP-seq (the anchor set) | 13 min 19 s to 39 min 56 s per experiment on 16 CPUs, i.e. 3.6 to 10.6 core-hours; FASTQ 1.3 to 4.9 GB [m, 4 experiments on Fir]. The download inside compute jobs was not measured | CAONLY |
| alignment from FASTQ, ATAC-seq (the 225 measurements) | 33 min, 1 h 42 min and 5 h 58 min per experiment on 8 cores, download included [m, 3 paired-end experiments on Fir]. Single-end and DNase-seq runs were not measured | R7 |
| queue wait of our CPU jobs on Fir | median 22 min over the 14 days before 2026-12-16 [m]. The wait at full scale was not measured | R7 |
| fragment-length step per experiment | 478 to 1,089 s of wall time on 16 CPUs (median 729 s) [m, 6 experiments]; 131 to 326 MB of read 1 streamed [m, same 6]; 97 to 450 MB over 49 experiments [m] | FRESH, section 6; FRAGLEN, section 9 |
| fragment-length streams that failed or stopped early | 7 of the 11 experiments of the third round took the fallback d [m] | MATEFIX, sections 6, 7 and 9 |
| the recipe on one bigWig (production) | 241 to 325 s on one core, 9.5 to 9.6 GB [m, without the near-repeat mask and without the mate-aware step]. The time with both was not measured | REPORT, "Cost per bigWig" |
| conversion-check job per pair (three tracks, the floor and the metrics) | 40 to 46 min on 40 CPUs, 86 to 96 GB [m]. Production does not run the check. The third-round jobs were not timed in MATEFIX | FRESH, section 6 |
| ChIP-Atlas bigWig size | 123 to 881 MB, median 425 MB [m, the 34 bigWig files of the conversion check; not a random sample]; one earlier file was about 120 MB | section 10 |
| size of our count track per measurement | not measured | none |

## 15. The PI's questions (`zero.md`)

| question | answer | section |
|---|---|---|
| How many assay types? | 15 plus control. 13 are testable with the three sources; H2AFZ and H4K20me1 are train-only. | 3 |
| What cutoff? | Train before 2018-07-12; validation to 2020-01-01; test after. | 5 |
| ATAC-seq on both sides? | Yes: 73 train, 64 validation, 245 test measurements over the three sources. | 3 |
| H4K20me1: leave it out? | It stays. It is train-only: the three sources hold 8 test measurements in 4 units. | 3 |
| Cell states that cross the cutoff? | Split by track date, with three reporting strata. | 5 |
| How big are train, validation and test? | 908 / 15 / 7,376, 353 / 14 / 1,996 and 1,192 / 15 / 7,766 units / assay types / measurements over the three sources. Units are 283, 96, 110 cell types plus 625, 257, 1,082 ChIP-Atlas cell states. | 5 |
| Which measurements does the cap of 3 keep? | Same donor, technical contrast: pairs of one donor that differ in run type, read length or depth come first. In train, 168 groups hold such a pair, and the rule keeps all 168 (the earlier rule kept 118). The cap drops 4,181 of 8,232 ENCODE and EpiATLAS training measurements; ruling 24 confirmed it. | 4, 5a |
| Is donor a model covariate? | No. It is a grouping key for the cap and for noise-floor pairs only. | 9 |
| Is the same experiment counted twice? | No. One measurement per set of reads; 12,382 ChIP-Atlas experiments were removed. | 4a |
| Do we augment, and how much? | Rules first, views on proof: 3 fixed rules, 3 read-level views on every measurement that has reads (ENCODE, EpiATLAS), and the natural pairs. | 9 |
| Does the weight of a view matter, or only its presence? | Not tested. 9 small trainings would test it. | 9 |
| Does ChIP-Atlas have p-values or counts? | Neither. It has reads-per-million coverage, which de-normalizes to integer coverage. | 6, 7 |
| Cost of measurements and augmentations? | About 1.04 job-hours per measurement under ruling 10; views in section 9. Aligning the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ: about 4,200 core-hours. Competitor cost: not measured. | 7, 9, 10 |
| A test set the sequence encoder did not see? | The settled encoder saw no tracks. The Borzoi family is checked by accession join. AlphaGenome track lists were not obtained; this is an open evidence gap. | 12 |
| Final assay list, two iterations? | Version 1 is the core panel. Version 2 adds low-coverage targets later. | 2, 3 |
| A chronological train, validation, test split? | Yes, with no exception so far. | 5 |
| ChIP-Atlas format and compatibility? | ChIP-seq: bigWig, converted to the fragment-extended pileup by the recipe. The conversion check passed for conventional ChIP-seq: 9 of 10 fresh held-out pairs under ruling 20, and 13 of 15 over three fresh batches. The recipe has a mate-aware step for paired-end ChIP-seq (ruling 29). Mint-ChIP-seq is out of scope, and none was found among the kept measurements. The known limits and the gates of the build plan are in sections 7 and 14. The large download is a step of the build plan. ATAC-seq and DNase-seq: aligned by us from FASTQ, because ChIP-Atlas mapped only about half of their reads. | 6, 7 |
| Can a trace of the conversion confound train and test? | The conversion check alone cannot exclude it. The source-detection test found a small trace in single-end data (AUC 0.528 and 0.565) and a larger one in paired-end data (0.681 and 0.872). The mate-aware step of ruling 29 lowered the paired-end trace to 0.512 and 0.521; a trace remains in some experiments, and the build plan scores each converted track (section 14). Ruling 21 also adds an anchor set of 300 test experiments in both forms (ruling 26) and a three-way report of every headline result. | 7, 8 |

## 16. Evidence

The reports and scripts are in `cruxvault/INSTRUCTIONS/Epi4D/evidence/`. They were copied there from the session of 2026-12-16.

| short name | file | holds |
|---|---|---|
| R1 | `evidence/R1_chipatlas.md` | ChIP-Atlas format, pipeline, links to ENCODE, archive plan |
| R2 | `evidence/R2_seq_encoder.md` | training targets of the sequence models |
| R3 | `evidence/R3_time_split.md` | the candidate cutoffs, the dates, the counts before the redundancy rule and with the cap over all dates |
| R4 | `evidence/R4_costs.md` | pilot view costs, the build budget, storage and download rates (sections 2 and 6), the view-emulation gates that never ran (section 4) |
| R5 | `evidence/R5_panel_split_aug.md` | panel counts, the superseded split, earlier view results |
| R6 | `evidence/R6_three_source_split.md`; script `evidence/scripts/three_source_split.py`; tables in `evidence/tables/` | the split of the three sources under one set of rules: redundancy, scope, cap and the rule that chooses the kept measurements (section 3a), sizes, strata, processing shift, and the tables for the data-matrix figure |
| R7 | `evidence/R7_fastq_alignment_timing.md`; script `evidence/scripts/fastq_align_timing.sbatch`; tables `evidence/tables/R7_*.tsv` | the measured Fir cost of aligning ChIP-Atlas ATAC-seq and DNase-seq from FASTQ, the projection to the 225 measurements, and what was not measured |
| REPORT, METHODS | `conversion_check/REPORT.md`, `conversion_check/METHODS.md`; tables in `conversion_check/results/` | the results of the conversion check (development, held-out, the first two fresh batches), the frozen recipe (METHODS, section 3, revision of 2026-12-19), the recipe cost per bigWig, and the ChIP-Atlas mapping rates of the development pairs |
| DIAGNOSIS | `conversion_check/DIAGNOSIS.md`; `results/before_after_mask_gw.tsv` | the cause of the held-out fails (reads of low mapping quality in repeats) and the near-repeat mask |
| FRAGLEN | `conversion_check/FRAGLEN.md` | the fragment length per experiment: established tools, the routes, their accuracy, the tolerance, and the cost at scale |
| CAONLY | `conversion_check/HELDOUT_CAONLY.md`; `results/caonly_aln_<SRX>.txt` | the four held-out ChIP-Atlas-only experiments: our alignment from FASTQ with the ENCODE read filters, and its measured cost on Fir |
| FRESH | `conversion_check/FRESH.md`; `results/fresh_verdict.tsv`, `results/fresh_step0_verdict.tsv` | the first fresh held-out batch, the 14 spent pairs, the defective reference, the decoder fault, and the cost per experiment |
| SRCDET | `conversion_check/SOURCE_DETECTION.md`; tables `conversion_check/results/srcdet_*.tsv` | the source-detection test of ruling 21: design, AUC per comparison, the features that carry the trace, and what was not checked |
| MATEFIX | `conversion_check/MATEFIX.md`; tables `conversion_check/results/matefix_*.tsv` | the cause test of the paired-end trace, the design of the mate-aware step, the regression on the spent pairs, the source-detection rerun, the third fresh batch, and the checks of input controls and strongly variable read length |
| FRESH2 | `conversion_check/FRESH2.md`; `results/fresh2_verdict.tsv`, `results/fresh2_regress.tsv` | the second fresh held-out batch, the decoder span from the coverage, the regression on the 20 spent pairs, and the Mint-ChIP-seq and read-length counts among the kept measurements |
| A1, A2 | `evidence/A1_covariates_repo.md`, `evidence/A2_covariates_max.md` | sources for the covariate evidence, ours and Max's |
| A3 | `evidence/A3_covariate_value_ttc.md` | covariate value, handling class, view costs, the packages not chosen (section 4) |
| B1 | `evidence/B1_runtype_vs_dedup.md` | run type against duplicate removal; the arms and file names (section 1.1); the 2 x 2 design and the Nibi cache risk for its re-runs (section 4) |
| B2 | `evidence/B2_count_space.md`; simulation in `evidence/scripts/count_space_sim.py` | count-space definitions; the recipe, its decoder for reads of another span and its failure cases (section 2); the recipe-check design |
| within-group covariates | script `evidence/scripts/within_pair_covariates.py`; tables `evidence/tables/within_pair_covariates.tsv`, `evidence/tables/within_pair_patterns.tsv` and `evidence/tables/within_pair_clean_pairs.tsv` | the covariates that differ between kept measurements of one unit and assay, in train and over all splits; the clean pairs and noise-floor pairs per split under the earlier and the new cap rule (section 5a) |
| check script | `evidence/scripts/vision_check.py` | recomputed the ENCODE + EpiATLAS sizes with the cap over all dates (superseded by R6) |
| Max 28 | `report.md` of sprint `28_2026-12-09_epi4d_split`, repo `mlibbrecht/01_2026-10-19_research`, `projects/03_2026-10-20_epi_imputation/sprints/` | the time-split proposal and the ChIP-Atlas survey |
| SPEC, DESIGN, BACKGROUND, old DECISIONS | `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/` | the record of 2026-12-01 to 2026-12-04 |
