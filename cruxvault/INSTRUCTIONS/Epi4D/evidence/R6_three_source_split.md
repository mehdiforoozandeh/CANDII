# R6: the Epi4D split with three equal sources

Date: 2026-12-16. Metadata only; no read file and no bigWig was opened.

- **Script.** `evidence/scripts/three_source_split.py`. It wrote every table below to `evidence/tables/`.
- **Inputs.** (1) Our survey table `1_survey_all_experiments.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`, `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/metadata/`): 118,955 ChIP-Atlas experiments with name, assay, study, title, layout, read length and the read-set component, i.e. the set of records that share reads. (2) GEO public dates for 103,878 GEO samples, fetched on 2026-12-16 from NCBI E-utilities with the request of Max's `fetch_dates.py`. (3) The ChIP-Atlas table `experimentList.tab` (Last-Modified 2026-12-05) for read counts. (4) Max's `output/dates/measurement_dates.tsv` (sprint `28_2026-12-09_epi4d_split`): the ENCODE + EpiATLAS pool of 12,140 with dates. (5) Max's `output/chipatlas/states.tsv`, for the check only.
- **Rules, the same for the three sources.** Redundancy: one measurement per set of reads. Scope: a cell state with 3 or more non-control panel assays, counted over all dates. Split: by the date of each experiment; train before 2018-07-12, validation to 2020-01-01, test after. Cap: at most 3 measurements per cell state x assay, inside each band; which 3 are kept follows the rule "same donor, technical contrast" (PI decision 14, section 3a). Undated experiments are left out.
- **Units.** For ENCODE and EpiATLAS the unit is the cell type (normalized name). For ChIP-Atlas the unit is the cell state, i.e. Max's (cell-type name, study, condition) triple parsed from free text. The two units are different, and the names are not harmonized.

## 0. Checks

| check | expected | got |
|---|---|---|
| ChIP-Atlas panel experiments | 115,504 (Max) | 115,504 |
| rebuilt state table against Max's: states; same assay and experiment count; same first date | 31,008 | 31,008; 31,008; 31,008 |
| bulk states with 3+ assays, ENCODE and Roadmap studies removed | 2,014 (R3) | 2,014 |
| those states by band of the first experiment | 627 / 257 / 1,082; 48 undated (R3) | 627 / 257 / 1,082; 48 undated |
| experiments in those states, controls not counted | 3,352 / 1,227 / 5,829 (R3) | 3,352 / 1,227 / 5,829 |
| ENCODE + EpiATLAS pool; dated | 12,140; 11,796 (R3) | 12,140; 11,796 |
| pool per band | 8,232 / 862 / 2,702 (R3) | 8,232 / 862 / 2,702 |
| set capped over all dates, per band | 3,773 / 373 / 994 (R3) | 3,773 / 373 / 994 |
| headline measurement counts by a second method | equal | equal |
| kept per (unit, assay, band): new cap rule, earlier cap rule, min(n, 3) | equal in every group | equal in every group (assertion in the script) |
| headline totals after the change of cap rule | 7,376 / 1,996 / 7,766; 17,138 | 7,376 / 1,996 / 7,766; 17,138 (assertion) |
| clean-pair groups, recounted by a second program | equal | equal (section 3a) |

The second method read the per-experiment tables with the `csv` module and summed min(n, 3) per (unit, assay, band). It gave 4,051 / 601 / 1,320 for ENCODE + EpiATLAS and 3,325 / 1,395 / 6,446 for ChIP-Atlas, the same as the first method (the cap rule `contrast_cap` of the script).

## 1. The redundancy rule

One measurement is kept per set of reads. The BAM-backed copy wins: ENCODE first, then EpiATLAS, then ChIP-Atlas. A ChIP-Atlas experiment that is dropped stays in the calibration set of the conversion check.

**ChIP-Atlas against ENCODE and EpiATLAS.** Two detection methods were used on the 115,504 panel experiments (`R6_redundancy_crosstab.tsv`, `R6_summary.json`).

| | experiments |
|---|---|
| study method: the experiment is in one of the 5 ENCODE or Roadmap GEO studies (PRJNA63443, PRJNA34535, PRJNA63447, PRJNA30709, PRJNA63441) | 11,955 |
| accession method: a read-set link to an ENCODE or EpiATLAS record in our survey, or an ENCODE accession in the title or attributes | 11,804 |
| both methods | 11,377 |
| study method only | 578 |
| accession method only | 427 |
| **removed (either method)** | **12,382** |

- The two methods disagreed on 578 + 427 = 1,005 experiments. The rule removed all of them.
- 11,709 of the 12,382 have a read-set link to ENCODE. 1,758 of those are also linked to EpiATLAS. No experiment is linked to EpiATLAS alone.
- 10,742 link to a record of the 12,140 pool, so a BAM-backed copy is in the dataset. 967 link to an ENCODE or EpiATLAS record outside the pool (no released BAM, or a cell type with fewer than 3 assays). 673 have no read-set link, so no BAM-backed copy was verified. The rule therefore removes 967 + 673 = 1,640 experiments whose reads are in no other part of the dataset. Keeping them is an option for the PI.
- 291 of the removed experiments are also single-cell libraries.
- The accession method changed the scope by 2 cell states: the in-scope count fell from 2,014 (study method alone, R3) to 2,012 (both methods).

**What the methods cannot detect.**
- EpiATLAS data of other consortia. Of 7,764 EpiATLAS records, 1,616 carry a public read accession (SRA run or ENCODE file), and these were linked. The other 6,148 carry EGA or JGA accessions only. All 3,445 BLUEPRINT records are in this group, so a run-accession test is not possible for them. Those reads are under controlled access, and ChIP-Atlas reads public SRA only, so an overlap needs a second, public deposit of the same library. A keyword search of the ChIP-Atlas titles (BLUEPRINT, Roadmap, IHEC, CEEHRC, EpiHK, "reference epigenome") found 5 experiments that the rule kept (study PRJEB1913, a BLUEPRINT deposit). None of the 5 is in scope. A sample-level test (BioSample or donor) was not run: unchecked.
- Re-uploads inside ChIP-Atlas. The survey flagged 1,455 groups of ChIP-Atlas experiments (3,602 experiments) with the same read and base counts (`cruxvault/results/t399/AVAILABILITY.md`, section 2). They are not collapsed here. Collapsing the same-assay groups removes at most 1,658 experiments from all of ChIP-Atlas; the in-scope share was not measured.
- 51 ChIP-Atlas experiments match ENCODE experiments with status "archived". Their read-set links exist only when the survey made them; this was not rechecked.

**ENCODE against EpiATLAS (already in the catalogue).** Records that share reads are one read-set component and count once; ENCODE is kept before EpiATLAS (`tools/epi4d/scope.py`). The pool of 12,140 is after this rule. The earlier audit found 59 probable duplicate pairs between ENCODE and the Roadmap part of EpiATLAS (same donor, ontology term and assay) that the component rule cannot link (R5, line 47). They are still in the pool.

## 2. Scope of ChIP-Atlas after the redundancy rule

| step | count |
|---|---|
| bulk, named, not redundant panel experiments | 68,804 |
| their cell states | 29,559 |
| cell states with 3+ panel assays | 2,012 |
| non-control experiments of those states | 10,798 |
| controls of those states | 1,457, in 995 states |
| in-scope experiments in all | 12,255 |
| cell-type names | 510, in 590 studies |

**Controls.** A control enters when its parsed (cell-type name, study, condition) triple equals an in-scope state. The parser removes the words "input", "IgG", "WCE" and "control" from the title, so a control with the same remaining text lands in the state of its ChIP experiments. 1,021 more controls share the (name, study) of an in-scope state and have another condition text. They are not counted. 432 of the 590 in-scope studies hold any ChIP-Atlas control.

## 3. Split and cap

- **ChIP-Atlas.** 12,255 in-scope experiments: 3,375 train, 1,419 validation, 6,684 test, 777 undated. After the cap inside each band: 3,325 / 1,395 / 6,446 = 11,166. The cap removed 312 experiments (2.7% of the 11,478 dated ones).
- **No ChIP-Atlas state straddles a band.** A state lies inside one study, and the experiments of one study have nearly the same public date (the median date spread inside a state was 0 days; the maximum was 903). The split by experiment date therefore equals the split by state for ChIP-Atlas: 625 / 257 / 1,082 states.
- **ENCODE + EpiATLAS.** The pool per band is 8,232 / 862 / 2,702. With the cap inside each band the set is 4,051 / 601 / 1,320 = 5,972. The cap over all dates gave 3,773 / 373 / 994 = 5,140 (R3). The in-band cap therefore adds 278 / 228 / 326 = 832 measurements.
- ENCODE + EpiATLAS cell types by bands held: train only 178; train + validation + test 44; train + validation 35; train + test 26; test only 24; validation + test 16; validation only 1.

## 3a. Which measurements the cap keeps (PI decisions 14 and 15)

**The rule ("same donor, technical contrast").** A **clean pair** is two measurements of one unit and assay, in one split, from the same known donor, that differ in run type (single-end or paired-end), in read-length bin, or in depth by 2x or more. For a group over the cap, the rule first keeps the same-donor set of up to 3 measurements that holds a clean pair and has the most distinct technical values. Then it fills the remaining picks with the measurements that add a technical value not yet picked. Lab and source are not keys. Donor is a grouping key only, and it is not a model covariate (decision 15). The function is `contrast_cap` in the script; its docstring states the rule with every tie-break.

- **Details.** The technical values are the run type, the read-length bin and the depth bin (factors of 2). Ties go to the larger depth ratio, then to the smallest ids. In the fill step, ties go to a measurement whose donor is already picked, then to the smallest id. A group with no technical difference keeps up to 3 measurements of one donor, i.e. noise-floor pairs. An unknown value never makes a difference, and an unknown donor never forms a clean pair. A pooled donor string ("A;B") counts as its own donor.
- **ChIP-Atlas.** No donor is recorded, and a cell state lies inside one study. The rule therefore uses the technical contrast only: the whole cell state takes the place of one donor.

**Clean pairs, before and after** (`tables/within_pair_clean_pairs.tsv`; ENCODE + EpiATLAS groups of one unit and assay with 2 or more measurements).

| split | groups with 2+ | clean pair in the pool | kept, earlier rule | kept, new rule | groups with a noise-floor pair kept, earlier / new | noise-floor pairs kept, new |
|---|---|---|---|---|---|---|
| train | 1,101 | 168 | 118 | 168 | 136 / 215 | 245 |
| validation | 160 | 5 | 5 | 5 | 24 / 33 | 66 |
| test | 344 | 37 | 35 | 37 | 62 / 95 | 141 |

- The new rule keeps a clean pair in every group whose pool holds one.
- In train, the kept clean pairs differ in run type in 92 groups, in read-length bin in 98 and in depth in 62 (a group can count in more than one).
- **The count quoted in decision 14 (239, 174) counted an unknown run type or read length as a value.** With that definition the counts are 239 in the pool, 174 under the earlier rule and 237 under the new rule. The 2 groups that the new rule does not keep are pairs of a known and an unknown value only (foreskin keratinocyte H3K27me3 and control). In the same definition, 375 groups have no technical difference; with known values only, 542 of 1,101 have none.
- **ChIP-Atlas.** Groups with a technical difference: 150 / 83 / 357 in the pool, 148 / 80 / 351 under the earlier rule, and 150 / 83 / 357 under the new rule (train / validation / test).
- **The cost of the cap.** In train, 476 of 2,245 ENCODE + EpiATLAS groups exceed the cap, and the cap drops 4,181 of the 8,232 measurements. The PI was offered "no cap in training" and did not choose it.
- **Second method.** A separate program (csv module only, metadata from the date table, kept ids from the written tables) recounted every clean-pair and noise-floor number above and got the same values.

## 4. Headline table

Sizes are units / assay types / measurements. Assay counts exclude the control; measurement counts include it. (`R6_headline.tsv`)

| source | train | validation | test |
|---|---|---|---|
| ENCODE | 216 cell types / 15 / 2,651 | 88 / 9 / 519 | 106 / 12 / 1,252 |
| EpiATLAS | 116 cell types / 6 / 1,400 | 9 / 6 / 82 | 4 / 6 / 68 |
| ENCODE + EpiATLAS | 283 cell types / 15 / 4,051 | 96 / 9 / 601 | 110 / 12 / 1,320 |
| ChIP-Atlas | 625 cell states (208 names) / 15 / 3,325 | 257 (91 names) / 14 / 1,395 | 1,082 (299 names) / 14 / 6,446 |
| **all three, plain sum of units** | **908 / 15 / 7,376** | **353 / 14 / 1,996** | **1,192 / 15 / 7,766** |
| all three, cell-type names with exact matches merged | 469 | 182 | 392 |

- The total is 17,138 measurements: 5,972 from ENCODE + EpiATLAS and 11,166 from ChIP-Atlas.
- **The units differ.** "283 cell types" and "625 cell states" are not the same kind of unit. The plain sum adds them. The merged row counts distinct normalized cell-type names over the three sources; it ignores the condition and the study.
- **Name matches.** 39 of the 330 ENCODE + EpiATLAS cell types equal one of the 510 in-scope ChIP-Atlas names after normalization (lower case, letters and digits only). 320 in-scope ChIP-Atlas states and 1,710 kept ChIP-Atlas measurements are under those 39 names. Max counted 95 of 330 against all ChIP-Atlas names (Max 28, section 2); 39 is the count against in-scope names.
- ChIP-Atlas is 83.0% of the test measurements (6,446 of 7,766), 69.9% of validation and 45.1% of train.

## 5. Per assay, split and source

Kept measurements (`R6_per_assay.tsv`). E = ENCODE, P = EpiATLAS, C = ChIP-Atlas. "Test units" counts cell types for E and P and cell states for C. An assay is testable with 10 or more test measurements in 5 or more units.

| assay | train E / P / C | validation E / P / C | test E / P / C | test total | test units, E+P / C | testable, E+P alone | testable, three sources |
|---|---|---|---|---|---|---|---|
| DNase-seq | 241 / 0 / 7 | 123 / 0 / 4 | 114 / 0 / 0 | 114 | 56 / 0 | yes | yes |
| ATAC-seq | 51 / 0 / 22 | 51 / 0 / 13 | 66 / 0 / 179 | 245 | 39 / 103 | yes | yes |
| H3K4me1 | 227 / 197 / 522 | 45 / 12 / 135 | 132 / 9 / 718 | 859 | 78 / 515 | yes | yes |
| H3K4me3 | 291 / 211 / 623 | 46 / 11 / 288 | 134 / 9 / 1,250 | 1,393 | 78 / 925 | yes | yes |
| H3K27ac | 204 / 197 / 620 | 47 / 12 / 276 | 137 / 12 / 1,301 | 1,450 | 82 / 951 | yes | yes |
| H3K27me3 | 231 / 189 / 441 | 36 / 11 / 233 | 136 / 9 / 841 | 986 | 83 / 640 | yes | yes |
| H3K36me3 | 243 / 206 / 185 | 44 / 13 / 52 | 130 / 9 / 234 | 373 | 79 / 163 | yes | yes |
| H3K9me3 | 220 / 193 / 130 | 37 / 12 / 87 | 131 / 8 / 472 | 611 | 79 / 307 | yes | yes |
| CTCF | 198 / 0 / 75 | 26 / 0 / 46 | 68 / 0 / 179 | 247 | 47 / 130 | yes | yes |
| H3K4me2 | 51 / 0 / 127 | 0 / 0 / 17 | 3 / 0 / 158 | 161 | 1 / 119 | no | yes |
| H3K9ac | 98 / 0 / 76 | 0 / 0 / 33 | 3 / 0 / 142 | 145 | 1 / 115 | no | yes |
| H3K79me2 | 49 / 0 / 35 | 0 / 0 / 8 | 0 / 0 / 57 | 57 | 0 / 45 | no | yes |
| POLR2A | 99 / 0 / 103 | 0 / 0 / 26 | 0 / 0 / 115 | 115 | 0 / 79 | no | yes |
| H2AFZ | 51 / 0 / 34 | 0 / 0 / 0 | 0 / 0 / 9 | 9 | 0 / 7 | no | no (9 measurements) |
| H4K20me1 | 42 / 0 / 5 | 0 / 0 / 2 | 3 / 0 / 5 | 8 | 1 / 3 | no | no (8 measurements, 4 units) |
| control | 355 / 207 / 320 | 64 / 11 / 175 | 195 / 12 / 786 | 993 | 100 / 577 | yes | yes |

- **13 of 15 assays are testable with the three sources.** 9 are testable from ENCODE + EpiATLAS alone. ChIP-Atlas makes H3K4me2, H3K9ac, H3K79me2 and POLR2A testable. H2AFZ and H4K20me1 stay below the threshold.
- For H3K4me2, H3K9ac, H3K79me2 and POLR2A, 97% or more of the test measurements are from ChIP-Atlas.
- In validation, H2AFZ has 0 measurements, H4K20me1 has 2 and H3K79me2 has 8.
- ChIP-Atlas adds no DNase-seq to the test set. Its in-scope ATAC-seq is small (179 test measurements), because most ChIP-Atlas ATAC-seq states have fewer than 3 panel assays or are single-cell libraries.

## 6. Per year and source

Kept measurements, in scope and capped (`R6_per_year.tsv`; the counts before the cap are in `R6_per_year_before_cap.tsv`).

| year | ENCODE | EpiATLAS | ChIP-Atlas | total |
|---|---|---|---|---|
| 2009 | 5 | 0 | 8 | 13 |
| 2010 | 428 | 64 | 69 | 561 |
| 2011 | 668 | 43 | 36 | 747 |
| 2012 | 243 | 3 | 97 | 343 |
| 2013 | 271 | 6 | 463 | 740 |
| 2014 | 191 | 41 | 242 | 474 |
| 2015 | 123 | 53 | 417 | 593 |
| 2016 | 390 | 1,015 | 673 | 2,078 |
| 2017 | 277 | 31 | 1,008 | 1,316 |
| 2018 | 118 | 144 | 860 | 1,122 |
| 2019 | 456 | 82 | 847 | 1,385 |
| 2020 | 568 | 68 | 1,602 | 2,238 |
| 2021 | 302 | 0 | 1,718 | 2,020 |
| 2022 | 382 | 0 | 1,184 | 1,566 |
| 2023 | 0 | 0 | 1,011 | 1,011 |
| 2024 | 0 | 0 | 828 | 828 |

ChIP-Atlas holds 78 more kept measurements in 2025 and 25 in 2026. Undated and left out: 92 ENCODE and 252 EpiATLAS experiments of the pool, and 777 in-scope ChIP-Atlas experiments (699 non-control) in 48 states. After 2022 the dataset is ChIP-Atlas only.

## 7. Reporting strata

Non-control kept measurements of validation and test (`R6_strata.tsv`). "Known" means present in train. For the three sources together, a cell type is known when its normalized name is in the train set of any source, and a pair is known when (name, assay) is in the train set of any source.

| split | source | non-control | new cell type (names) | new assay in a known cell type | repeat of a training pair |
|---|---|---|---|---|---|
| validation | ENCODE | 455 | 69 (16) | 74 | 312 |
| validation | EpiATLAS | 71 | 6 (1) | 1 | 64 |
| validation | ChIP-Atlas | 1,220 | 488 (52) | 168 | 564 |
| validation | all three | 1,746 | 563 (69) | 243 | 940 |
| test | ENCODE | 1,057 | 452 (38) | 163 | 442 |
| test | EpiATLAS | 56 | 3 (1) | 15 | 38 |
| test | ChIP-Atlas | 5,660 | 3,080 (218) | 675 | 1,905 |
| test | all three | 6,773 | 3,535 (257) | 853 | 2,385 |

**What the name rule misses for ChIP-Atlas.**
1. Synonyms. "hESC H1" and "H1" are different names, so a known cell type can count as new. The "new cell type" stratum is therefore an upper bound.
2. Conditions. A treated sample of a known cell line counts as known. Of the ChIP-Atlas measurements under a known name, 732 of 732 in validation and 2,580 of 2,580 in test are in a state (name, study, condition) that train does not hold, because no ChIP-Atlas state crosses a band. A "repeat" in ChIP-Atlas is thus a repeat of the cell-type name and the assay, in a new study.
3. The cross-source effect is small. With each source group judged against its own train set only, the ChIP-Atlas test strata were 3,403 / 672 / 1,585 and the ENCODE test strata were 460 / 166 / 431.

## 8. Processing shift

Kept measurements (`R6_processing_shift.tsv`). Layout and read length: ENCODE from the FASTQ records, EpiATLAS from its metadata, ChIP-Atlas from ENA. Reads: for ENCODE and EpiATLAS the `depth_reads` column of the catalogue (known for 32% to 86% of the rows); for ChIP-Atlas the read count of `experimentList.tab` column 8, which is the count before mapping. The two depth columns are not the same quantity.

| split | source | n | paired-end | read length 36 bp or less | median read length | median reads, million |
|---|---|---|---|---|---|---|
| train | ENCODE | 2,651 | 12.7% (22.7% unknown) | 57.0% | 36 | 45.1 |
| train | EpiATLAS | 1,400 | 31.6% | 11.9% | 42 | 30.9 |
| train | ChIP-Atlas | 3,325 | 25.1% | 21.4% | 50 | 32.0 |
| train | all three | 7,376 | 21.9% | 30.8% | 50 | 33.9 |
| validation | ENCODE | 519 | 62.6% | 0.8% | 76 | 137.1 |
| validation | EpiATLAS | 82 | 91.5% | 0.0% | 75 | 66.6 |
| validation | ChIP-Atlas | 1,395 | 23.9% | 4.2% | 65 | 28.6 |
| validation | all three | 1,996 | 36.8% | 3.1% | 71 | 34.2 |
| test | ENCODE | 1,252 | 72.1% | 0.4% | 67 | 81.4 |
| test | EpiATLAS | 68 | 100.0% | 0.0% | 75 | 90.3 |
| test | ChIP-Atlas | 6,446 | 41.5% | 3.8% | 68 | 31.9 |
| test | all three | 7,766 | 46.9% | 3.2% | 67 | 35.5 |

- With the three sources, the paired-end share moves from 21.9% in train to 46.9% in test. For ENCODE alone it moves from 12.7% to 72.1%.
- The median depth is flat with the three sources (33.9 to 35.5 million), because ChIP-Atlas is flat at 28 to 32 million.
- The read-length shift stays: 30.8% of train is at 36 bp or less, against 3.2% of test.
- Not available for ChIP-Atlas: the fragment length (the bigWig has no strand), the read count after the MAPQ filter of our convention (ChIP-Atlas applies none), the lab (the study is a proxy) and the sequencing platform (not parsed).
- The largest processing difference is not in this table: 83% of the test set went through the ChIP-Atlas pipeline and the conversion recipe, against 45% of train.

## 9. Unknowns

1. **Undated.** 15,014 ChIP-Atlas panel experiments have no GEO date; 14,969 of them have no GEO sample (ENA or DDBJ deposits). 777 are in scope. ENA dates were not fetched.
2. **Scope over all dates.** The rule of 3 or more assays was applied over all dates, for every source. No ChIP-Atlas state has fewer than 3 assays inside its band. 85 of 484 ENCODE + EpiATLAS (cell type, band) cells have fewer than 3 non-control assays inside the band.
3. **State parsing.** The condition is the GEO title with name, assay, lab and replicate words removed. Two replicates with different free text become two states, and two conditions with the same remaining text become one. No manual check of the 2,012 states was made. The single-cell flag is a keyword and size rule; AVAILABILITY section 5 calls its keyword count a lower bound.
4. **Controls.** 1,021 controls with another condition text were not assigned. A control shared by several states of one study counts under one state only.
5. **Names.** No harmonization was done. The merged-name totals and the strata change when it is.
6. **Dates.** ENCODE dates are submission dates; ChIP-Atlas and EpiATLAS dates are public-release dates, which lag production. The GEO dates were fetched on 2026-12-16 and reproduced all 31,008 first dates of Max's table of 2026-12-09.
7. **Selection inside the cap.** The count per band does not depend on which 3 experiments are picked. The rows of sections 4 to 8 that split ENCODE from EpiATLAS, and the depth and layout shares, do. The pick follows the rule of section 3a. The cap drops 4,181 of the 8,232 ENCODE + EpiATLAS training measurements. The PI was offered "no cap in training" and did not choose it; this stays open.

## 10. Tables for the data-matrix figure

- `tables/data_matrix.tsv.gz` (gzip, because the plain file is 450 KB): 11,745 rows, one per (unit, assay, split) with at least one kept measurement. Columns: `unit_id` (the cell-type key for ENCODE and EpiATLAS; `CA0000` to `CA2011` for a ChIP-Atlas state), `unit_name`, `source_set` (the sources that contribute, joined by "+"), `assay`, `split`, `n_measurements` (1 to 3, after the cap), `n_before_cap`. An ENCODE + EpiATLAS cell is capped at 3 over both sources together.
- `tables/data_matrix_units.tsv`: 2,288 rows, one per unit (324 cell types with a dated measurement, 1,964 ChIP-Atlas states). Columns: `unit_id`, `unit_name`, `source_group`, `sources`, `name_key` (the normalized cell-type name), `n_assays` (non-control), `has_control`, `n_measurements`, `first_date`, `splits`, `exact_name_match` (the shared name key when a unit of the other source group has it, else empty), `n_matching_units_other_sources`. 37 cell types and 312 states have a match.
- `tables/R6_chipatlas_in_scope_experiments.tsv.gz` and `tables/R6_chipatlas_in_scope_states.tsv.gz`: the 12,255 in-scope ChIP-Atlas experiments with state id, assay, date, band and kept flag. This is the list for the bigWig mirror.
- The full per-experiment tables are in `/private/tmp/claude-501/s/873877945596/scratchpad/three_source/out/` (not in the repository).
