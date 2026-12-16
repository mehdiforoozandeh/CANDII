# R3: a time-based split of Epi4D -- counts per candidate cutoff

Date: 2026-12-16. Scripts: `/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/an.py` (ENCODE + EpiATLAS) and `/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/ca.py` (ChIP-Atlas). Inputs are in `/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/data/`.

## Sources and ground truth

- **Date table.** `output/dates/measurement_dates.tsv` of Max's sprint 28 (repo `mlibbrecht/01_2026-10-19_research`, `projects/03_2026-10-20_epi_imputation/sprints/28_2026-12-09_epi4d_split/`). It has 12,140 rows, one per experiment of the pre-cap pool. Columns used: `source`, `exp_id`, `cell_key` (cell type), `assay`, `layout`, `read_length`, `depth_reads`, `date`, `date_kind`, `in_epi4d`.
- **Verified.** 11,796 of 12,140 rows have a date (the report says 11,796). 344 rows are undated. All 12,140 `uid` values of our `2_scope_before_cap.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`) are in the date table.
- **Join to the capped set.** Max's `in_epi4d` flag marks 5,371 rows, and 5,140 of them are dated. Our file `3_epi4d_selected_measurements.tsv` has 5,421 rows. The 50 other rows (all ENCODE, 32 of them controls) are not in the 12,140-row scope file, so they have no date. The capped analysis below therefore covers 5,140 dated measurements (94.8% of 5,421).
- **Date semantics (one line).** ENCODE dates are submission dates (`encode_submitted` 4,423; `encode_created` 1,397), and all other dates are public-release dates (`ega_released` 4,219; `geo_public` 1,499; `ena_first_public` 182; `jga_created` 76), which lag production by months to more than a year, so the dates order data by year and not by month.
- **Conventions.** Sizes are "cell types / non-control assays / measurements", and measurements include input controls. Undated rows are dropped from both sides. "Pre" means date < cutoff. "Post" means date >= cutoff. Each set (pre-cap, capped) is analyzed on its own rows.
- **Second-method checks.** (1) Max's cutoff table (report section 4, rule "cell types first seen on or after January 1") was reproduced exactly for 2017, 2018, 2019 and 2020 (50/723, 49/702, 39/582, 24/345 cell types/measurements; 12 assays; ENCODE/EpiATLAS 590/112 at 2018) when the first date is taken over the pre-cap pool and undated tracks of those cell types are kept. (2) The pre-cap post-2019 count 3,404 equals the sum of years 2019 to 2022 in Max's `output/time/experiments_by_year.tsv` (572+130+1,116+98+732+756 = 3,404). (3) An independent `awk` count on the date table gave the same 3,564 (post 2018-07-12, pre-cap) and 1,367 (capped). (4) The ChIP-Atlas state filter reproduced Max's 2,014 states, 591 studies, 510 names and 783 states first public in 2021 or later.

## Main findings

1. **Three assays have no data after any candidate cutoff.** H3K79me2 and H2AFZ end on 2017-09-13, and POLR2A ends on 2017-05-03 (ENCODE + EpiATLAS). A time-split test set has 12 non-control assays at every cutoff.
2. **Three more assays are present after the cutoff in one cell type only.** H3K4me2, H3K9ac and H4K20me1 have 12 post-cutoff experiments each in the pre-cap pool (3 each in the capped set). All 36 are from one 2022 ENCODE "community" deposit on the cell line BLaER1 (Guigo lab, `encode_created` 2022-01-27). The PI's note "H4K20me1 ends in 2018" is correct except for this one cell line. The testable panel is therefore 9 assays: DNase-seq, ATAC-seq, the 6 core histone marks and CTCF.
3. **ATAC-seq is on both sides at every cutoff, but thin before 2019.** ATAC-seq starts on 2015-11-30. The pre-cap pool has 88 ATAC-seq experiments in 28 cell types before 2019 and 240 in 64 cell types after. A cutoff of 2020-01-01 gives 173 / 155.
4. **ENCODE ends on 2022-11-23 and EpiATLAS ends on 2020-09-01.** After 2021-01-01 the test side is 100% ENCODE.
5. **Most post-cutoff data are in cell types that already have pre-cutoff data.** At 2018-07-12, 105 cell types straddle the cutoff, and they hold 2,633 of the 3,564 post-cutoff measurements (74%) in the pre-cap pool. Only 41 cell types are new.
6. **The 2018-07-12 and 2019-01-01 cutoffs are nearly the same split.** Only 160 pre-cap measurements (27 capped) lie between them.
7. **The covariate shift is large at every cutoff.** At 2018-07-12 in the capped set, train is 19% paired-end with 41% of reads at 36 bp or less and a median depth of 39 M reads. Test is 72% paired-end with 0.4% short reads and a median depth of 85 M reads. Test is 95% ENCODE.
8. **ChIP-Atlas holds most of the post-cutoff multi-assay cell states.** With ENCODE and Roadmap studies removed, 1,339 bulk cell states with 3 or more panel assays first appear on or after 2018-07-12 (7,056 experiments, 376 studies), against 627 before.

## Generated tables: ENCODE + EpiATLAS

Source for every number in this part: `dates/measurement_dates.tsv`, rows with a date; the capped set is the filter `in_epi4d == True`. Policy 1 (P1): split by track date. Policy 2 (P2): every track of a straddling cell type goes to test. Policy 3 (P3): pre-cutoff tracks go to train, post-cutoff tracks of straddling cell types are dropped, and test holds only cell types first seen after the cutoff. The rows under "P1 post non-control tracks" count post-cutoff non-control tracks: with at least 1 or 3 pre-cutoff non-control tracks of other assays in the same cell type; with a pre-cutoff track of the same (cell type, assay) pair (re-measurement); with a new pair in a known cell type; and in a new cell type. In table C, "% paired-end" counts `layout == PE` over all rows (708 pre-cap rows have layout `unknown`), "% read length <=36" is over rows with a known read length, and the median depth is over rows with a known `depth_reads` (see "depth known %"). In table E, the P3 validation set holds cell types first seen in [T1, T2) and their tracks in that window.

## last / first date per assay (pre-cap pool, dated)
| assay | min | max | count | n_2019+ |
|---|---|---|---|---|
| DNase-seq | 2010-01-06 00:00:00 | 2022-11-23 00:00:00 | 940 | 503 |
| ATAC-seq | 2015-11-30 00:00:00 | 2021-09-23 00:00:00 | 328 | 240 |
| H3K4me1 | 2010-01-07 00:00:00 | 2022-05-11 00:00:00 | 1314 | 286 |
| H3K4me3 | 2009-08-05 00:00:00 | 2022-05-11 00:00:00 | 1253 | 341 |
| H3K27ac | 2010-03-22 00:00:00 | 2022-05-11 00:00:00 | 1711 | 363 |
| H3K27me3 | 2009-08-03 00:00:00 | 2022-05-11 00:00:00 | 1069 | 324 |
| H3K36me3 | 2010-01-06 00:00:00 | 2022-05-11 00:00:00 | 1040 | 275 |
| H3K9me3 | 2009-08-03 00:00:00 | 2022-05-11 00:00:00 | 1003 | 272 |
| H3K4me2 | 2010-03-22 00:00:00 | 2022-01-27 00:00:00 | 74 | 12 |
| H3K9ac | 2009-08-03 00:00:00 | 2022-01-27 00:00:00 | 113 | 12 |
| H3K79me2 | 2010-03-22 00:00:00 | 2017-09-13 00:00:00 | 49 | 0 |
| H2AFZ | 2010-11-16 00:00:00 | 2017-09-13 00:00:00 | 51 | 0 |
| H4K20me1 | 2010-03-22 00:00:00 | 2022-01-27 00:00:00 | 54 | 12 |
| CTCF | 2010-11-16 00:00:00 | 2022-06-30 00:00:00 | 438 | 175 |
| POLR2A | 2010-10-20 00:00:00 | 2017-05-03 00:00:00 | 150 | 0 |
| control | 2010-01-06 00:00:00 | 2022-11-04 00:00:00 | 2209 | 589 |


# PRE-CAP POOL (12,140): dated 11796, undated dropped 344 (52 cell types touched)

### A. cutoff 2018-07-12 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 412 | 528 | 142 | 110 |  |
| ATAC-seq | 88 | 240 | 28 | 64 |  |
| H3K4me1 | 1023 | 291 | 226 | 103 |  |
| H3K4me3 | 905 | 348 | 264 | 104 |  |
| H3K27ac | 1343 | 368 | 216 | 107 |  |
| H3K27me3 | 741 | 328 | 222 | 104 |  |
| H3K36me3 | 759 | 281 | 235 | 106 |  |
| H3K9me3 | 726 | 277 | 213 | 100 |  |
| H3K4me2 | 62 | 12 | 48 | 1 | post<5 ct |
| H3K9ac | 101 | 12 | 80 | 1 | post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 12 | 41 | 1 | post<5 ct |
| CTCF | 256 | 182 | 117 | 67 |  |
| POLR2A | 150 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 1524 | 685 | 273 | 117 |  |

### A. cutoff 2019-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 437 | 503 | 145 | 109 |  |
| ATAC-seq | 88 | 240 | 28 | 64 |  |
| H3K4me1 | 1028 | 286 | 226 | 102 |  |
| H3K4me3 | 912 | 341 | 264 | 101 |  |
| H3K27ac | 1348 | 363 | 216 | 106 |  |
| H3K27me3 | 745 | 324 | 222 | 103 |  |
| H3K36me3 | 765 | 275 | 235 | 104 |  |
| H3K9me3 | 731 | 272 | 213 | 100 |  |
| H3K4me2 | 62 | 12 | 48 | 1 | post<5 ct |
| H3K9ac | 101 | 12 | 80 | 1 | post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 12 | 41 | 1 | post<5 ct |
| CTCF | 263 | 175 | 117 | 62 |  |
| POLR2A | 150 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 1620 | 589 | 273 | 116 |  |

### A. cutoff 2020-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 592 | 348 | 173 | 56 |  |
| ATAC-seq | 173 | 155 | 51 | 39 |  |
| H3K4me1 | 1089 | 225 | 233 | 78 |  |
| H3K4me3 | 970 | 283 | 271 | 78 |  |
| H3K27ac | 1411 | 300 | 223 | 82 |  |
| H3K27me3 | 797 | 272 | 230 | 83 |  |
| H3K36me3 | 825 | 215 | 242 | 79 |  |
| H3K9me3 | 784 | 219 | 221 | 79 |  |
| H3K4me2 | 62 | 12 | 48 | 1 | post<5 ct |
| H3K9ac | 101 | 12 | 80 | 1 | post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 12 | 41 | 1 | post<5 ct |
| CTCF | 282 | 156 | 117 | 47 |  |
| POLR2A | 150 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 1716 | 493 | 279 | 100 |  |

### A. cutoff 2021-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 830 | 110 | 186 | 43 |  |
| ATAC-seq | 263 | 65 | 68 | 22 |  |
| H3K4me1 | 1193 | 121 | 256 | 50 |  |
| H3K4me3 | 1078 | 175 | 291 | 51 |  |
| H3K27ac | 1533 | 178 | 247 | 50 |  |
| H3K27me3 | 896 | 173 | 259 | 49 |  |
| H3K36me3 | 923 | 117 | 266 | 50 |  |
| H3K9me3 | 877 | 126 | 246 | 53 |  |
| H3K4me2 | 62 | 12 | 48 | 1 | post<5 ct |
| H3K9ac | 101 | 12 | 80 | 1 | post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 12 | 41 | 1 | post<5 ct |
| CTCF | 313 | 125 | 134 | 31 |  |
| POLR2A | 150 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 1947 | 262 | 304 | 61 |  |

### B. straddling cell types
| cutoff | cell types pre-only | straddling | post-only (new) | straddler meas pre | straddler meas post |
|---|---|---|---|---|---|
| 2018-07-12 | 178 | 105 | 41 | 4218 | 2633 |
| 2019-01-01 | 178 | 107 | 39 | 4378 | 2536 |
| 2020-01-01 | 214 | 86 | 24 | 3005 | 2203 |
| 2021-01-01 | 244 | 71 | 9 | 3466 | 1270 |

### B. sizes by policy (cell types / non-control assays / measurements incl. control)
| index | 2018-07-12 | 2019-01-01 | 2020-01-01 | 2021-01-01 |
|---|---|---|---|---|
| P1 train C/A/M | 283 / 15 / 8232 | 285 / 15 / 8392 | 300 / 15 / 9094 | 315 / 15 / 10308 |
| P1 test C/A/M | 146 / 12 / 3564 | 146 / 12 / 3404 | 110 / 12 / 2702 | 80 / 12 / 1488 |
| P2 train C/A/M | 178 / 15 / 4014 | 178 / 15 / 4014 | 214 / 15 / 6089 | 244 / 15 / 6842 |
| P2 test C/A/M | 146 / 15 / 7782 | 146 / 15 / 7782 | 110 / 15 / 5707 | 80 / 15 / 4954 |
| P3 train C/A/M | 283 / 15 / 8232 | 285 / 15 / 8392 | 300 / 15 / 9094 | 315 / 15 / 10308 |
| P3 test C/A/M | 41 / 12 / 931 | 39 / 12 / 868 | 24 / 12 / 499 | 9 / 12 / 218 |
| P3 dropped | 2633 | 2536 | 2203 | 1270 |
| P1 post non-control tracks | 2879 | 2815 | 2209 | 1226 |
| >=1 other-assay pre track | 2079 | 2047 | 1729 | 1026 |
| >=3 other-assay pre tracks | 2035 | 1996 | 1608 | 963 |
| >=3 distinct other pre assays | 1992 | 1933 | 1530 | 920 |
| re-measurement (pair exists pre) | 1621 | 1592 | 1326 | 805 |
| novel pair in known cell type | 475 | 497 | 457 | 227 |
| in new cell type | 783 | 726 | 426 | 194 |

### C. covariates
| cutoff | side | n | % paired-end | % read length <=36 | median depth (M reads) | depth known % | ENCODE | EpiATLAS |
|---|---|---|---|---|---|---|---|---|
| 2018-07-12 | P1 train (pre) | 8232 | 24.3 | 24.2 | 38.7 | 40 | 3849 | 4383 |
| 2018-07-12 | P1 test (post) | 3564 | 68.3 | 1.9 | 85.1 | 38 | 3336 | 228 |
| 2018-07-12 | P3 test (new cell types) | 931 | 76.5 | 0.0 | 87.0 | 64 | 908 | 23 |
| 2019-01-01 | P1 train (pre) | 8392 | 25.3 | 23.8 | 38.9 | 39 | 4009 | 4383 |
| 2019-01-01 | P1 test (post) | 3404 | 68.1 | 1.9 | 85.3 | 39 | 3176 | 228 |
| 2019-01-01 | P3 test (new cell types) | 868 | 75.2 | 0.0 | 87.2 | 65 | 845 | 23 |
| 2020-01-01 | P1 train (pre) | 9094 | 29.2 | 21.8 | 42.7 | 40 | 4581 | 4513 |
| 2020-01-01 | P1 test (post) | 2702 | 66.0 | 2.4 | 81.8 | 37 | 2604 | 98 |
| 2020-01-01 | P3 test (new cell types) | 499 | 71.7 | 0.0 | 90.9 | 65 | 483 | 16 |
| 2021-01-01 | P1 train (pre) | 10308 | 36.1 | 19.7 | 46.7 | 39 | 5697 | 4611 |
| 2021-01-01 | P1 test (post) | 1488 | 48.3 | 0.3 | 75.1 | 38 | 1488 | 0 |
| 2021-01-01 | P3 test (new cell types) | 218 | 44.0 | 0.0 | 86.0 | 57 | 218 | 0 |

### E. three-way splits
| index | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| T1 | 2018-07-12 | 2018-07-12 | 2019-01-01 | 2017-01-01 |
| T2 | 2020-01-01 | 2021-01-01 | 2021-01-01 | 2019-01-01 |
| train C/A/M | 283 / 15 / 8232 | 283 / 15 / 8232 | 285 / 15 / 8392 | 274 / 15 / 7215 |
| P1 val | 96 / 9 / 862 | 129 / 9 / 2076 | 128 / 9 / 1916 | 81 / 13 / 1177 |
| P1 test | 110 / 12 / 2702 | 80 / 12 / 1488 | 80 / 12 / 1488 | 146 / 12 / 3404 |
| P3 val (cell types first seen in [T1,T2), tracks in window) | 17 / 8 / 88 | 32 / 9 / 467 | 30 / 9 / 414 | 11 / 7 / 116 |
| P3 test (first seen >=T2) | 24 / 12 / 499 | 9 / 12 / 218 | 9 / 12 / 218 | 39 / 12 / 868 |
| P1 val %PE | 76 | 83 | 83 | 73 |
| P1 test %PE | 66 | 48 | 48 | 68 |
| train %PE | 24 | 24 | 25 | 17 |
| P1 test assays <10 meas | H3K79me2,H2AFZ,POLR2A | H3K79me2,H2AFZ,POLR2A | H3K79me2,H2AFZ,POLR2A | H3K79me2,H2AFZ,POLR2A |
| P1 val assays <10 meas | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1 |


# EPI4D CAPPED (5,421): dated 5140, undated dropped 231 (41 cell types touched)

### A. cutoff 2018-07-12 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 215 | 183 | 141 | 109 |  |
| ATAC-seq | 47 | 111 | 27 | 64 |  |
| H3K4me1 | 393 | 141 | 225 | 100 |  |
| H3K4me3 | 465 | 139 | 262 | 97 |  |
| H3K27ac | 373 | 145 | 214 | 98 |  |
| H3K27me3 | 394 | 142 | 222 | 102 |  |
| H3K36me3 | 423 | 137 | 232 | 100 |  |
| H3K9me3 | 391 | 132 | 212 | 94 |  |
| H3K4me2 | 51 | 3 | 48 | 1 | post<10 meas;post<5 ct |
| H3K9ac | 98 | 3 | 80 | 1 | post<10 meas;post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 3 | 41 | 1 | post<10 meas;post<5 ct |
| CTCF | 187 | 74 | 117 | 60 |  |
| POLR2A | 99 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 495 | 154 | 264 | 98 |  |

### A. cutoff 2019-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 218 | 180 | 143 | 108 |  |
| ATAC-seq | 47 | 111 | 27 | 64 |  |
| H3K4me1 | 397 | 137 | 225 | 97 |  |
| H3K4me3 | 469 | 135 | 262 | 94 |  |
| H3K27ac | 375 | 143 | 214 | 97 |  |
| H3K27me3 | 396 | 140 | 222 | 101 |  |
| H3K36me3 | 427 | 133 | 232 | 98 |  |
| H3K9me3 | 393 | 130 | 212 | 94 |  |
| H3K4me2 | 51 | 3 | 48 | 1 | post<10 meas;post<5 ct |
| H3K9ac | 98 | 3 | 80 | 1 | post<10 meas;post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 3 | 41 | 1 | post<10 meas;post<5 ct |
| CTCF | 190 | 71 | 117 | 57 |  |
| POLR2A | 99 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 498 | 151 | 265 | 96 |  |

### A. cutoff 2020-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 307 | 91 | 169 | 55 |  |
| ATAC-seq | 92 | 66 | 50 | 39 |  |
| H3K4me1 | 428 | 106 | 230 | 72 |  |
| H3K4me3 | 498 | 106 | 267 | 71 |  |
| H3K27ac | 409 | 109 | 222 | 74 |  |
| H3K27me3 | 425 | 111 | 230 | 77 |  |
| H3K36me3 | 458 | 102 | 238 | 72 |  |
| H3K9me3 | 418 | 105 | 219 | 72 |  |
| H3K4me2 | 51 | 3 | 48 | 1 | post<10 meas;post<5 ct |
| H3K9ac | 98 | 3 | 80 | 1 | post<10 meas;post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 3 | 41 | 1 | post<10 meas;post<5 ct |
| CTCF | 201 | 60 | 117 | 46 |  |
| POLR2A | 99 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 520 | 129 | 271 | 80 |  |

### A. cutoff 2021-01-01 -- per assay
| assay | meas pre | meas post | cell types pre | cell types post | flag |
|---|---|---|---|---|---|
| DNase-seq | 342 | 56 | 185 | 39 |  |
| ATAC-seq | 116 | 42 | 67 | 21 |  |
| H3K4me1 | 474 | 60 | 255 | 44 |  |
| H3K4me3 | 543 | 61 | 288 | 45 |  |
| H3K27ac | 458 | 60 | 246 | 45 |  |
| H3K27me3 | 474 | 62 | 259 | 44 |  |
| H3K36me3 | 503 | 57 | 263 | 43 |  |
| H3K9me3 | 462 | 61 | 244 | 46 |  |
| H3K4me2 | 51 | 3 | 48 | 1 | post<10 meas;post<5 ct |
| H3K9ac | 98 | 3 | 80 | 1 | post<10 meas;post<5 ct |
| H3K79me2 | 49 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| H2AFZ | 51 | 0 | 48 | 0 | post<10 meas;post<5 ct |
| H4K20me1 | 42 | 3 | 41 | 1 | post<10 meas;post<5 ct |
| CTCF | 225 | 36 | 133 | 29 |  |
| POLR2A | 99 | 0 | 46 | 0 | post<10 meas;post<5 ct |
| control | 587 | 62 | 296 | 43 |  |

### B. straddling cell types
| cutoff | cell types pre-only | straddling | post-only (new) | straddler meas pre | straddler meas post |
|---|---|---|---|---|---|
| 2018-07-12 | 180 | 103 | 41 | 1535 | 767 |
| 2019-01-01 | 180 | 104 | 40 | 1562 | 750 |
| 2020-01-01 | 218 | 81 | 25 | 1038 | 641 |
| 2021-01-01 | 249 | 66 | 9 | 938 | 438 |

### B. sizes by policy (cell types / non-control assays / measurements incl. control)
| index | 2018-07-12 | 2019-01-01 | 2020-01-01 | 2021-01-01 |
|---|---|---|---|---|
| P1 train C/A/M | 283 / 15 / 3773 | 284 / 15 / 3800 | 299 / 15 / 4146 | 315 / 15 / 4574 |
| P1 test C/A/M | 144 / 12 / 1367 | 144 / 12 / 1340 | 106 / 12 / 994 | 75 / 12 / 566 |
| P2 train C/A/M | 180 / 15 / 2238 | 180 / 15 / 2238 | 218 / 15 / 3108 | 249 / 15 / 3636 |
| P2 test C/A/M | 144 / 15 / 2902 | 144 / 15 / 2902 | 106 / 15 / 2032 | 75 / 15 / 1504 |
| P3 train C/A/M | 283 / 15 / 3773 | 284 / 15 / 3800 | 299 / 15 / 4146 | 315 / 15 / 4574 |
| P3 test C/A/M | 41 / 12 / 600 | 40 / 12 / 590 | 25 / 12 / 353 | 9 / 12 / 128 |
| P3 dropped | 767 | 750 | 641 | 438 |
| P1 post non-control tracks | 1213 | 1189 | 865 | 504 |
| >=1 other-assay pre track | 690 | 674 | 557 | 388 |
| >=3 other-assay pre tracks | 620 | 597 | 398 | 325 |
| >=3 distinct other pre assays | 604 | 581 | 352 | 288 |
| re-measurement (pair exists pre) | 425 | 405 | 235 | 204 |
| novel pair in known cell type | 272 | 276 | 329 | 187 |
| in new cell type | 516 | 508 | 301 | 113 |

### C. covariates
| cutoff | side | n | % paired-end | % read length <=36 | median depth (M reads) | depth known % | ENCODE | EpiATLAS |
|---|---|---|---|---|---|---|---|---|
| 2018-07-12 | P1 train (pre) | 3773 | 18.8 | 40.9 | 38.7 | 86 | 2472 | 1301 |
| 2018-07-12 | P1 test (post) | 1367 | 71.6 | 0.4 | 85.1 | 100 | 1305 | 62 |
| 2018-07-12 | P3 test (new cell types) | 600 | 80.3 | 0.0 | 87.0 | 100 | 590 | 10 |
| 2019-01-01 | P1 train (pre) | 3800 | 18.8 | 40.6 | 38.9 | 86 | 2499 | 1301 |
| 2019-01-01 | P1 test (post) | 1340 | 72.8 | 0.2 | 85.3 | 100 | 1278 | 62 |
| 2019-01-01 | P3 test (new cell types) | 590 | 80.3 | 0.0 | 86.1 | 99 | 580 | 10 |
| 2020-01-01 | P1 train (pre) | 4146 | 22.9 | 36.8 | 42.7 | 87 | 2805 | 1341 |
| 2020-01-01 | P1 test (post) | 994 | 74.5 | 0.3 | 81.8 | 100 | 972 | 22 |
| 2020-01-01 | P3 test (new cell types) | 353 | 85.0 | 0.0 | 88.8 | 99 | 350 | 3 |
| 2021-01-01 | P1 train (pre) | 4574 | 28.6 | 33.0 | 46.7 | 89 | 3211 | 1363 |
| 2021-01-01 | P1 test (post) | 566 | 67.5 | 0.2 | 75.1 | 99 | 566 | 0 |
| 2021-01-01 | P3 test (new cell types) | 128 | 75.0 | 0.0 | 86.0 | 98 | 128 | 0 |

### E. three-way splits
| index | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| T1 | 2018-07-12 | 2018-07-12 | 2019-01-01 | 2017-01-01 |
| T2 | 2020-01-01 | 2021-01-01 | 2021-01-01 | 2019-01-01 |
| train C/A/M | 283 / 15 / 3773 | 283 / 15 / 3773 | 284 / 15 / 3800 | 274 / 15 / 3336 |
| P1 val | 88 / 9 / 373 | 124 / 9 / 801 | 123 / 9 / 774 | 68 / 13 / 464 |
| P1 test | 106 / 12 / 994 | 75 / 12 / 566 | 75 / 12 / 566 | 144 / 12 / 1340 |
| P3 val (cell types first seen in [T1,T2), tracks in window) | 16 / 8 / 67 | 32 / 9 / 299 | 31 / 9 / 289 | 10 / 7 / 105 |
| P3 test (first seen >=T2) | 25 / 12 / 353 | 9 / 12 / 128 | 9 / 12 / 128 | 40 / 12 / 590 |
| P1 val %PE | 64 | 75 | 77 | 58 |
| P1 test %PE | 75 | 67 | 67 | 73 |
| train %PE | 19 | 19 | 19 | 13 |
| P1 test assays <10 meas | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A |
| P1 val assays <10 meas | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1,POLR2A | H3K4me2,H3K9ac,H3K79me2,H2AFZ,H4K20me1 |


## Check vs Max section 4 (cell types first seen >= Jan 1 of year; Epi4D)
first over Epi4D dated 2017 cts 50 meas 723 assays 12 ENC/Epi 590 133 PE test/train 0.81 0.25 <=36 0.0 0.29
first over Epi4D dated 2018 cts 49 meas 702 assays 12 ENC/Epi 590 112 PE test/train 0.83 0.25 <=36 0.0 0.29
first over Epi4D dated 2019 cts 40 meas 608 assays 12 ENC/Epi 580 28 PE test/train 0.81 0.26 <=36 0.0 0.29
first over Epi4D dated 2020 cts 25 meas 371 assays 12 ENC/Epi 350 21 PE test/train 0.86 0.28 <=36 0.0 0.27
first over pre-cap dated 2017 cts 50 meas 723 assays 12 ENC/Epi 590 133 PE test/train 0.81 0.25 <=36 0.0 0.29
first over pre-cap dated 2018 cts 49 meas 702 assays 12 ENC/Epi 590 112 PE test/train 0.83 0.25 <=36 0.0 0.29
first over pre-cap dated 2019 cts 39 meas 582 assays 12 ENC/Epi 554 28 PE test/train 0.8 0.27 <=36 0.0 0.28
first over pre-cap dated 2020 cts 24 meas 345 assays 12 ENC/Epi 324 21 PE test/train 0.85 0.29 <=36 0.0 0.27
## Generated tables: ChIP-Atlas

ChIP-Atlas is not in Epi4D. The per-assay tables have year resolution only, so the 2018-07-12 cutoff is bracketed by the "<2018", "<2019" and "2018 alone" columns. The column used is "ChIP-Atlas: other labs", i.e. bulk experiments with a GEO date, with ENCODE/Roadmap deposits (11,488 experiments) and single-cell libraries (22,050) left out; 15,014 panel experiments have no GEO date and are in no column. The per-assay state table counts states with 2 or more non-control marks; Max exported no per-assay count for 3 or more. The state table by exact date uses `chipatlas/states.tsv` with the filter `single_cell == False` and study not in {PRJNA63443, PRJNA34535, PRJNA63447, PRJNA30709, PRJNA63441} (the ENCODE/Roadmap study list in `scripts/plot_by_assay.py`). A state is a (cell-type name, study, condition) triple from free text. A state is dated by its first experiment, and its assay count is over all time. 48 of the 2,014 states with 3 or more assays are undated.

### D. ChIP-Atlas other labs, bulk, dated: experiments per assay by year cutoff (file time_by_assay_year.tsv, column "ChIP-Atlas: other labs (GEO, ENA/DDBJ)")
| assay | <2018 | >=2018 | <2019 | >=2019 | <2020 | >=2020 | <2021 | >=2021 | 2018 alone | 2023+ |
|---|---|---|---|---|---|---|---|---|---|---|
| DNase-seq | 374 | 176 | 501 | 49 | 519 | 31 | 539 | 11 | 127 | 8 |
| ATAC-seq | 326 | 18681 | 1568 | 17439 | 3235 | 15772 | 5639 | 13368 | 1242 | 6564 |
| H3K4me1 | 833 | 1623 | 1028 | 1428 | 1244 | 1212 | 1475 | 981 | 195 | 395 |
| H3K4me3 | 1600 | 3989 | 2057 | 3532 | 2650 | 2939 | 3316 | 2273 | 457 | 901 |
| H3K27ac | 1909 | 8673 | 2924 | 7658 | 4357 | 6225 | 5748 | 4834 | 1015 | 1920 |
| H3K27me3 | 971 | 2762 | 1283 | 2450 | 1711 | 2022 | 2228 | 1505 | 312 | 633 |
| H3K36me3 | 282 | 527 | 335 | 474 | 381 | 428 | 501 | 308 | 53 | 114 |
| H3K9me3 | 299 | 1324 | 389 | 1234 | 592 | 1031 | 789 | 834 | 90 | 339 |
| H3K4me2 | 260 | 573 | 381 | 452 | 444 | 389 | 561 | 272 | 121 | 129 |
| H3K9ac | 148 | 455 | 208 | 395 | 257 | 346 | 370 | 233 | 60 | 124 |
| H3K79me2 | 96 | 208 | 111 | 193 | 191 | 113 | 221 | 83 | 15 | 16 |
| H2AFZ | 59 | 67 | 65 | 61 | 78 | 48 | 80 | 46 | 6 | 24 |
| H4K20me1 | 14 | 38 | 16 | 36 | 26 | 26 | 26 | 26 | 2 | 7 |
| CTCF | 174 | 1076 | 295 | 955 | 454 | 796 | 629 | 621 | 121 | 296 |
| POLR2A | 1027 | 2766 | 1363 | 2430 | 1659 | 2134 | 2006 | 1787 | 336 | 757 |
| control | 3480 | 12161 | 4832 | 10809 | 6687 | 8954 | 8461 | 7180 | 1352 | 2987 |

column totals: {'<2018': 11852, '>=2018': 55099, '<2019': 17356, '>=2019': 49595, '<2020': 24485, '>=2020': 42466, '<2021': 32589, '>=2021': 34362, '2018 alone': 5504, '2023+': 15214}

check: by_assay_year ChIP-Atlas all three cols total 100489 other labs 66951 ENCODE/Roadmap deposits 11488 single-cell 22050

### D. ChIP-Atlas other labs, bulk, dated: cell states with >=2 non-control marks (counted once per assay, year of first experiment of that assay) per assay by year cutoff (file time_by_assay_year_states.tsv, column "ChIP-Atlas: other labs (GEO, ENA/DDBJ)")
| assay | <2018 | >=2018 | <2019 | >=2019 | <2020 | >=2020 | <2021 | >=2021 | 2018 alone | 2023+ |
|---|---|---|---|---|---|---|---|---|---|---|
| DNase-seq | 15 | 12 | 25 | 2 | 27 | 0 | 27 | 0 | 10 | 0 |
| ATAC-seq | 12 | 289 | 27 | 274 | 44 | 257 | 147 | 154 | 15 | 40 |
| H3K4me1 | 532 | 951 | 673 | 810 | 796 | 687 | 922 | 561 | 141 | 213 |
| H3K4me3 | 735 | 1827 | 1006 | 1556 | 1201 | 1361 | 1542 | 1020 | 271 | 397 |
| H3K27ac | 704 | 2361 | 1059 | 2006 | 1306 | 1759 | 1821 | 1244 | 355 | 445 |
| H3K27me3 | 526 | 1263 | 700 | 1089 | 867 | 922 | 1140 | 649 | 174 | 300 |
| H3K36me3 | 141 | 255 | 178 | 218 | 201 | 195 | 258 | 138 | 37 | 52 |
| H3K9me3 | 133 | 518 | 172 | 479 | 236 | 415 | 321 | 330 | 39 | 126 |
| H3K4me2 | 120 | 265 | 194 | 191 | 220 | 165 | 252 | 133 | 74 | 61 |
| H3K9ac | 88 | 194 | 120 | 162 | 137 | 145 | 217 | 65 | 32 | 26 |
| H3K79me2 | 37 | 58 | 42 | 53 | 46 | 49 | 52 | 43 | 5 | 8 |
| H2AFZ | 24 | 19 | 27 | 16 | 30 | 13 | 30 | 13 | 3 | 6 |
| H4K20me1 | 12 | 6 | 13 | 5 | 15 | 3 | 15 | 3 | 1 | 2 |
| CTCF | 59 | 319 | 111 | 267 | 159 | 219 | 203 | 175 | 52 | 75 |
| POLR2A | 126 | 229 | 181 | 174 | 203 | 152 | 228 | 127 | 55 | 64 |

column totals: {'<2018': 3264, '>=2018': 8566, '<2019': 4528, '>=2019': 7302, '<2020': 5488, '>=2020': 6342, '<2021': 7175, '>=2021': 4655, '2018 alone': 1264, '2023+': 1815}

states rows 31008 bulk 30768 >=2 4522 >=3 2286 >=3 expts 17735
bulk non-ENCODE/Roadmap: states 29562 >=2 4168 >=3 2014 studies(>=3) 591 names(>=3) 510 first>=2021 (>=3) 783 undated first 1017 undated among >=3 48
### D. ChIP-Atlas bulk cell states (name, study, condition), ENCODE/Roadmap studies removed, by date of the state's first experiment (chipatlas/states.tsv)
| index | 2018-07-12 | 2019-01-01 | 2020-01-01 | 2021-01-01 | 2023-01-01 |
|---|---|---|---|---|---|
| >=1 assays: states pre | 5567 | 6976 | 10074 | 13578 | 21905 |
| >=1 assays: states post | 22978 | 21569 | 18471 | 14967 | 6640 |
| >=2 assays: states pre | 1279 | 1562 | 1908 | 2514 | 3479 |
| >=2 assays: states post | 2821 | 2538 | 2192 | 1586 | 621 |
| >=3 assays: states pre | 627 | 750 | 884 | 1183 | 1672 |
| >=3 assays: states post | 1339 | 1216 | 1082 | 783 | 294 |
| >=5 assays: states pre | 136 | 150 | 178 | 233 | 345 |
| >=5 assays: states post | 273 | 259 | 231 | 176 | 64 |
| >=3: experiments pre | 3352 | 3866 | 4579 | 5940 | 8627 |
| >=3: experiments post | 7056 | 6542 | 5829 | 4468 | 1781 |
| >=3: studies post | 376 | 345 | 300 | 232 | 103 |
| >=3: cell-type names post | 348 | 334 | 299 | 266 | 104 |
| >=3: states post in names unseen pre | 508 | 470 | 353 | 172 | 41 |

check by_year new>=3 total 2178 2021+ 870 bulk expts total 60147 bulk>=2019 44813 bulk<2019 15334