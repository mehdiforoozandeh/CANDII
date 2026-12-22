# Height faults: tables

Written by `analyze.py`.

## 1. Census of the count tables (`tablestat.tsv`)

unit = (count total over chr1..22, X) x 25 / (recorded reads x extension length). 1 means one extended tag per recorded read. Measured core = count x 2.7e9 / (reads x extension), on chr1 + chr8 + chr21.

| assay | run type | view | role | n | unit, median [min, max] | median reads (M) | top-1% mean of the measured core, median [min, max] | median of the largest core value |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | base | train | 4 | 1.00 [0.99, 1.00] | 89 | 12.88 [7.28, 20.38] | 2026 |
| DNase-seq | mixed | base | train | 4 | 1.00 [1.00, 1.00] | 239 | 33.07 [29.14, 36.56] | 791 |
| DNase-seq | mixed | nodedup | train | 4 | 1.00 [1.00, 1.00] | 306 | 42.15 [35.24, 46.92] | 31059 |
| DNase-seq | paired | base | train | 17 | 1.00 [0.99, 1.00] | 212 | 16.95 [4.88, 51.05] | 652 |
| DNase-seq | paired | base | val | 2 | 1.00 [1.00, 1.00] | 288 | 17.80 [7.38, 28.22] | 304 |
| DNase-seq | paired | nodedup | train | 14 | 1.00 [0.90, 1.00] | 353 | 21.00 [4.97, 61.85] | 6344 |
| DNase-seq | paired | nodedup | val | 2 | 1.00 [1.00, 1.00] | 395 | 19.14 [7.42, 30.87] | 669 |
| DNase-seq | single | base | train | 13 | 1.00 [1.00, 1.00] | 62 | 22.99 [9.93, 33.56] | 111 |
| DNase-seq | single | base | val | 1 | 1.00 [1.00, 1.00] | 44 | 14.14 [14.14, 14.14] | 71 |
| DNase-seq | single | nodedup | train | 13 | 1.00 [1.00, 1.00] | 69 | 35.04 [12.18, 46.09] | 5817 |
| DNase-seq | single | nodedup | val | 1 | 1.00 [1.00, 1.00] | 47 | 18.46 [18.46, 18.46] | 890 |
| broad histone | mixed | base | train | 5 | 1.00 [1.00, 1.00] | 69 | 5.92 [5.36, 10.21] | 473 |
| broad histone | paired | base | train | 2 | 1.00 [1.00, 1.00] | 93 | 7.07 [5.38, 8.76] | 293 |
| broad histone | single | base | train | 84 | 1.00 [0.98, 1.00] | 33 | 7.94 [2.27, 32.48] | 61 |
| broad histone | single | base | val | 19 | 1.00 [0.99, 1.00] | 45 | 8.88 [2.36, 31.57] | 48 |
| control | paired | base | train | 2 | 0.99 [0.99, 0.99] | 162 | 3.01 [2.05, 3.97] | 270 |
| control | single | base | train | 46 | 1.00 [0.99, 1.00] | 27 | 4.39 [2.05, 11.57] | 49 |
| control | single | base | val | 1 | 0.99 [0.99, 0.99] | 33 | 4.39 [4.39, 4.39] | 37 |
| narrow histone | mixed | base | train | 2 | 1.00 [1.00, 1.00] | 75 | 14.20 [10.53, 17.86] | 260 |
| narrow histone | mixed | base | val | 1 | 1.00 [1.00, 1.00] | 72 | 15.30 [15.30, 15.30] | 395 |
| narrow histone | paired | base | train | 3 | 1.00 [1.00, 1.00] | 101 | 15.41 [6.19, 34.05] | 202 |
| narrow histone | single | base | train | 133 | 1.00 [0.99, 1.00] | 34 | 12.99 [4.54, 73.15] | 96 |
| narrow histone | single | base | val | 22 | 1.00 [1.00, 1.00] | 32 | 14.20 [5.16, 37.09] | 100 |

## 2. Final models, source ens (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.98 [0.95, 1.00] | 0.52 [0.26, 0.86] | 0.59 [0.29, 1.01] | 0.26 [0.06, 0.54] | 0.53 [0.28, 0.68] | 0 | 3 |
| DNase-seq | paired | val | 2 | 0.95 [0.86, 1.04] | 1.81 [0.74, 2.88] | 2.22 [0.89, 3.55] | 1.22 [0.22, 2.22] | 0.58 [0.30, 0.85] | 1 | 0 |
| DNase-seq | single | val | 1 | 1.02 [1.02, 1.02] | 0.82 [0.82, 0.82] | 1.00 [1.00, 1.00] | 0.37 [0.37, 0.37] | 0.60 [0.60, 0.60] | 0 | 0 |
| broad histone | paired | train | 2 | 1.06 [0.98, 1.15] | 1.36 [1.24, 1.49] | 2.05 [2.03, 2.07] | 1.87 [1.37, 2.36] | 1.45 [1.40, 1.50] | 2 | 0 |
| broad histone | single | val | 19 | 0.96 [0.83, 1.26] | 0.59 [0.23, 1.51] | 0.88 [0.29, 2.33] | 0.41 [0.11, 1.11] | 0.77 [0.36, 0.89] | 4 | 4 |
| narrow histone | mixed | val | 1 | 1.07 [1.07, 1.07] | 0.59 [0.59, 0.59] | 0.66 [0.66, 0.66] | 0.45 [0.45, 0.45] | 0.76 [0.76, 0.76] | 0 | 1 |
| narrow histone | paired | train | 2 | 1.02 [0.98, 1.06] | 1.25 [1.13, 1.38] | 1.71 [1.64, 1.79] | 1.44 [1.13, 1.76] | 0.94 [0.92, 0.97] | 2 | 0 |
| narrow histone | single | val | 22 | 0.98 [0.81, 1.14] | 0.77 [0.35, 2.07] | 1.01 [0.39, 2.98] | 0.53 [0.21, 2.77] | 0.86 [0.51, 1.45] | 2 | 5 |

## 2. Final models, source seed0 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.98 [0.95, 1.00] | 0.53 [0.26, 0.87] | 0.60 [0.29, 1.02] | 0.27 [0.06, 0.53] | 0.54 [0.28, 0.69] | 0 | 3 |
| DNase-seq | paired | val | 2 | 0.92 [0.85, 0.99] | 1.94 [0.80, 3.08] | 2.35 [0.95, 3.75] | 1.27 [0.24, 2.30] | 0.57 [0.30, 0.84] | 1 | 0 |
| DNase-seq | single | val | 1 | 1.03 [1.03, 1.03] | 0.86 [0.86, 0.86] | 1.04 [1.04, 1.04] | 0.38 [0.38, 0.38] | 0.60 [0.60, 0.60] | 0 | 0 |
| broad histone | paired | train | 2 | 1.07 [0.95, 1.19] | 1.66 [1.50, 1.81] | 2.54 [2.51, 2.56] | 2.61 [1.90, 3.32] | 1.77 [1.66, 1.87] | 2 | 0 |
| broad histone | single | val | 19 | 0.97 [0.78, 1.23] | 0.57 [0.21, 1.60] | 0.91 [0.26, 2.47] | 0.41 [0.10, 1.23] | 0.77 [0.34, 0.87] | 3 | 4 |
| narrow histone | mixed | val | 1 | 1.11 [1.11, 1.11] | 0.67 [0.67, 0.67] | 0.74 [0.74, 0.74] | 0.51 [0.51, 0.51] | 0.82 [0.82, 0.82] | 0 | 0 |
| narrow histone | paired | train | 2 | 0.94 [0.91, 0.98] | 1.32 [1.10, 1.54] | 1.82 [1.60, 2.03] | 1.51 [1.02, 2.01] | 0.83 [0.82, 0.83] | 2 | 0 |
| narrow histone | single | val | 22 | 0.98 [0.79, 1.13] | 0.76 [0.35, 2.20] | 1.02 [0.38, 3.17] | 0.53 [0.17, 2.80] | 0.80 [0.48, 1.38] | 2 | 5 |

## 2. Final models, source seed1 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.97 [0.95, 0.99] | 0.48 [0.23, 0.80] | 0.55 [0.26, 0.94] | 0.25 [0.05, 0.50] | 0.53 [0.28, 0.68] | 0 | 3 |
| DNase-seq | paired | val | 2 | 1.05 [0.94, 1.15] | 1.90 [0.82, 2.98] | 2.33 [0.98, 3.68] | 1.22 [0.23, 2.22] | 0.61 [0.32, 0.90] | 1 | 0 |
| DNase-seq | single | val | 1 | 0.96 [0.96, 0.96] | 0.79 [0.79, 0.79] | 0.95 [0.95, 0.95] | 0.35 [0.35, 0.35] | 0.57 [0.57, 0.57] | 0 | 0 |
| broad histone | paired | train | 2 | 1.12 [1.05, 1.19] | 1.22 [1.18, 1.25] | 1.82 [1.71, 1.93] | 1.48 [1.22, 1.74] | 1.49 [1.42, 1.57] | 2 | 0 |
| broad histone | single | val | 19 | 0.98 [0.79, 1.27] | 0.64 [0.27, 1.55] | 0.98 [0.37, 2.43] | 0.48 [0.13, 1.15] | 0.86 [0.36, 0.95] | 5 | 4 |
| narrow histone | mixed | val | 1 | 0.96 [0.96, 0.96] | 0.63 [0.63, 0.63] | 0.70 [0.70, 0.70] | 0.52 [0.52, 0.52] | 0.71 [0.71, 0.71] | 0 | 0 |
| narrow histone | paired | train | 2 | 0.98 [0.95, 1.00] | 1.34 [1.33, 1.34] | 1.80 [1.73, 1.87] | 1.63 [1.51, 1.74] | 1.07 [0.96, 1.17] | 2 | 0 |
| narrow histone | single | val | 22 | 0.98 [0.80, 1.27] | 0.83 [0.31, 2.06] | 1.03 [0.35, 3.00] | 0.60 [0.18, 3.05] | 0.91 [0.54, 1.48] | 3 | 6 |

## 2. Final models, source seed2 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.98 [0.95, 1.01] | 0.56 [0.29, 0.91] | 0.64 [0.33, 1.07] | 0.27 [0.07, 0.58] | 0.52 [0.27, 0.67] | 0 | 2 |
| DNase-seq | paired | val | 2 | 0.88 [0.79, 0.96] | 1.63 [0.63, 2.64] | 2.06 [0.78, 3.34] | 1.21 [0.22, 2.19] | 0.56 [0.29, 0.82] | 1 | 0 |
| DNase-seq | single | val | 1 | 1.06 [1.06, 1.06] | 0.83 [0.83, 0.83] | 1.02 [1.02, 1.02] | 0.40 [0.40, 0.40] | 0.64 [0.64, 0.64] | 0 | 0 |
| broad histone | paired | train | 2 | 0.99 [0.93, 1.05] | 1.25 [1.08, 1.42] | 1.88 [1.82, 1.93] | 1.61 [1.10, 2.13] | 1.17 [1.14, 1.20] | 2 | 0 |
| broad histone | single | val | 19 | 0.92 [0.85, 1.28] | 0.53 [0.22, 1.39] | 0.82 [0.27, 2.13] | 0.38 [0.10, 0.96] | 0.75 [0.39, 0.89] | 3 | 5 |
| narrow histone | mixed | val | 1 | 1.12 [1.12, 1.12] | 0.48 [0.48, 0.48] | 0.55 [0.55, 0.55] | 0.33 [0.33, 0.33] | 0.79 [0.79, 0.79] | 0 | 1 |
| narrow histone | paired | train | 2 | 1.14 [1.08, 1.21] | 1.11 [0.97, 1.26] | 1.56 [1.48, 1.63] | 1.23 [0.91, 1.56] | 1.00 [0.98, 1.02] | 1 | 0 |
| narrow histone | single | val | 22 | 1.00 [0.86, 1.16] | 0.73 [0.32, 1.97] | 0.91 [0.35, 2.86] | 0.53 [0.20, 2.70] | 0.88 [0.51, 1.52] | 2 | 7 |

## 3. Final models, accessibility and paired-end histone libraries, per seed

| track | assay | run type | role | reads (M) | source | whole track, count | top 1%, count | at the model's top 1% | top 1%, signal, tag cap | top 1%, signal, no cap | core top-1% mean | measured core top-1% mean | largest core | largest measured core |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C02M01 | ATAC-seq | paired | train | 134 | ens | 0.95 | 0.26 | 0.29 | 0.06 | 0.14 | 5.3 | 20.4 | 50 | 1801 |
| C02M01 | ATAC-seq | paired | train | 134 | seed0 | 0.95 | 0.26 | 0.29 | 0.06 | 0.13 | 5.3 | 20.4 | 47 | 1801 |
| C02M01 | ATAC-seq | paired | train | 134 | seed1 | 0.95 | 0.23 | 0.26 | 0.05 | 0.12 | 4.7 | 20.4 | 46 | 1801 |
| C02M01 | ATAC-seq | paired | train | 134 | seed2 | 0.95 | 0.29 | 0.33 | 0.07 | 0.16 | 5.9 | 20.4 | 57 | 1801 |
| C20M01 | ATAC-seq | paired | train | 37 | ens | 0.99 | 0.50 | 0.55 | 0.34 | 0.34 | 6.9 | 13.9 | 44 | 5583 |
| C20M01 | ATAC-seq | paired | train | 37 | seed0 | 0.99 | 0.51 | 0.57 | 0.36 | 0.36 | 7.1 | 13.9 | 45 | 5583 |
| C20M01 | ATAC-seq | paired | train | 37 | seed1 | 0.97 | 0.46 | 0.51 | 0.33 | 0.33 | 6.4 | 13.9 | 43 | 5583 |
| C20M01 | ATAC-seq | paired | train | 37 | seed2 | 1.01 | 0.52 | 0.58 | 0.34 | 0.34 | 7.3 | 13.9 | 45 | 5583 |
| C35M01 | ATAC-seq | paired | train | 106 | ens | 0.97 | 0.54 | 0.63 | 0.19 | 0.36 | 6.4 | 11.8 | 47 | 1810 |
| C35M01 | ATAC-seq | paired | train | 106 | seed0 | 0.97 | 0.55 | 0.64 | 0.19 | 0.36 | 6.5 | 11.8 | 44 | 1810 |
| C35M01 | ATAC-seq | paired | train | 106 | seed1 | 0.97 | 0.49 | 0.58 | 0.17 | 0.33 | 5.8 | 11.8 | 44 | 1810 |
| C35M01 | ATAC-seq | paired | train | 106 | seed2 | 0.97 | 0.59 | 0.69 | 0.20 | 0.39 | 7.0 | 11.8 | 53 | 1810 |
| C45M01 | ATAC-seq | paired | train | 72 | ens | 1.00 | 0.86 | 1.01 | 0.54 | 0.73 | 6.2 | 7.3 | 47 | 2242 |
| C45M01 | ATAC-seq | paired | train | 72 | seed0 | 1.00 | 0.87 | 1.02 | 0.53 | 0.72 | 6.3 | 7.3 | 44 | 2242 |
| C45M01 | ATAC-seq | paired | train | 72 | seed1 | 0.99 | 0.80 | 0.94 | 0.50 | 0.68 | 5.8 | 7.3 | 45 | 2242 |
| C45M01 | ATAC-seq | paired | train | 72 | seed2 | 0.99 | 0.91 | 1.07 | 0.58 | 0.79 | 6.6 | 7.3 | 51 | 2242 |
| C34M02 | DNase-seq | paired | val | 400 | ens | 0.86 | 0.74 | 0.89 | 0.22 | 1.70 | 20.9 | 28.2 | 174 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed0 | 0.85 | 0.80 | 0.95 | 0.24 | 1.79 | 22.5 | 28.2 | 158 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed1 | 0.94 | 0.82 | 0.98 | 0.23 | 1.72 | 23.3 | 28.2 | 177 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed2 | 0.79 | 0.63 | 0.78 | 0.22 | 1.68 | 17.7 | 28.2 | 186 | 284 |
| C50M02 | DNase-seq | paired | val | 176 | ens | 1.04 | 2.88 | 3.55 | 2.22 | 7.52 | 21.3 | 7.4 | 171 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed0 | 0.99 | 3.08 | 3.75 | 2.30 | 7.81 | 22.7 | 7.4 | 155 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed1 | 1.15 | 2.98 | 3.68 | 2.22 | 7.52 | 22.0 | 7.4 | 172 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed2 | 0.96 | 2.64 | 3.34 | 2.19 | 7.43 | 19.5 | 7.4 | 186 | 325 |
| C03M02 | DNase-seq | single | val | 44 | ens | 1.02 | 0.82 | 1.00 | 0.37 | 0.37 | 13.0 | 14.1 | 101 | 71 |
| C03M02 | DNase-seq | single | val | 44 | seed0 | 1.03 | 0.86 | 1.04 | 0.38 | 0.38 | 13.3 | 14.1 | 93 | 71 |
| C03M02 | DNase-seq | single | val | 44 | seed1 | 0.96 | 0.79 | 0.95 | 0.35 | 0.35 | 12.6 | 14.1 | 92 | 71 |
| C03M02 | DNase-seq | single | val | 44 | seed2 | 1.06 | 0.83 | 1.02 | 0.40 | 0.40 | 13.3 | 14.1 | 120 | 71 |
| C31M18 | H3K36me3 | paired | train | 106 | ens | 0.98 | 1.49 | 2.03 | 2.36 | 3.99 | 8.0 | 5.4 | 41 | 403 |
| C31M18 | H3K36me3 | paired | train | 106 | seed0 | 0.95 | 1.81 | 2.51 | 3.32 | 5.69 | 9.8 | 5.4 | 53 | 403 |
| C31M18 | H3K36me3 | paired | train | 106 | seed1 | 1.05 | 1.25 | 1.71 | 1.74 | 2.91 | 6.7 | 5.4 | 39 | 403 |
| C31M18 | H3K36me3 | paired | train | 106 | seed2 | 0.93 | 1.42 | 1.93 | 2.13 | 3.59 | 7.7 | 5.4 | 29 | 403 |
| C31M20 | H3K4me1 | paired | train | 80 | ens | 1.15 | 1.24 | 2.07 | 1.37 | 1.80 | 10.9 | 8.8 | 25 | 183 |
| C31M20 | H3K4me1 | paired | train | 80 | seed0 | 1.19 | 1.50 | 2.56 | 1.90 | 2.50 | 13.2 | 8.8 | 31 | 183 |
| C31M20 | H3K4me1 | paired | train | 80 | seed1 | 1.19 | 1.18 | 1.93 | 1.22 | 1.60 | 10.4 | 8.8 | 24 | 183 |
| C31M20 | H3K4me1 | paired | train | 80 | seed2 | 1.05 | 1.08 | 1.82 | 1.10 | 1.43 | 9.4 | 8.8 | 25 | 183 |
| C31M03 | H2AFZ | paired | train | 97 | ens | 0.98 | 1.38 | 1.79 | 1.76 | 2.74 | 8.5 | 6.2 | 39 | 225 |
| C31M03 | H2AFZ | paired | train | 97 | seed0 | 0.91 | 1.54 | 2.03 | 2.01 | 3.15 | 9.5 | 6.2 | 51 | 225 |
| C31M03 | H2AFZ | paired | train | 97 | seed1 | 0.95 | 1.34 | 1.73 | 1.74 | 2.71 | 8.3 | 6.2 | 39 | 225 |
| C31M03 | H2AFZ | paired | train | 97 | seed2 | 1.08 | 1.26 | 1.63 | 1.56 | 2.41 | 7.8 | 6.2 | 28 | 225 |
| C31M21 | H3K4me2 | paired | train | 101 | ens | 1.06 | 1.13 | 1.64 | 1.13 | 1.87 | 17.4 | 15.4 | 40 | 170 |
| C31M21 | H3K4me2 | paired | train | 101 | seed0 | 0.98 | 1.10 | 1.60 | 1.02 | 1.68 | 16.9 | 15.4 | 39 | 170 |
| C31M21 | H3K4me2 | paired | train | 101 | seed1 | 1.00 | 1.33 | 1.87 | 1.51 | 2.50 | 20.5 | 15.4 | 45 | 170 |
| C31M21 | H3K4me2 | paired | train | 101 | seed2 | 1.21 | 0.97 | 1.48 | 0.91 | 1.50 | 14.9 | 15.4 | 36 | 170 |

Depth trend, all histone (3-seed mean, n = 46): log(model / data at the model's top 1%) changes by +0.152 (SE 0.078) per doubling of the reads; r = +0.28.

Depth trend, single-end histone (3-seed mean, n = 41): log(model / data at the model's top 1%) changes by +0.097 (SE 0.085) per doubling of the reads; r = +0.18.

## 4. Covariate sweep of the final models (chr21; `rows/sweep.tsv`)

The request was changed and nothing else: dm2 = depth / 4, dm1 = depth / 2, dp1 = depth x 2, flip = the run-type flag inverted. The core is a density at the requested depth, so a model with an exact depth multiplier gives ratio 1.

| request | group | seed | n | core top-1% mean, changed / unchanged (geometric mean) | at the model's top 1%, unchanged | at the model's top 1%, changed |
|---|---|---|---|---|---|---|
| dm2 | ATAC-seq | seed0 | 4 | 1.10 | 0.63 | 0.69 |
| dm2 | ATAC-seq | seed1 | 4 | 1.07 | 0.57 | 0.62 |
| dm2 | ATAC-seq | seed2 | 4 | 0.93 | 0.68 | 0.63 |
| dm2 | paired-end histone | seed0 | 4 | 0.95 | 2.54 | 2.44 |
| dm2 | paired-end histone | seed1 | 4 | 0.93 | 2.23 | 2.06 |
| dm2 | paired-end histone | seed2 | 4 | 0.96 | 2.10 | 2.05 |
| dm1 | ATAC-seq | seed0 | 4 | 1.04 | 0.63 | 0.66 |
| dm1 | ATAC-seq | seed1 | 4 | 1.03 | 0.57 | 0.59 |
| dm1 | ATAC-seq | seed2 | 4 | 0.96 | 0.68 | 0.65 |
| dm1 | paired-end histone | seed0 | 4 | 0.97 | 2.54 | 2.48 |
| dm1 | paired-end histone | seed1 | 4 | 0.96 | 2.23 | 2.13 |
| dm1 | paired-end histone | seed2 | 4 | 1.00 | 2.10 | 2.10 |
| dp1 | ATAC-seq | seed0 | 4 | 0.97 | 0.63 | 0.61 |
| dp1 | ATAC-seq | seed1 | 4 | 0.98 | 0.57 | 0.56 |
| dp1 | ATAC-seq | seed2 | 4 | 1.04 | 0.68 | 0.70 |
| dp1 | paired-end histone | seed0 | 4 | 1.03 | 2.54 | 2.61 |
| dp1 | paired-end histone | seed1 | 4 | 1.05 | 2.23 | 2.34 |
| dp1 | paired-end histone | seed2 | 4 | 0.99 | 2.10 | 2.07 |
| flip | ATAC-seq | seed0 | 4 | 0.95 | 0.63 | 0.60 |
| flip | ATAC-seq | seed1 | 4 | 0.86 | 0.57 | 0.50 |
| flip | ATAC-seq | seed2 | 4 | 0.92 | 0.68 | 0.62 |
| flip | paired-end histone | seed0 | 4 | 0.79 | 2.54 | 1.96 |
| flip | paired-end histone | seed1 | 4 | 0.98 | 2.23 | 2.22 |
| flip | paired-end histone | seed2 | 4 | 0.86 | 2.10 | 1.80 |

## 5. Pilot arms on the 12 fault libraries and the guard (`rows/arms.tsv`, `rows/guard.tsv`)

Geometric means over the 4 libraries of a group. Guard: mean log(mse / mean baseline mse) over the validation experiments (count in brackets).

| arm | source | libraries | atac_top1_count | atac_calib | atac_top1_signal | pe_top1_signal | pe_calib | pe_top1_count | pe_mean_signal | se_top1_signal | se_calib | guard |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pl_size | s0 | 12 | 0.41 | 0.46 | 0.17 | 1.20 | 1.60 | 1.13 | 1.10 | 0.66 | 1.01 | -0.030 (15) |
| pt_a_in | s0 | 12 | 0.44 | 0.51 | 0.19 | 0.87 | 1.38 | 0.93 | 0.84 | 0.58 | 1.00 | -0.007 (15) |
| pt_a_pyr | s0 | 12 | 0.43 | 0.49 | 0.19 | 1.21 | 1.62 | 1.07 | 1.06 | 0.55 | 0.95 | +0.033 (15) |
| sg_base | b0 | 12 | 0.45 | 0.52 | 0.20 | 0.87 | 1.38 | 0.94 | 0.89 | 0.54 | 0.91 | -0.041 (15) |
| sg_base | b1 | 12 | 0.51 | 0.59 | 0.22 | 1.23 | 1.67 | 1.14 | 1.18 | 0.77 | 1.24 | -0.011 (15) |
| sg_base | b2 | 12 | 0.54 | 0.62 | 0.25 | 1.17 | 1.63 | 1.14 | 1.20 | 0.65 | 1.07 | -0.001 (15) |
| sg_base | b3 | 12 | 0.51 | 0.59 | 0.23 | 1.47 | 2.00 | 1.31 | 1.36 | 0.89 | 1.36 | -0.013 (15) |
| sg_base | ens | 12 | 0.50 | 0.58 | 0.23 | 1.18 | 1.65 | 1.13 | 1.14 | 0.71 | 1.13 | -0.027 (15) |
| baseline | mean of seeds | 4 | 0.50 | 0.58 | 0.23 | 1.17 | 1.65 | 1.13 | 1.14 | 0.70 | 1.13 | 0 |
| noise floor | 2 x SD, log | 4 | 0.155 | 0.156 | 0.216 | 0.432 | 0.303 | 0.268 | 0.365 | 0.441 | 0.345 | 0.034 |

Verdicts by the pass rule of `PREREG.md` (gain = move of |log ratio| toward 0):

| arm | source | ATAC-seq top 1%, count | gain | fault 1 | paired-end top 1%, signal | gain | fault 2 | paired-end, at the model's top 1%, count (not preregistered as primary) | gain | fault 2, second measure | guard | guard verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pl_size | s0 | 0.50 to 0.41 | -0.215 (floor 0.155) | worse | 1.17 to 1.20 | -0.032 (floor 0.432) | inside the floor | 1.65 to 1.60 | +0.030 (floor 0.303) | inside the floor | -0.030 (chr21 only; floor 0.036) | ok |
| pt_a_in | s0 | 0.50 to 0.44 | -0.130 (floor 0.155) | inside the floor | 1.17 to 0.87 | +0.012 (floor 0.432) | inside the floor | 1.65 to 1.38 | +0.178 (floor 0.303) | inside the floor | -0.007 (floor 0.034) | ok |
| pt_a_pyr | s0 | 0.50 to 0.43 | -0.168 (floor 0.155) | worse | 1.17 to 1.21 | -0.034 (floor 0.432) | inside the floor | 1.65 to 1.62 | +0.017 (floor 0.303) | inside the floor | +0.033 (floor 0.034) | ok |
