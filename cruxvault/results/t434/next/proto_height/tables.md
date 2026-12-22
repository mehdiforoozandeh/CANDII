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
| DNase-seq | mixed | train | 1 | 0.71 [0.71, 0.71] | 0.20 [0.20, 0.20] | 0.28 [0.28, 0.28] | - | - | 0 | 1 |
| DNase-seq | paired | train | 10 | 0.98 [0.84, 1.07] | 1.50 [0.57, 3.88] | 1.90 [0.67, 6.21] | 0.91 [0.91, 0.91] | 0.72 [0.72, 0.72] | 6 | 0 |
| DNase-seq | paired | val | 2 | 0.95 [0.86, 1.04] | 1.81 [0.74, 2.88] | 2.22 [0.89, 3.55] | 1.22 [0.22, 2.22] | 0.58 [0.30, 0.85] | 1 | 0 |
| DNase-seq | single | train | 10 | 0.92 [0.78, 1.01] | 0.46 [0.31, 1.08] | 0.82 [0.43, 1.62] | 0.16 [0.10, 0.40] | 0.34 [0.28, 0.56] | 1 | 5 |
| DNase-seq | single | val | 1 | 1.02 [1.02, 1.02] | 0.82 [0.82, 0.82] | 1.00 [1.00, 1.00] | 0.37 [0.37, 0.37] | 0.60 [0.60, 0.60] | 0 | 0 |
| broad histone | mixed | train | 5 | 0.98 [0.87, 1.02] | 0.59 [0.50, 1.15] | 1.28 [0.72, 1.59] | 0.74 [0.36, 1.83] | 0.85 [0.67, 1.14] | 1 | 0 |
| broad histone | paired | train | 2 | 1.06 [0.98, 1.15] | 1.36 [1.24, 1.49] | 2.05 [2.03, 2.07] | 1.87 [1.37, 2.36] | 1.45 [1.40, 1.50] | 2 | 0 |
| broad histone | single | train | 6 | 1.09 [0.88, 1.22] | 1.02 [0.38, 2.17] | 1.67 [0.49, 3.13] | 1.04 [0.20, 2.29] | 1.00 [0.52, 1.34] | 3 | 2 |
| broad histone | single | val | 19 | 0.96 [0.83, 1.26] | 0.59 [0.23, 1.51] | 0.88 [0.29, 2.33] | 0.41 [0.11, 1.11] | 0.77 [0.36, 0.89] | 4 | 4 |
| narrow histone | mixed | train | 2 | 1.01 [0.99, 1.03] | 0.52 [0.46, 0.58] | 0.66 [0.61, 0.70] | 0.32 [0.26, 0.37] | 0.66 [0.62, 0.71] | 0 | 1 |
| narrow histone | mixed | val | 1 | 1.07 [1.07, 1.07] | 0.59 [0.59, 0.59] | 0.66 [0.66, 0.66] | 0.45 [0.45, 0.45] | 0.76 [0.76, 0.76] | 0 | 1 |
| narrow histone | paired | train | 2 | 1.02 [0.98, 1.06] | 1.25 [1.13, 1.38] | 1.71 [1.64, 1.79] | 1.44 [1.13, 1.76] | 0.94 [0.92, 0.97] | 2 | 0 |
| narrow histone | single | train | 8 | 1.00 [0.97, 1.06] | 0.63 [0.24, 1.45] | 0.76 [0.31, 2.36] | 0.53 [0.11, 1.98] | 0.76 [0.27, 1.17] | 1 | 4 |
| narrow histone | single | val | 22 | 0.98 [0.81, 1.14] | 0.77 [0.35, 2.07] | 1.01 [0.39, 2.98] | 0.53 [0.21, 2.77] | 0.86 [0.51, 1.45] | 2 | 5 |

## 2. Final models, source seed0 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.98 [0.95, 1.00] | 0.53 [0.26, 0.87] | 0.60 [0.29, 1.02] | 0.27 [0.06, 0.53] | 0.54 [0.28, 0.69] | 0 | 3 |
| DNase-seq | mixed | train | 1 | 0.76 [0.76, 0.76] | 0.22 [0.22, 0.22] | 0.30 [0.30, 0.30] | - | - | 0 | 1 |
| DNase-seq | paired | train | 10 | 0.95 [0.80, 1.03] | 1.59 [0.60, 4.02] | 1.93 [0.73, 6.19] | 0.91 [0.91, 0.91] | 0.69 [0.69, 0.69] | 7 | 0 |
| DNase-seq | paired | val | 2 | 0.92 [0.85, 0.99] | 1.94 [0.80, 3.08] | 2.35 [0.95, 3.75] | 1.27 [0.24, 2.30] | 0.57 [0.30, 0.84] | 1 | 0 |
| DNase-seq | single | train | 10 | 0.95 [0.83, 1.05] | 0.48 [0.33, 1.08] | 0.86 [0.46, 1.60] | 0.17 [0.10, 0.40] | 0.35 [0.29, 0.56] | 1 | 3 |
| DNase-seq | single | val | 1 | 1.03 [1.03, 1.03] | 0.86 [0.86, 0.86] | 1.04 [1.04, 1.04] | 0.38 [0.38, 0.38] | 0.60 [0.60, 0.60] | 0 | 0 |
| broad histone | mixed | train | 5 | 0.84 [0.81, 0.98] | 0.58 [0.50, 1.20] | 1.23 [0.71, 1.67] | 0.83 [0.32, 1.95] | 0.82 [0.60, 1.09] | 2 | 0 |
| broad histone | paired | train | 2 | 1.07 [0.95, 1.19] | 1.66 [1.50, 1.81] | 2.54 [2.51, 2.56] | 2.61 [1.90, 3.32] | 1.77 [1.66, 1.87] | 2 | 0 |
| broad histone | single | train | 6 | 1.08 [0.88, 1.22] | 1.03 [0.38, 2.32] | 1.63 [0.47, 3.29] | 1.09 [0.21, 2.68] | 0.98 [0.48, 1.40] | 3 | 1 |
| broad histone | single | val | 19 | 0.97 [0.78, 1.23] | 0.57 [0.21, 1.60] | 0.91 [0.26, 2.47] | 0.41 [0.10, 1.23] | 0.77 [0.34, 0.87] | 3 | 4 |
| narrow histone | mixed | train | 2 | 1.01 [0.98, 1.04] | 0.56 [0.49, 0.63] | 0.71 [0.66, 0.76] | 0.33 [0.26, 0.39] | 0.65 [0.61, 0.68] | 0 | 1 |
| narrow histone | mixed | val | 1 | 1.11 [1.11, 1.11] | 0.67 [0.67, 0.67] | 0.74 [0.74, 0.74] | 0.51 [0.51, 0.51] | 0.82 [0.82, 0.82] | 0 | 0 |
| narrow histone | paired | train | 2 | 0.94 [0.91, 0.98] | 1.32 [1.10, 1.54] | 1.82 [1.60, 2.03] | 1.51 [1.02, 2.01] | 0.83 [0.82, 0.83] | 2 | 0 |
| narrow histone | single | train | 8 | 1.00 [0.95, 1.12] | 0.70 [0.26, 1.60] | 0.84 [0.29, 2.56] | 0.53 [0.14, 2.28] | 0.73 [0.31, 1.20] | 1 | 4 |
| narrow histone | single | val | 22 | 0.98 [0.79, 1.13] | 0.76 [0.35, 2.20] | 1.02 [0.38, 3.17] | 0.53 [0.17, 2.80] | 0.80 [0.48, 1.38] | 2 | 5 |

## 2. Final models, source seed1 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.97 [0.95, 0.99] | 0.48 [0.23, 0.80] | 0.55 [0.26, 0.94] | 0.25 [0.05, 0.50] | 0.53 [0.28, 0.68] | 0 | 3 |
| DNase-seq | mixed | train | 1 | 0.72 [0.72, 0.72] | 0.19 [0.19, 0.19] | 0.28 [0.28, 0.28] | - | - | 0 | 1 |
| DNase-seq | paired | train | 10 | 1.09 [0.91, 1.18] | 1.55 [0.61, 4.03] | 1.98 [0.73, 6.47] | 0.89 [0.89, 0.89] | 0.74 [0.74, 0.74] | 6 | 0 |
| DNase-seq | paired | val | 2 | 1.05 [0.94, 1.15] | 1.90 [0.82, 2.98] | 2.33 [0.98, 3.68] | 1.22 [0.23, 2.22] | 0.61 [0.32, 0.90] | 1 | 0 |
| DNase-seq | single | train | 10 | 0.93 [0.77, 1.05] | 0.47 [0.32, 1.15] | 0.84 [0.43, 1.75] | 0.15 [0.09, 0.39] | 0.34 [0.27, 0.56] | 1 | 4 |
| DNase-seq | single | val | 1 | 0.96 [0.96, 0.96] | 0.79 [0.79, 0.79] | 0.95 [0.95, 0.95] | 0.35 [0.35, 0.35] | 0.57 [0.57, 0.57] | 0 | 0 |
| broad histone | mixed | train | 5 | 1.02 [0.93, 1.08] | 0.61 [0.58, 1.12] | 1.42 [0.77, 1.62] | 0.75 [0.41, 1.83] | 0.95 [0.76, 1.27] | 1 | 0 |
| broad histone | paired | train | 2 | 1.12 [1.05, 1.19] | 1.22 [1.18, 1.25] | 1.82 [1.71, 1.93] | 1.48 [1.22, 1.74] | 1.49 [1.42, 1.57] | 2 | 0 |
| broad histone | single | train | 6 | 1.11 [0.90, 1.23] | 1.04 [0.42, 2.17] | 1.80 [0.58, 3.32] | 1.07 [0.21, 2.26] | 1.05 [0.57, 1.37] | 3 | 1 |
| broad histone | single | val | 19 | 0.98 [0.79, 1.27] | 0.64 [0.27, 1.55] | 0.98 [0.37, 2.43] | 0.48 [0.13, 1.15] | 0.86 [0.36, 0.95] | 5 | 4 |
| narrow histone | mixed | train | 2 | 0.92 [0.91, 0.93] | 0.55 [0.52, 0.58] | 0.70 [0.68, 0.71] | 0.37 [0.34, 0.40] | 0.64 [0.59, 0.69] | 0 | 0 |
| narrow histone | mixed | val | 1 | 0.96 [0.96, 0.96] | 0.63 [0.63, 0.63] | 0.70 [0.70, 0.70] | 0.52 [0.52, 0.52] | 0.71 [0.71, 0.71] | 0 | 0 |
| narrow histone | paired | train | 2 | 0.98 [0.95, 1.00] | 1.34 [1.33, 1.34] | 1.80 [1.73, 1.87] | 1.63 [1.51, 1.74] | 1.07 [0.96, 1.17] | 2 | 0 |
| narrow histone | single | train | 8 | 1.00 [0.97, 1.09] | 0.68 [0.25, 1.47] | 0.82 [0.40, 2.46] | 0.68 [0.12, 1.98] | 0.86 [0.28, 1.19] | 1 | 2 |
| narrow histone | single | val | 22 | 0.98 [0.80, 1.27] | 0.83 [0.31, 2.06] | 1.03 [0.35, 3.00] | 0.60 [0.18, 3.05] | 0.91 [0.54, 1.48] | 3 | 6 |

## 2. Final models, source seed2 (`rows/final.tsv`)

Median [min, max] over the experiments of a group. Count space: the model's count mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of the model / top-1% mean of the data. `at the model's top 1%` = model / data, both averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal space: model alone, run-type tag cap, against the official track.

| assay | run type | role | n | whole track, count | top 1%, count | at the model's top 1%, count | top 1%, signal | whole track, signal | n above 1.5 at the model's top | n below 0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired | train | 4 | 0.98 [0.95, 1.01] | 0.56 [0.29, 0.91] | 0.64 [0.33, 1.07] | 0.27 [0.07, 0.58] | 0.52 [0.27, 0.67] | 0 | 2 |
| DNase-seq | mixed | train | 1 | 0.63 [0.63, 0.63] | 0.18 [0.18, 0.18] | 0.24 [0.24, 0.24] | - | - | 0 | 1 |
| DNase-seq | paired | train | 10 | 0.89 [0.78, 1.00] | 1.40 [0.49, 3.68] | 1.83 [0.60, 6.14] | 0.95 [0.95, 0.95] | 0.73 [0.73, 0.73] | 6 | 2 |
| DNase-seq | paired | val | 2 | 0.88 [0.79, 0.96] | 1.63 [0.63, 2.64] | 2.06 [0.78, 3.34] | 1.21 [0.22, 2.19] | 0.56 [0.29, 0.82] | 1 | 0 |
| DNase-seq | single | train | 10 | 0.85 [0.73, 1.01] | 0.42 [0.29, 1.00] | 0.73 [0.41, 1.49] | 0.17 [0.10, 0.41] | 0.32 [0.26, 0.57] | 0 | 5 |
| DNase-seq | single | val | 1 | 1.06 [1.06, 1.06] | 0.83 [0.83, 0.83] | 1.02 [1.02, 1.02] | 0.40 [0.40, 0.40] | 0.64 [0.64, 0.64] | 0 | 0 |
| broad histone | mixed | train | 5 | 0.96 [0.86, 1.09] | 0.58 [0.43, 1.13] | 1.23 [0.65, 1.53] | 0.67 [0.34, 1.75] | 0.80 [0.66, 1.08] | 1 | 1 |
| broad histone | paired | train | 2 | 0.99 [0.93, 1.05] | 1.25 [1.08, 1.42] | 1.88 [1.82, 1.93] | 1.61 [1.10, 2.13] | 1.17 [1.14, 1.20] | 2 | 0 |
| broad histone | single | train | 6 | 1.05 [0.88, 1.20] | 0.99 [0.36, 2.07] | 1.64 [0.48, 3.06] | 0.99 [0.18, 2.03] | 0.98 [0.50, 1.29] | 3 | 2 |
| broad histone | single | val | 19 | 0.92 [0.85, 1.28] | 0.53 [0.22, 1.39] | 0.82 [0.27, 2.13] | 0.38 [0.10, 0.96] | 0.75 [0.39, 0.89] | 3 | 5 |
| narrow histone | mixed | train | 2 | 1.09 [1.05, 1.14] | 0.47 [0.38, 0.55] | 0.60 [0.53, 0.67] | 0.28 [0.19, 0.36] | 0.72 [0.67, 0.78] | 0 | 2 |
| narrow histone | mixed | val | 1 | 1.12 [1.12, 1.12] | 0.48 [0.48, 0.48] | 0.55 [0.55, 0.55] | 0.33 [0.33, 0.33] | 0.79 [0.79, 0.79] | 0 | 1 |
| narrow histone | paired | train | 2 | 1.14 [1.08, 1.21] | 1.11 [0.97, 1.26] | 1.56 [1.48, 1.63] | 1.23 [0.91, 1.56] | 1.00 [0.98, 1.02] | 1 | 0 |
| narrow histone | single | train | 8 | 1.01 [0.97, 1.06] | 0.52 [0.19, 1.28] | 0.63 [0.26, 2.11] | 0.40 [0.08, 1.72] | 0.72 [0.24, 1.11] | 1 | 4 |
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
| C08M02 | DNase-seq | mixed | train | 303 | ens | 0.71 | 0.20 | 0.28 | nan | nan | 12.7 | 34.3 | 115 | 568 |
| C08M02 | DNase-seq | mixed | train | 303 | seed0 | 0.76 | 0.22 | 0.30 | nan | nan | 12.9 | 34.3 | 102 | 568 |
| C08M02 | DNase-seq | mixed | train | 303 | seed1 | 0.72 | 0.19 | 0.28 | nan | nan | 12.4 | 34.3 | 106 | 568 |
| C08M02 | DNase-seq | mixed | train | 303 | seed2 | 0.63 | 0.18 | 0.24 | nan | nan | 12.9 | 34.3 | 139 | 568 |
| C02M02 | DNase-seq | paired | train | 480 | ens | 1.04 | 2.49 | 3.42 | nan | nan | 21.7 | 8.7 | 190 | 275 |
| C02M02 | DNase-seq | paired | train | 480 | seed0 | 0.98 | 2.59 | 3.51 | nan | nan | 22.6 | 8.7 | 179 | 275 |
| C02M02 | DNase-seq | paired | train | 480 | seed1 | 1.17 | 2.76 | 3.75 | nan | nan | 24.1 | 8.7 | 198 | 275 |
| C02M02 | DNase-seq | paired | train | 480 | seed2 | 0.96 | 2.18 | 3.13 | nan | nan | 19.0 | 8.7 | 193 | 275 |
| C18M02 | DNase-seq | paired | train | 425 | ens | 0.95 | 0.94 | 1.21 | nan | nan | 19.9 | 21.1 | 187 | 780 |
| C18M02 | DNase-seq | paired | train | 425 | seed0 | 0.91 | 0.97 | 1.22 | nan | nan | 20.4 | 21.1 | 178 | 780 |
| C18M02 | DNase-seq | paired | train | 425 | seed1 | 1.08 | 1.02 | 1.30 | nan | nan | 21.5 | 21.1 | 189 | 780 |
| C18M02 | DNase-seq | paired | train | 425 | seed2 | 0.86 | 0.86 | 1.13 | nan | nan | 18.3 | 21.1 | 196 | 780 |
| C20M02 | DNase-seq | paired | train | 184 | ens | 1.04 | 1.88 | 2.19 | nan | nan | 20.8 | 11.0 | 178 | 712 |
| C20M02 | DNase-seq | paired | train | 184 | seed0 | 1.00 | 2.01 | 2.32 | nan | nan | 22.1 | 11.0 | 166 | 712 |
| C20M02 | DNase-seq | paired | train | 184 | seed1 | 1.10 | 1.90 | 2.20 | nan | nan | 21.0 | 11.0 | 178 | 712 |
| C20M02 | DNase-seq | paired | train | 184 | seed2 | 1.00 | 1.76 | 2.09 | nan | nan | 19.4 | 11.0 | 192 | 712 |
| C24M02 | DNase-seq | paired | train | 426 | ens | 0.86 | 0.59 | 0.67 | nan | nan | 22.7 | 38.7 | 179 | 643 |
| C24M02 | DNase-seq | paired | train | 426 | seed0 | 0.85 | 0.64 | 0.73 | nan | nan | 24.7 | 38.7 | 165 | 643 |
| C24M02 | DNase-seq | paired | train | 426 | seed1 | 0.92 | 0.65 | 0.73 | nan | nan | 25.2 | 38.7 | 182 | 643 |
| C24M02 | DNase-seq | paired | train | 426 | seed2 | 0.81 | 0.49 | 0.60 | nan | nan | 18.8 | 38.7 | 190 | 643 |
| C27M02 | DNase-seq | paired | train | 298 | ens | 0.84 | 0.57 | 0.70 | nan | nan | 20.0 | 34.9 | 181 | 620 |
| C27M02 | DNase-seq | paired | train | 298 | seed0 | 0.83 | 0.60 | 0.74 | nan | nan | 21.1 | 34.9 | 170 | 620 |
| C27M02 | DNase-seq | paired | train | 298 | seed1 | 0.91 | 0.61 | 0.75 | nan | nan | 21.2 | 34.9 | 182 | 620 |
| C27M02 | DNase-seq | paired | train | 298 | seed2 | 0.78 | 0.52 | 0.63 | nan | nan | 18.1 | 34.9 | 191 | 620 |
| C35M02 | DNase-seq | paired | train | 162 | ens | 1.02 | 1.69 | 2.14 | nan | nan | 20.2 | 12.0 | 175 | 547 |
| C35M02 | DNase-seq | paired | train | 162 | seed0 | 0.99 | 1.76 | 2.18 | nan | nan | 21.1 | 12.0 | 158 | 547 |
| C35M02 | DNase-seq | paired | train | 162 | seed1 | 1.12 | 1.76 | 2.24 | nan | nan | 21.1 | 12.0 | 179 | 547 |
| C35M02 | DNase-seq | paired | train | 162 | seed2 | 0.93 | 1.59 | 2.11 | nan | nan | 19.0 | 12.0 | 188 | 547 |
| C45M02 | DNase-seq | paired | train | 170 | ens | 1.05 | 3.88 | 6.21 | nan | nan | 18.9 | 4.9 | 174 | 498 |
| C45M02 | DNase-seq | paired | train | 170 | seed0 | 1.03 | 4.02 | 6.19 | nan | nan | 19.5 | 4.9 | 159 | 498 |
| C45M02 | DNase-seq | paired | train | 170 | seed1 | 1.16 | 4.03 | 6.47 | nan | nan | 19.6 | 4.9 | 180 | 498 |
| C45M02 | DNase-seq | paired | train | 170 | seed2 | 0.97 | 3.68 | 6.14 | nan | nan | 17.9 | 4.9 | 183 | 498 |
| C47M02 | DNase-seq | paired | train | 183 | ens | 1.07 | 2.01 | 2.52 | nan | nan | 20.7 | 10.3 | 172 | 652 |
| C47M02 | DNase-seq | paired | train | 183 | seed0 | 1.02 | 2.14 | 2.65 | nan | nan | 22.1 | 10.3 | 158 | 652 |
| C47M02 | DNase-seq | paired | train | 183 | seed1 | 1.18 | 2.04 | 2.58 | nan | nan | 21.0 | 10.3 | 173 | 652 |
| C47M02 | DNase-seq | paired | train | 183 | seed2 | 1.00 | 1.88 | 2.41 | nan | nan | 19.4 | 10.3 | 186 | 652 |
| C48M02 | DNase-seq | paired | train | 56 | ens | 0.87 | 1.26 | 1.65 | 0.91 | 1.01 | 17.9 | 14.2 | 161 | 772 |
| C48M02 | DNase-seq | paired | train | 56 | seed0 | 0.80 | 1.30 | 1.68 | 0.91 | 1.01 | 18.4 | 14.2 | 149 | 772 |
| C48M02 | DNase-seq | paired | train | 56 | seed1 | 0.95 | 1.32 | 1.75 | 0.89 | 0.99 | 18.7 | 14.2 | 160 | 772 |
| C48M02 | DNase-seq | paired | train | 56 | seed2 | 0.85 | 1.21 | 1.58 | 0.95 | 1.06 | 17.2 | 14.2 | 174 | 772 |
| C49M02 | DNase-seq | paired | train | 225 | ens | 0.89 | 1.32 | 1.46 | nan | nan | 20.0 | 15.2 | 173 | 292 |
| C49M02 | DNase-seq | paired | train | 225 | seed0 | 0.89 | 1.42 | 1.57 | nan | nan | 21.6 | 15.2 | 157 | 292 |
| C49M02 | DNase-seq | paired | train | 225 | seed1 | 0.97 | 1.33 | 1.48 | nan | nan | 20.2 | 15.2 | 175 | 292 |
| C49M02 | DNase-seq | paired | train | 225 | seed2 | 0.82 | 1.22 | 1.38 | nan | nan | 18.5 | 15.2 | 188 | 292 |
| C34M02 | DNase-seq | paired | val | 400 | ens | 0.86 | 0.74 | 0.89 | 0.22 | 1.70 | 20.9 | 28.2 | 174 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed0 | 0.85 | 0.80 | 0.95 | 0.24 | 1.79 | 22.5 | 28.2 | 158 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed1 | 0.94 | 0.82 | 0.98 | 0.23 | 1.72 | 23.3 | 28.2 | 177 | 284 |
| C34M02 | DNase-seq | paired | val | 400 | seed2 | 0.79 | 0.63 | 0.78 | 0.22 | 1.68 | 17.7 | 28.2 | 186 | 284 |
| C50M02 | DNase-seq | paired | val | 176 | ens | 1.04 | 2.88 | 3.55 | 2.22 | 7.52 | 21.3 | 7.4 | 171 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed0 | 0.99 | 3.08 | 3.75 | 2.30 | 7.81 | 22.7 | 7.4 | 155 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed1 | 1.15 | 2.98 | 3.68 | 2.22 | 7.52 | 22.0 | 7.4 | 172 | 325 |
| C50M02 | DNase-seq | paired | val | 176 | seed2 | 0.96 | 2.64 | 3.34 | 2.19 | 7.43 | 19.5 | 7.4 | 186 | 325 |
| C05M02 | DNase-seq | single | train | 66 | ens | 1.01 | 0.42 | 0.64 | 0.16 | 0.20 | 12.8 | 25.7 | 105 | 111 |
| C05M02 | DNase-seq | single | train | 66 | seed0 | 1.05 | 0.44 | 0.68 | 0.16 | 0.21 | 13.0 | 25.7 | 95 | 111 |
| C05M02 | DNase-seq | single | train | 66 | seed1 | 1.05 | 0.43 | 0.65 | 0.15 | 0.19 | 13.3 | 25.7 | 97 | 111 |
| C05M02 | DNase-seq | single | train | 66 | seed2 | 0.92 | 0.39 | 0.59 | 0.16 | 0.20 | 12.3 | 25.7 | 122 | 111 |
| C06M02 | DNase-seq | single | train | 57 | ens | 0.78 | 0.42 | 0.66 | 0.17 | 0.19 | 11.6 | 23.9 | 104 | 111 |
| C06M02 | DNase-seq | single | train | 57 | seed0 | 0.83 | 0.45 | 0.71 | 0.18 | 0.20 | 12.2 | 23.9 | 94 | 111 |
| C06M02 | DNase-seq | single | train | 57 | seed1 | 0.77 | 0.41 | 0.70 | 0.15 | 0.17 | 11.5 | 23.9 | 97 | 111 |
| C06M02 | DNase-seq | single | train | 57 | seed2 | 0.74 | 0.39 | 0.58 | 0.18 | 0.20 | 11.3 | 23.9 | 121 | 111 |
| C07M02 | DNase-seq | single | train | 29 | ens | 0.88 | 0.37 | 0.43 | 0.10 | 0.10 | 11.1 | 27.7 | 99 | 260 |
| C07M02 | DNase-seq | single | train | 29 | seed0 | 0.96 | 0.39 | 0.46 | 0.10 | 0.10 | 11.6 | 27.7 | 92 | 260 |
| C07M02 | DNase-seq | single | train | 29 | seed1 | 0.87 | 0.37 | 0.43 | 0.09 | 0.09 | 11.4 | 27.7 | 91 | 260 |
| C07M02 | DNase-seq | single | train | 29 | seed2 | 0.82 | 0.35 | 0.41 | 0.10 | 0.10 | 10.6 | 27.7 | 113 | 260 |
| C16M02 | DNase-seq | single | train | 79 | ens | 0.81 | 0.42 | 0.51 | 0.17 | 0.25 | 11.9 | 23.3 | 106 | 105 |
| C16M02 | DNase-seq | single | train | 79 | seed0 | 0.87 | 0.44 | 0.53 | 0.17 | 0.26 | 12.0 | 23.3 | 95 | 105 |
| C16M02 | DNase-seq | single | train | 79 | seed1 | 0.79 | 0.41 | 0.50 | 0.15 | 0.22 | 12.2 | 23.3 | 99 | 105 |
| C16M02 | DNase-seq | single | train | 79 | seed2 | 0.76 | 0.39 | 0.49 | 0.17 | 0.26 | 11.7 | 23.3 | 124 | 105 |
| C17M02 | DNase-seq | single | train | 62 | ens | 0.96 | 0.91 | 1.21 | 0.38 | 0.47 | 13.3 | 12.5 | 115 | 56 |
| C17M02 | DNase-seq | single | train | 62 | seed0 | 0.97 | 0.93 | 1.23 | 0.39 | 0.47 | 13.2 | 12.5 | 108 | 56 |
| C17M02 | DNase-seq | single | train | 62 | seed1 | 0.96 | 0.97 | 1.29 | 0.38 | 0.46 | 14.3 | 12.5 | 108 | 56 |
| C17M02 | DNase-seq | single | train | 62 | seed2 | 0.95 | 0.85 | 1.13 | 0.38 | 0.46 | 12.7 | 12.5 | 130 | 56 |
| C22M02 | DNase-seq | single | train | 48 | ens | 0.80 | 0.31 | 0.47 | 0.16 | 0.16 | 11.8 | 33.6 | 103 | 193 |
| C22M02 | DNase-seq | single | train | 48 | seed0 | 0.83 | 0.33 | 0.49 | 0.16 | 0.16 | 12.1 | 33.6 | 94 | 193 |
| C22M02 | DNase-seq | single | train | 48 | seed1 | 0.82 | 0.32 | 0.47 | 0.15 | 0.15 | 12.3 | 33.6 | 96 | 193 |
| C22M02 | DNase-seq | single | train | 48 | seed2 | 0.73 | 0.29 | 0.44 | 0.16 | 0.16 | 11.3 | 33.6 | 120 | 193 |
| C23M02 | DNase-seq | single | train | 190 | ens | 0.90 | 0.98 | 1.31 | 0.14 | 0.49 | 20.0 | 12.2 | 116 | 28 |
| C23M02 | DNase-seq | single | train | 190 | seed0 | 0.93 | 0.96 | 1.26 | 0.14 | 0.48 | 18.8 | 12.2 | 105 | 28 |
| C23M02 | DNase-seq | single | train | 190 | seed1 | 0.91 | 1.06 | 1.46 | 0.15 | 0.52 | 22.7 | 12.2 | 106 | 28 |
| C23M02 | DNase-seq | single | train | 190 | seed2 | 0.84 | 0.90 | 1.20 | 0.13 | 0.46 | 18.7 | 12.2 | 137 | 28 |
| C32M02 | DNase-seq | single | train | 66 | ens | 1.00 | 0.81 | 1.00 | 0.40 | 0.52 | 11.9 | 12.6 | 105 | 57 |
| C32M02 | DNase-seq | single | train | 66 | seed0 | 1.00 | 0.81 | 1.00 | 0.40 | 0.51 | 11.6 | 12.6 | 97 | 57 |
| C32M02 | DNase-seq | single | train | 66 | seed1 | 0.99 | 0.82 | 1.00 | 0.39 | 0.50 | 12.0 | 12.6 | 95 | 57 |
| C32M02 | DNase-seq | single | train | 66 | seed2 | 1.01 | 0.80 | 1.01 | 0.41 | 0.53 | 12.1 | 12.6 | 125 | 57 |
| C46M02 | DNase-seq | single | train | 155 | ens | 1.00 | 1.08 | 1.62 | 0.29 | 0.84 | 16.2 | 10.4 | 115 | 31 |
| C46M02 | DNase-seq | single | train | 155 | seed0 | 1.01 | 1.08 | 1.60 | 0.29 | 0.84 | 15.8 | 10.4 | 104 | 31 |
| C46M02 | DNase-seq | single | train | 155 | seed1 | 1.02 | 1.15 | 1.75 | 0.30 | 0.87 | 17.3 | 10.4 | 105 | 31 |
| C46M02 | DNase-seq | single | train | 155 | seed2 | 0.96 | 1.00 | 1.49 | 0.28 | 0.80 | 15.7 | 10.4 | 135 | 31 |
| C51M02 | DNase-seq | single | train | 64 | ens | 0.94 | 0.50 | 0.98 | 0.16 | 0.20 | 13.5 | 23.0 | 104 | 119 |
| C51M02 | DNase-seq | single | train | 64 | seed0 | 0.95 | 0.52 | 1.05 | 0.16 | 0.20 | 13.8 | 23.0 | 96 | 119 |
| C51M02 | DNase-seq | single | train | 64 | seed1 | 0.98 | 0.51 | 0.98 | 0.15 | 0.19 | 14.4 | 23.0 | 97 | 119 |
| C51M02 | DNase-seq | single | train | 64 | seed2 | 0.87 | 0.45 | 0.88 | 0.16 | 0.20 | 12.6 | 23.0 | 121 | 119 |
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

Depth trend, all histone (3-seed mean, n = 67): log(model / data at the model's top 1%) changes by +0.185 (SE 0.075) per doubling of the reads; r = +0.29.

Depth trend, single-end histone (3-seed mean, n = 55): log(model / data at the model's top 1%) changes by +0.177 (SE 0.088) per doubling of the reads; r = +0.27.

## 3b. The output range of the final models in the units of the network (`rows/ckptstat.tsv`, `rows/final.tsv`)

The network's output for a track is eta, and the count mean is m + eta x sqrt(m + m^2 / r), with m = depth / 2^24 x l (l and r are fixed per track before training). `needed` = the eta that gives the measured top-1% mean of the experiment; `predicted` = the eta of the model's top-1% mean. One row of the statistics = one experiment and one final model (n = 285; hidden training libraries and validation experiments). Correlation of log(needed) with log(model / data at the model's top 1%): -0.83. A part of this correlation is forced, because `needed` holds the measured height.

| needed eta (fifths) | n | median predicted eta | median top-1% count ratio | median model / data at the model's top 1% |
|---|---|---|---|---|
| 0.7 to 2.5 | 57 | 2.7 | 1.34 | 2.03 |
| 2.5 to 3.6 | 57 | 2.8 | 0.86 | 1.38 |
| 3.6 to 4.5 | 57 | 3.4 | 0.81 | 1.01 |
| 4.5 to 7.4 | 57 | 3.3 | 0.52 | 0.68 |
| 7.4 to 18.6 | 57 | 3.7 | 0.39 | 0.48 |

| assay | n | median r | median needed eta | median predicted eta | median top-1% count ratio | median model / data at the model's top 1% |
|---|---|---|---|---|---|---|
| H2BK15ac | 3 | 0.10 | 1.5 | 1.2 | 0.78 | 1.07 |
| H3K4ac | 3 | 0.22 | 2.0 | 2.1 | 1.09 | 1.44 |
| H3K79me1 | 3 | 0.15 | 2.5 | 1.6 | 0.76 | 2.06 |
| H3K14ac | 3 | 0.25 | 2.6 | 2.0 | 0.81 | 1.19 |
| H3K36me3 | 24 | 0.21 | 2.7 | 2.4 | 0.98 | 1.17 |
| H2AK5ac | 3 | 0.28 | 2.7 | 2.2 | 0.83 | 1.32 |
| H3K27me3 | 12 | 0.26 | 2.7 | 1.3 | 0.53 | 1.23 |
| H4K20me1 | 12 | 0.33 | 2.7 | 2.1 | 0.75 | 1.13 |
| H3K4me1 | 21 | 0.18 | 3.3 | 3.2 | 0.83 | 1.80 |
| H3K4me3 | 9 | 0.10 | 3.8 | 4.9 | 1.00 | 1.06 |
| H2AFZ | 21 | 0.23 | 4.0 | 3.1 | 0.75 | 0.97 |
| H3K27ac | 15 | 0.12 | 4.2 | 3.7 | 0.81 | 1.01 |
| H3K79me2 | 12 | 0.30 | 4.3 | 2.9 | 0.62 | 0.77 |
| DNase-seq | 72 | 0.10 | 4.3 | 5.4 | 0.85 | 1.09 |
| H3K9me3 | 9 | 0.28 | 4.5 | 1.0 | 0.29 | 0.56 |
| H3K4me2 | 21 | 0.10 | 4.5 | 4.4 | 0.83 | 1.03 |
| H2BK5ac | 3 | 0.11 | 4.6 | 3.3 | 0.60 | 0.69 |
| H3K9ac | 12 | 0.10 | 4.9 | 3.0 | 0.50 | 0.67 |
| H3K18ac | 3 | 0.17 | 5.9 | 2.7 | 0.47 | 0.55 |
| H3F3A | 3 | 2.88 | 6.8 | 2.9 | 0.50 | 0.72 |
| H4K8ac | 3 | 0.12 | 7.4 | 3.0 | 0.39 | 0.43 |
| ATAC-seq | 12 | 0.52 | 7.6 | 3.3 | 0.52 | 0.58 |
| H2BK12ac | 3 | 0.21 | 8.5 | 3.3 | 0.40 | 0.48 |
| H4K91ac | 3 | 0.24 | 10.5 | 3.1 | 0.35 | 0.38 |

## 4. Covariate sweep of the final models (chr21; `rows/sweep.tsv`)

The request was changed and nothing else: dm2 = depth / 4, dm1 = depth / 2, dp1 = depth x 2, flip = the run-type flag inverted, own = every covariate is the record of the library itself (the standard request takes laboratory, platform and the other covariates from the typical training experiment of the assay class). The core is a density at the requested depth, so a model with an exact depth multiplier gives ratio 1.

| request | group | seed | n | core top-1% mean, changed / unchanged (geometric mean) | at the model's top 1%, unchanged | at the model's top 1%, changed |
|---|---|---|---|---|---|---|
| dm2 | ATAC-seq | seed0 | 4 | 1.10 | 0.63 | 0.69 |
| dm2 | ATAC-seq | seed1 | 4 | 1.07 | 0.57 | 0.62 |
| dm2 | ATAC-seq | seed2 | 4 | 0.93 | 0.68 | 0.63 |
| dm2 | paired-end histone | seed0 | 4 | 0.95 | 2.54 | 2.44 |
| dm2 | paired-end histone | seed1 | 4 | 0.93 | 2.23 | 2.06 |
| dm2 | paired-end histone | seed2 | 4 | 0.96 | 2.10 | 2.05 |
| dm2 | single-end histone | seed0 | 4 | 0.96 | 1.23 | 1.19 |
| dm2 | single-end histone | seed1 | 4 | 1.00 | 1.35 | 1.35 |
| dm2 | single-end histone | seed2 | 4 | 1.08 | 1.07 | 1.15 |
| dm1 | ATAC-seq | seed0 | 4 | 1.04 | 0.63 | 0.66 |
| dm1 | ATAC-seq | seed1 | 4 | 1.03 | 0.57 | 0.59 |
| dm1 | ATAC-seq | seed2 | 4 | 0.96 | 0.68 | 0.65 |
| dm1 | paired-end histone | seed0 | 4 | 0.97 | 2.54 | 2.48 |
| dm1 | paired-end histone | seed1 | 4 | 0.96 | 2.23 | 2.13 |
| dm1 | paired-end histone | seed2 | 4 | 1.00 | 2.10 | 2.10 |
| dm1 | single-end histone | seed0 | 4 | 0.97 | 1.23 | 1.20 |
| dm1 | single-end histone | seed1 | 4 | 1.00 | 1.35 | 1.35 |
| dm1 | single-end histone | seed2 | 4 | 1.04 | 1.07 | 1.11 |
| dp1 | ATAC-seq | seed0 | 4 | 0.97 | 0.63 | 0.61 |
| dp1 | ATAC-seq | seed1 | 4 | 0.98 | 0.57 | 0.56 |
| dp1 | ATAC-seq | seed2 | 4 | 1.04 | 0.68 | 0.70 |
| dp1 | paired-end histone | seed0 | 4 | 1.03 | 2.54 | 2.61 |
| dp1 | paired-end histone | seed1 | 4 | 1.05 | 2.23 | 2.34 |
| dp1 | paired-end histone | seed2 | 4 | 0.99 | 2.10 | 2.07 |
| dp1 | single-end histone | seed0 | 4 | 1.03 | 1.23 | 1.26 |
| dp1 | single-end histone | seed1 | 4 | 1.01 | 1.35 | 1.36 |
| dp1 | single-end histone | seed2 | 4 | 0.98 | 1.07 | 1.05 |
| flip | ATAC-seq | seed0 | 4 | 0.95 | 0.63 | 0.60 |
| flip | ATAC-seq | seed1 | 4 | 0.86 | 0.57 | 0.50 |
| flip | ATAC-seq | seed2 | 4 | 0.92 | 0.68 | 0.62 |
| flip | paired-end histone | seed0 | 4 | 0.79 | 2.54 | 1.96 |
| flip | paired-end histone | seed1 | 4 | 0.98 | 2.23 | 2.22 |
| flip | paired-end histone | seed2 | 4 | 0.86 | 2.10 | 1.80 |
| flip | single-end histone | seed0 | 4 | 1.17 | 1.23 | 1.45 |
| flip | single-end histone | seed1 | 4 | 0.98 | 1.35 | 1.32 |
| flip | single-end histone | seed2 | 4 | 1.16 | 1.07 | 1.22 |
| own | ATAC-seq | seed0 | 4 | 1.07 | 0.63 | 0.68 |
| own | ATAC-seq | seed1 | 4 | 1.04 | 0.57 | 0.59 |
| own | ATAC-seq | seed2 | 4 | 1.09 | 0.68 | 0.74 |
| own | paired-end histone | seed0 | 4 | 0.56 | 2.54 | 1.36 |
| own | paired-end histone | seed1 | 4 | 0.61 | 2.23 | 1.31 |
| own | paired-end histone | seed2 | 4 | 0.69 | 2.10 | 1.42 |
| own | single-end histone | seed0 | 4 | 0.80 | 1.23 | 0.97 |
| own | single-end histone | seed1 | 4 | 0.70 | 1.35 | 0.87 |
| own | single-end histone | seed2 | 4 | 0.91 | 1.07 | 0.89 |

## 4b. Which covariate of the request moves the paired-end histone libraries (final model of seed 0, chr21)

One covariate of the request is the record of the library itself; the others stay at the standard request. Cells: core top-1% mean, changed / standard.

| own covariate | C31M03 | C31M18 | C31M20 | C31M21 | geometric mean | model / data at the model's top 1% (standard request: 2.54) |
|---|---|---|---|---|---|---|
| mapq | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 2.54 |
| pipeline | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 2.54 |
| pipeline_version | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 2.54 |
| lab | 1.35 | 1.00 | 1.00 | 1.35 | 1.16 | 2.98 |
| platform | 1.01 | 0.93 | 0.88 | 1.01 | 0.96 | 2.52 |
| antibody | 1.05 | 0.94 | 0.99 | 1.11 | 1.02 | 2.65 |
| donor | 0.85 | 0.96 | 0.97 | 0.89 | 0.92 | 2.31 |
| all seven | 0.74 | 0.34 | 0.60 | 0.66 | 0.56 | 1.36 |

## 4c. DNase-seq training libraries at the own-covariates request (final model of seed 0, chr21)

| run type | n | core top-1% mean, own / standard (geometric mean) | model / data at the model's top 1%, standard request, median [min, max] | the same, own-covariates request |
|---|---|---|---|---|
| mixed | 4 | 1.04 | 0.85 [0.30, 1.60] | 0.72 [0.29, 1.39] |
| paired | 10 | 0.66 | 1.94 [0.74, 5.33] | 1.08 [0.64, 2.21] |
| single | 10 | 1.21 | 0.82 [0.46, 1.70] | 0.93 [0.69, 1.70] |

## 4d. Own-covariates request on the validation experiments (`rows/valown.tsv`; preregistered in Addendum 1)

log(mse own / mse standard) per experiment, signal space, model alone, chr1 + chr8 + chr21.

| source | n | mean log mse ratio | 95% interval (paired t) | experiments with a lower mse | top-1% height error factor, standard | the same, own | top-1% signal ratio, standard (geometric mean) | the same, own | mean change of the Pearson correlation |
|---|---|---|---|---|---|---|---|---|---|
| ens | 15 | -0.020 | [-0.134, +0.094] | 10 | 2.54 | 2.55 | 0.46 | 0.45 | +0.0102 |
| seed0 | 15 | -0.017 | [-0.126, +0.093] | 7 | 2.57 | 2.51 | 0.45 | 0.46 | +0.0091 |
| seed1 | 15 | +0.009 | [-0.141, +0.159] | 10 | 2.32 | 2.56 | 0.51 | 0.45 | +0.0091 |
| seed2 | 15 | -0.041 | [-0.149, +0.067] | 10 | 2.76 | 2.61 | 0.41 | 0.43 | +0.0041 |

## 5. Pilot arms on the 12 fault libraries and the guard (`rows/arms.tsv`, `rows/guard.tsv`)

Geometric means over the 4 libraries of a group. Guard: mean log(mse / mean baseline mse) over the validation experiments (count in brackets).

| arm | source | libraries | atac_top1_count | atac_calib | atac_top1_signal | pe_top1_signal | pe_calib | pe_top1_count | pe_mean_signal | se_top1_signal | se_calib | guard |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ph_pois | s0 | 12 | 0.60 | 0.68 | 0.31 | 1.98 | 2.01 | 1.48 | 1.23 | 0.85 | 1.21 | +0.004 (12) |
| ph_rcap | s0 | 12 | 0.50 | 0.57 | 0.23 | 1.23 | 1.68 | 1.17 | 0.93 | 0.80 | 1.18 | -0.030 (15) |
| ph_temper4 | s0 | 12 | 0.45 | 0.51 | 0.19 | 1.20 | 1.72 | 1.14 | 1.04 | 0.76 | 1.18 | -0.037 (15) |
| pl_read | s0 | 12 | 0.50 | 0.58 | 0.21 | 0.97 | 1.40 | 0.97 | 0.82 | 0.55 | 0.94 | +0.011 (15) |
| pl_size | s0 | 12 | 0.41 | 0.46 | 0.17 | 1.20 | 1.60 | 1.13 | 1.10 | 0.66 | 1.01 | -0.030 (15) |
| pt_a_in | s0 | 12 | 0.44 | 0.51 | 0.19 | 0.87 | 1.38 | 0.93 | 0.84 | 0.58 | 1.00 | -0.007 (15) |
| pt_a_loss | s0 | 12 | 0.49 | 0.56 | 0.21 | 1.26 | 1.68 | 1.16 | 1.00 | 0.77 | 1.14 | -0.027 (15) |
| pt_a_pyr | s0 | 12 | 0.43 | 0.49 | 0.19 | 1.21 | 1.62 | 1.07 | 1.06 | 0.55 | 0.95 | +0.033 (15) |
| pt_b_peak | s0 | 12 | 0.54 | 0.62 | 0.25 | 1.85 | 2.07 | 1.45 | 1.34 | 1.21 | 1.48 | +0.060 (15) |
| pt_c_depth | s0 | 12 | 0.62 | 0.72 | 0.30 | 2.13 | 2.20 | 1.56 | 1.38 | 0.89 | 1.28 | +0.270 (14) |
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
| ph_pois | s0 | 0.50 to 0.60 | +0.174 (floor 0.155) | pass | 1.17 to 1.98 | -0.529 (floor 0.432) | worse | 1.65 to 2.01 | -0.195 (floor 0.303) | inside the floor | +0.004 (floor 0.034) | ok |
| ph_rcap | s0 | 0.50 to 0.50 | -0.008 (floor 0.155) | inside the floor | 1.17 to 1.23 | -0.054 (floor 0.432) | inside the floor | 1.65 to 1.68 | -0.019 (floor 0.303) | inside the floor | -0.030 (floor 0.034) | ok |
| ph_temper4 | s0 | 0.50 to 0.45 | -0.119 (floor 0.155) | inside the floor | 1.17 to 1.20 | -0.029 (floor 0.432) | inside the floor | 1.65 to 1.72 | -0.042 (floor 0.303) | inside the floor | -0.037 (floor 0.034) | ok |
| pl_read | s0 | 0.50 to 0.50 | -0.006 (floor 0.155) | inside the floor | 1.17 to 0.97 | +0.124 (floor 0.432) | inside the floor | 1.65 to 1.40 | +0.168 (floor 0.303) | inside the floor | +0.011 (chr21 only; floor 0.036) | ok |
| pl_size | s0 | 0.50 to 0.41 | -0.215 (floor 0.155) | worse | 1.17 to 1.20 | -0.032 (floor 0.432) | inside the floor | 1.65 to 1.60 | +0.030 (floor 0.303) | inside the floor | -0.030 (chr21 only; floor 0.036) | ok |
| pt_a_in | s0 | 0.50 to 0.44 | -0.130 (floor 0.155) | inside the floor | 1.17 to 0.87 | +0.012 (floor 0.432) | inside the floor | 1.65 to 1.38 | +0.178 (floor 0.303) | inside the floor | -0.007 (floor 0.034) | ok |
| pt_a_loss | s0 | 0.50 to 0.49 | -0.030 (floor 0.155) | inside the floor | 1.17 to 1.26 | -0.077 (floor 0.432) | inside the floor | 1.65 to 1.68 | -0.016 (floor 0.303) | inside the floor | -0.027 (floor 0.034) | ok |
| pt_a_pyr | s0 | 0.50 to 0.43 | -0.168 (floor 0.155) | worse | 1.17 to 1.21 | -0.034 (floor 0.432) | inside the floor | 1.65 to 1.62 | +0.017 (floor 0.303) | inside the floor | +0.033 (floor 0.034) | ok |
| pt_b_peak | s0 | 0.50 to 0.54 | +0.073 (floor 0.155) | inside the floor | 1.17 to 1.85 | -0.463 (floor 0.432) | worse | 1.65 to 2.07 | -0.226 (floor 0.303) | inside the floor | +0.060 (floor 0.034) | above the floor |
| pt_c_depth | s0 | 0.50 to 0.62 | +0.203 (floor 0.155) | pass | 1.17 to 2.13 | -0.602 (floor 0.432) | worse | 1.65 to 2.20 | -0.286 (floor 0.303) | inside the floor | +0.270 (floor 0.034) | above the floor |

Heights on the guard validation experiments (exploratory, not preregistered). Cells: the arm, and in brackets the range of the 4 baseline seeds on the same experiments. The error factor is the geometric mean of exp(|log ratio|); 1 = no height error.

| arm | source | experiments | top-1% signal ratio, geometric mean | top-1% signal height error factor | model / data at the model's top 1%, count | the same, error factor |
|---|---|---|---|---|---|---|
| ph_pois | s0 | 12 | 0.59 (0.40 to 0.61) | 2.26 (2.16 to 2.82) | 1.02 (0.79 to 1.10) | 1.49 (1.49 to 1.62) |
| ph_rcap | s0 | 15 | 0.45 (0.38 to 0.57) | 2.55 (2.16 to 2.91) | 0.87 (0.78 to 1.10) | 1.52 (1.44 to 1.56) |
| ph_temper4 | s0 | 15 | 0.53 (0.38 to 0.57) | 2.21 (2.16 to 2.91) | 0.98 (0.78 to 1.10) | 1.40 (1.44 to 1.56) |
| pt_a_in | s0 | 15 | 0.39 (0.38 to 0.57) | 2.87 (2.16 to 2.91) | 0.83 (0.78 to 1.10) | 1.49 (1.44 to 1.56) |
| pt_a_loss | s0 | 15 | 0.48 (0.38 to 0.57) | 2.38 (2.16 to 2.91) | 0.90 (0.78 to 1.10) | 1.52 (1.44 to 1.56) |
| pt_a_pyr | s0 | 15 | 0.35 (0.38 to 0.57) | 3.32 (2.16 to 2.91) | 0.77 (0.78 to 1.10) | 1.64 (1.44 to 1.56) |
| pt_b_peak | s0 | 15 | 0.62 (0.38 to 0.57) | 2.23 (2.16 to 2.91) | 1.09 (0.78 to 1.10) | 1.52 (1.44 to 1.56) |
| pt_c_depth | s0 | 14 | 0.63 (0.39 to 0.59) | 2.13 (2.16 to 2.82) | 1.15 (0.81 to 1.12) | 1.52 (1.46 to 1.53) |
| sg_base | b0 | 15 | 0.38 (0.38 to 0.57) | 2.91 (2.16 to 2.91) | 0.78 (0.78 to 1.10) | 1.56 (1.44 to 1.56) |
| sg_base | b1 | 15 | 0.52 (0.38 to 0.57) | 2.35 (2.16 to 2.91) | 1.01 (0.78 to 1.10) | 1.47 (1.44 to 1.56) |
| sg_base | b2 | 15 | 0.43 (0.38 to 0.57) | 2.65 (2.16 to 2.91) | 0.89 (0.78 to 1.10) | 1.48 (1.44 to 1.56) |
| sg_base | b3 | 15 | 0.57 (0.38 to 0.57) | 2.16 (2.16 to 2.91) | 1.10 (0.78 to 1.10) | 1.44 (1.44 to 1.56) |

Same-seed view (exploratory, no floor): every arm above is seed 0, so the baseline pilot of seed 0 is its closest reference.

| arm | source | ATAC-seq top 1%, count | ATAC-seq at the model's top 1% | paired-end top 1%, signal | paired-end at the model's top 1% | single-end at the model's top 1% |
|---|---|---|---|---|---|---|
| ph_pois | s0 | 0.45 to 0.60 | 0.52 to 0.68 | 0.87 to 1.98 | 1.38 to 2.01 | 0.91 to 1.21 |
| ph_rcap | s0 | 0.45 to 0.50 | 0.52 to 0.57 | 0.87 to 1.23 | 1.38 to 1.68 | 0.91 to 1.18 |
| ph_temper4 | s0 | 0.45 to 0.45 | 0.52 to 0.51 | 0.87 to 1.20 | 1.38 to 1.72 | 0.91 to 1.18 |
| pl_read | s0 | 0.45 to 0.50 | 0.52 to 0.58 | 0.87 to 0.97 | 1.38 to 1.40 | 0.91 to 0.94 |
| pl_size | s0 | 0.45 to 0.41 | 0.52 to 0.46 | 0.87 to 1.20 | 1.38 to 1.60 | 0.91 to 1.01 |
| pt_a_in | s0 | 0.45 to 0.44 | 0.52 to 0.51 | 0.87 to 0.87 | 1.38 to 1.38 | 0.91 to 1.00 |
| pt_a_loss | s0 | 0.45 to 0.49 | 0.52 to 0.56 | 0.87 to 1.26 | 1.38 to 1.68 | 0.91 to 1.14 |
| pt_a_pyr | s0 | 0.45 to 0.43 | 0.52 to 0.49 | 0.87 to 1.21 | 1.38 to 1.62 | 0.91 to 0.95 |
| pt_b_peak | s0 | 0.45 to 0.54 | 0.52 to 0.62 | 0.87 to 1.85 | 1.38 to 2.07 | 0.91 to 1.48 |
| pt_c_depth | s0 | 0.45 to 0.62 | 0.52 to 0.72 | 0.87 to 2.13 | 1.38 to 2.20 | 0.91 to 1.28 |
