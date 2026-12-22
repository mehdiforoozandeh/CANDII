## Noise floors (2 x SD over the three seeds of seed against 3-seed mean)

Every verdict below uses the larger of this floor and 2 x SD over the three seeds of the compared score itself.

| base | class | n | primary | d_r | matched |
|---|---|---|---|---|---|
| none | all | 45 | 0.010 | 0.0009 | 0.017 |
| none | narrow histone | 23 | 0.036 | 0.0119 | 0.041 |
| none | broad histone | 19 | 0.022 | 0.0133 | 0.004 |
| none | accessibility | 3 | 0.019 | 0.0279 | 0.070 |
| ridge5 | all | 45 | 0.007 | 0.0016 | 0.012 |
| ridge5 | narrow histone | 23 | 0.014 | 0.0038 | 0.018 |
| ridge5 | broad histone | 19 | 0.016 | 0.0013 | 0.005 |
| ridge5 | accessibility | 3 | 0.016 | 0.0061 | 0.024 |

## Q1. Extreme predictions

Bins of the rendered track above the training reference of the assay (q = median over training tracks of their 99.99th percentile; max = the largest value of any training track), on the scored bins of chr1, chr8, chr21.

| source | blend | class | experiments | with a bin > 3q | bins > 3q | with a bin > 10q | bins > 10q | with a bin > max | bins > max | largest x_max / max | mean raw R2 | lowest raw R2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ens | ridge5 | all | 45 | 1 | 44 | 0 | 0 | 0 | 0 | 0.47 | +0.214 | -1.120 |
| ens | ridge5 | narrow histone | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 0.47 | +0.248 | -1.120 |
| ens | ridge5 | broad histone | 19 | 1 | 44 | 0 | 0 | 0 | 0 | 0.24 | +0.160 | -0.252 |
| ens | ridge5 | accessibility | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | +0.296 | +0.147 |
| ens | none | all | 45 | 0 | 0 | 0 | 0 | 0 | 0 | 0.23 | +0.125 | -2.887 |
| ens | none | narrow histone | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 0.12 | +0.125 | -2.887 |
| ens | none | broad histone | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 0.23 | +0.142 | -0.487 |
| ens | none | accessibility | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | +0.020 | -0.395 |
| seed0 | none | all | 45 | 0 | 0 | 0 | 0 | 0 | 0 | 0.28 | +0.103 | -3.935 |
| seed0 | none | narrow histone | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 0.13 | +0.102 | -3.935 |
| seed0 | none | broad histone | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 0.28 | +0.119 | -0.632 |
| seed0 | none | accessibility | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | +0.007 | -0.424 |
| seed1 | none | all | 45 | 0 | 0 | 0 | 0 | 0 | 0 | 0.26 | +0.088 | -2.657 |
| seed1 | none | narrow histone | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 0.16 | +0.055 | -2.657 |
| seed1 | none | broad histone | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 0.26 | +0.141 | -0.494 |
| seed1 | none | accessibility | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | +0.012 | -0.388 |
| seed2 | none | all | 45 | 0 | 0 | 0 | 0 | 0 | 0 | 0.17 | +0.137 | -2.428 |
| seed2 | none | narrow histone | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 0.14 | +0.150 | -2.428 |
| seed2 | none | broad histone | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 0.17 | +0.140 | -0.385 |
| seed2 | none | accessibility | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | +0.018 | -0.430 |

Worst experiments by (largest rendered value) / (training max), the worst source of each:

| track | assay | run type | source | blend | largest rendered value | largest truth value | q | training max | bins > 3q | bins > max | largest core value | core bins > 640 | raw R2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C23M07 | H2BK12ac | single | seed2 | ridge5 | 40 | 113 | 20 | 73 | 0 | 0 | 52 | 0 | +0.634 |
| C12M32 | H4K20me1 | single | seed0 | ridge5 | 21 | 69 | 20 | 76 | 0 | 0 | 26 | 0 | +0.302 |
| C34M32 | H4K20me1 | single | seed0 | none | 21 | 20 | 20 | 76 | 0 | 0 | 32 | 0 | -0.177 |
| C18M21 | H3K4me2 | single | seed1 | ridge5 | 91 | 122 | 108 | 333 | 0 | 0 | 125 | 0 | -1.004 |
| C23M34 | H4K8ac | single | seed2 | ridge5 | 33 | 323 | 22 | 133 | 0 | 0 | 66 | 0 | +0.373 |
| C09M20 | H3K4me1 | single | seed0 | ridge5 | 86 | 123 | 19 | 406 | 60 | 0 | 47 | 0 | +0.310 |
| C23M03 | H2AFZ | single | seed0 | ridge5 | 37 | 191 | 32 | 189 | 0 | 0 | 77 | 0 | +0.405 |
| C32M12 | H3K14ac | single | seed1 | ridge5 | 19 | 25 | 20 | 109 | 0 | 0 | 61 | 0 | +0.384 |
| C25M21 | H3K4me2 | single | seed2 | ridge5 | 56 | 54 | 108 | 333 | 0 | 0 | 50 | 0 | -0.342 |
| C17M32 | H4K20me1 | single | seed1 | none | 11 | 53 | 20 | 76 | 0 | 0 | 29 | 0 | +0.147 |

Score with a ceiling on the rendered value against no ceiling (same source and blend; primary score, below 0 = the ceiling is better):

| blend | ceiling | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict (3-seed mean) | experiments changed |
|---|---|---|---|---|---|---|---|---|---|---|
| none | max | all | 45 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.010 | tie | 0 |
| none | max | narrow histone | 23 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.036 | tie | 0 |
| none | max | broad histone | 19 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.022 | tie | 0 |
| none | max | accessibility | 3 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.019 | tie | 0 |
| none | 3q | all | 45 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.010 | tie | 0 |
| none | 3q | narrow histone | 23 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.036 | tie | 0 |
| none | 3q | broad histone | 19 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.022 | tie | 0 |
| none | 3q | accessibility | 3 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.019 | tie | 0 |
| ridge5 | max | all | 45 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.007 | tie | 0 |
| ridge5 | max | narrow histone | 23 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.014 | tie | 0 |
| ridge5 | max | broad histone | 19 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.016 | tie | 0 |
| ridge5 | max | accessibility | 3 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.016 | tie | 0 |
| ridge5 | 3q | all | 45 | -0.0000 | -0.0000 | -0.0000 | -0.0000 | 0.007 | tie | 1 |
| ridge5 | 3q | narrow histone | 23 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.014 | tie | 0 |
| ridge5 | 3q | broad histone | 19 | -0.0000 | -0.0000 | -0.0000 | -0.0000 | 0.016 | tie | 1 |
| ridge5 | 3q | accessibility | 3 | +0.0000 | +0.0000 | +0.0000 | +0.0000 | 0.016 | tie | 0 |

ATAC-seq and paired-end TRAINING libraries under the final models (the library is hidden from the inputs, but the models were fitted on it; the reference leaves the library out):

| track | assay | run type | source | chromosomes | largest core value | core bins > 100 | core bins > 640 | largest rendered value | largest truth value | training max (others) | bins > 3q | bins > max | r | raw R2 | raw R2 with ceiling max |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C02M01 | ATAC-seq | paired | seed0 | chr1,chr21 | 47 | 0 | 0 | 35 | 5244 | 5367 | 0 | 0 | 0.738 | +0.058 | +0.058 |
| C02M01 | ATAC-seq | paired | seed1 | chr1,chr21 | 46 | 0 | 0 | 40 | 5244 | 5367 | 0 | 0 | 0.761 | +0.057 | +0.057 |
| C02M01 | ATAC-seq | paired | seed2 | chr1,chr21 | 57 | 0 | 0 | 55 | 5244 | 5367 | 0 | 0 | 0.743 | +0.067 | +0.067 |
| C02M01 | ATAC-seq | paired | ens | chr1,chr21 | 50 | 0 | 0 | 42 | 5244 | 5367 | 0 | 0 | 0.752 | +0.060 | +0.060 |
| C20M01 | ATAC-seq | paired | seed0 | chr1,chr21 | 45 | 0 | 0 | 28 | 5367 | 5244 | 0 | 0 | 0.302 | +0.051 | +0.051 |
| C20M01 | ATAC-seq | paired | seed1 | chr1,chr21 | 43 | 0 | 0 | 25 | 5367 | 5244 | 0 | 0 | 0.307 | +0.050 | +0.050 |
| C20M01 | ATAC-seq | paired | seed2 | chr1,chr21 | 45 | 0 | 0 | 27 | 5367 | 5244 | 0 | 0 | 0.291 | +0.046 | +0.046 |
| C20M01 | ATAC-seq | paired | ens | chr1,chr21 | 44 | 0 | 0 | 26 | 5367 | 5244 | 0 | 0 | 0.301 | +0.049 | +0.049 |
| C31M03 | H2AFZ | paired | seed0 | chr1,chr8,chr21 | 51 | 0 | 0 | 76 | 86 | 189 | 0 | 0 | 0.514 | -1.390 | -1.390 |
| C31M03 | H2AFZ | paired | seed1 | chr1,chr8,chr21 | 39 | 0 | 0 | 57 | 86 | 189 | 0 | 0 | 0.543 | -0.590 | -0.590 |
| C31M03 | H2AFZ | paired | seed2 | chr1,chr8,chr21 | 28 | 0 | 0 | 50 | 86 | 189 | 0 | 0 | 0.552 | -0.301 | -0.301 |
| C31M03 | H2AFZ | paired | ens | chr1,chr8,chr21 | 39 | 0 | 0 | 59 | 86 | 189 | 0 | 0 | 0.539 | -0.672 | -0.672 |
| C31M18 | H3K36me3 | paired | seed0 | chr1,chr8,chr21 | 53 | 0 | 0 | 80 | 30 | 148 | 988 | 0 | 0.491 | -6.196 | -6.196 |
| C31M18 | H3K36me3 | paired | seed1 | chr1,chr8,chr21 | 39 | 0 | 0 | 39 | 30 | 148 | 0 | 0 | 0.515 | -1.120 | -1.120 |
| C31M18 | H3K36me3 | paired | seed2 | chr1,chr8,chr21 | 29 | 0 | 0 | 35 | 30 | 148 | 0 | 0 | 0.495 | -1.815 | -1.815 |
| C31M18 | H3K36me3 | paired | ens | chr1,chr8,chr21 | 41 | 0 | 0 | 49 | 30 | 148 | 8 | 0 | 0.502 | -2.547 | -2.547 |
| C31M20 | H3K4me1 | paired | seed0 | chr1,chr8,chr21 | 50 | 0 | 0 | 101 | 101 | 406 | 1361 | 0 | 0.459 | -1.953 | -1.953 |
| C31M20 | H3K4me1 | paired | seed1 | chr1,chr8,chr21 | 32 | 0 | 0 | 52 | 101 | 406 | 0 | 0 | 0.511 | -0.352 | -0.352 |
| C31M20 | H3K4me1 | paired | seed2 | chr1,chr8,chr21 | 33 | 0 | 0 | 60 | 101 | 406 | 2 | 0 | 0.480 | -0.142 | -0.142 |
| C31M20 | H3K4me1 | paired | ens | chr1,chr8,chr21 | 38 | 0 | 0 | 70 | 101 | 406 | 23 | 0 | 0.487 | -0.599 | -0.599 |
| C31M21 | H3K4me2 | paired | seed0 | chr1,chr8,chr21 | 39 | 0 | 0 | 109 | 229 | 333 | 0 | 0 | 0.551 | +0.135 | +0.135 |
| C31M21 | H3K4me2 | paired | seed1 | chr1,chr8,chr21 | 45 | 0 | 0 | 147 | 229 | 333 | 0 | 0 | 0.589 | -0.337 | -0.337 |
| C31M21 | H3K4me2 | paired | seed2 | chr1,chr8,chr21 | 36 | 0 | 0 | 96 | 229 | 333 | 0 | 0 | 0.544 | +0.192 | +0.192 |
| C31M21 | H3K4me2 | paired | ens | chr1,chr8,chr21 | 40 | 0 | 0 | 116 | 229 | 333 | 0 | 0 | 0.566 | +0.070 | +0.070 |
| C35M01 | ATAC-seq | paired | seed0 | chr1,chr21 | 44 | 0 | 0 | 42 | 5034 | 5367 | 0 | 0 | 0.555 | +0.108 | +0.108 |
| C35M01 | ATAC-seq | paired | seed1 | chr1,chr21 | 44 | 0 | 0 | 42 | 5034 | 5367 | 0 | 0 | 0.563 | +0.100 | +0.100 |
| C35M01 | ATAC-seq | paired | seed2 | chr1,chr21 | 53 | 0 | 0 | 58 | 5034 | 5367 | 0 | 0 | 0.555 | +0.112 | +0.112 |
| C35M01 | ATAC-seq | paired | ens | chr1,chr21 | 47 | 0 | 0 | 47 | 5034 | 5367 | 0 | 0 | 0.560 | +0.107 | +0.107 |
| C45M01 | ATAC-seq | paired | seed0 | chr1,chr21 | 44 | 0 | 0 | 41 | 4298 | 5367 | 0 | 0 | 0.297 | +0.069 | +0.069 |
| C45M01 | ATAC-seq | paired | seed1 | chr1,chr21 | 45 | 0 | 0 | 47 | 4298 | 5367 | 0 | 0 | 0.299 | +0.066 | +0.066 |
| C45M01 | ATAC-seq | paired | seed2 | chr1,chr21 | 51 | 0 | 0 | 54 | 4298 | 5367 | 0 | 0 | 0.297 | +0.072 | +0.072 |
| C45M01 | ATAC-seq | paired | ens | chr1,chr21 | 47 | 0 | 0 | 47 | 4298 | 5367 | 0 | 0 | 0.299 | +0.069 | +0.069 |

## Q2. With and without the neighbor-cell blend

Reference: the current blend on the same source. Primary score below 0 = better than the current blend.

| entry | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | SE over experiments | noise floor | verdict (3-seed mean) | d_r (3-seed mean) | d_r floor | matched | experiments better | seed spread | worst seed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| model alone | all | 45 | +0.071 | +0.076 | +0.072 | +0.062 | 0.042 | 0.007 | worse | -0.0411 | 0.0016 | +0.101 | 14 of 45 | 0.108 | +0.151 |
| model alone | narrow histone | 23 | +0.072 | +0.093 | +0.089 | +0.070 | 0.073 | 0.022 | worse | -0.0423 | 0.0038 | +0.136 | 6 of 23 | 0.144 | +0.201 |
| model alone | broad histone | 19 | +0.031 | +0.020 | +0.018 | +0.016 | 0.022 | 0.016 | tie | -0.0277 | 0.0013 | +0.029 | 7 of 19 | 0.051 | +0.064 |
| model alone | accessibility | 3 | +0.313 | +0.298 | +0.291 | +0.298 | 0.255 | 0.023 | worse | -0.1171 | 0.0061 | +0.289 | 1 of 3 | 0.021 | +0.321 |
| blend with the plain cross-cell mean | all | 45 | +0.218 | +0.261 | +0.239 | +0.240 | 0.072 | 0.043 | worse | -0.0863 | 0.0016 | +0.169 | 13 of 45 | 0.065 | +0.287 |
| blend with the plain cross-cell mean | narrow histone | 23 | +0.357 | +0.408 | +0.399 | +0.390 | 0.129 | 0.055 | worse | -0.1354 | 0.0038 | +0.282 | 5 of 23 | 0.078 | +0.446 |
| blend with the plain cross-cell mean | broad histone | 19 | +0.057 | +0.087 | +0.055 | +0.067 | 0.029 | 0.036 | worse | -0.0346 | 0.0013 | +0.046 | 6 of 19 | 0.044 | +0.101 |
| blend with the plain cross-cell mean | accessibility | 3 | +0.167 | +0.233 | +0.173 | +0.191 | 0.256 | 0.072 | worse | -0.0373 | 0.0061 | +0.091 | 2 of 3 | 0.065 | +0.252 |
| blend with the cross-cell mean plus 3 principal directions | all | 36 | +0.069 | +0.080 | +0.068 | +0.073 | 0.061 | 0.013 | worse | -0.0329 | 0.0016 | +0.078 | 17 of 36 | 0.055 | +0.112 |
| blend with the cross-cell mean plus 3 principal directions | narrow histone | 17 | +0.176 | +0.184 | +0.174 | +0.179 | 0.125 | 0.014 | worse | -0.0697 | 0.0038 | +0.172 | 7 of 17 | 0.074 | +0.231 |
| blend with the cross-cell mean plus 3 principal directions | broad histone | 16 | -0.026 | -0.011 | -0.027 | -0.022 | 0.020 | 0.018 | better | -0.0024 | 0.0013 | +0.003 | 7 of 16 | 0.031 | +0.006 |
| blend with the cross-cell mean plus 3 principal directions | accessibility | 3 | -0.026 | -0.022 | -0.021 | -0.024 | 0.014 | 0.016 | better | +0.0126 | 0.0061 | -0.054 | 3 of 3 | 0.025 | -0.000 |
| blend with the neighbor-free ridge | all | 45 | +0.028 | +0.029 | +0.026 | +0.028 | 0.027 | 0.007 | worse | -0.0139 | 0.0016 | +0.037 | 17 of 45 | 0.059 | +0.071 |
| blend with the neighbor-free ridge | narrow histone | 23 | +0.012 | +0.012 | +0.012 | +0.012 | 0.052 | 0.014 | tie | -0.0064 | 0.0038 | +0.027 | 13 of 23 | 0.077 | +0.071 |
| blend with the neighbor-free ridge | broad histone | 19 | +0.028 | +0.029 | +0.026 | +0.028 | 0.006 | 0.016 | worse | -0.0119 | 0.0013 | +0.019 | 4 of 19 | 0.032 | +0.053 |
| blend with the neighbor-free ridge | accessibility | 3 | +0.142 | +0.162 | +0.137 | +0.148 | 0.096 | 0.026 | worse | -0.0846 | 0.0061 | +0.216 | 0 of 3 | 0.029 | +0.178 |
| blend with the 5-neighbor ridge, 3-chromosome fit | all | 45 | +0.002 | +0.002 | +0.002 | +0.002 | 0.003 | 0.007 | tie | +0.0009 | 0.0016 | -0.002 | 25 of 45 | 0.059 | +0.044 |
| blend with the 5-neighbor ridge, 3-chromosome fit | narrow histone | 23 | +0.005 | +0.004 | +0.004 | +0.004 | 0.005 | 0.014 | tie | +0.0003 | 0.0038 | -0.002 | 11 of 23 | 0.078 | +0.063 |
| blend with the 5-neighbor ridge, 3-chromosome fit | broad histone | 19 | +0.002 | +0.002 | +0.001 | +0.002 | 0.003 | 0.016 | tie | +0.0008 | 0.0013 | -0.001 | 11 of 19 | 0.031 | +0.027 |
| blend with the 5-neighbor ridge, 3-chromosome fit | accessibility | 3 | -0.012 | -0.011 | -0.012 | -0.012 | 0.004 | 0.016 | tie | +0.0053 | 0.0061 | -0.014 | 3 of 3 | 0.023 | +0.011 |

Neighbor-free ridge against the 5-neighbor ridge, both fitted on the same three chromosomes (the clean test of the neighbor list):

| class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | d_r | matched |
|---|---|---|---|---|---|---|---|
| all | 45 | +0.025 | +0.027 | +0.025 | +0.025 | -0.0148 | +0.039 |
| narrow histone | 23 | +0.008 | +0.008 | +0.008 | +0.008 | -0.0067 | +0.029 |
| broad histone | 19 | +0.026 | +0.026 | +0.024 | +0.026 | -0.0127 | +0.020 |
| accessibility | 3 | +0.154 | +0.172 | +0.149 | +0.160 | -0.0898 | +0.230 |

The cross-cell term alone (model share 0, mean-matched to the 3-seed mean), against the current blend:

| entry | class | n | primary | d_r | matched |
|---|---|---|---|---|---|
| avg_only | all | 45 | +0.379 | -0.1155 | +0.209 |
| avg_only | narrow histone | 23 | +0.606 | -0.1807 | +0.345 |
| avg_only | broad histone | 19 | +0.139 | -0.0514 | +0.068 |
| avg_only | accessibility | 3 | +0.168 | -0.0215 | +0.054 |
| full3_only | all | 45 | +0.012 | -0.0009 | -0.004 |
| full3_only | narrow histone | 23 | +0.011 | -0.0002 | -0.007 |
| full3_only | broad histone | 19 | +0.026 | -0.0063 | +0.012 |
| full3_only | accessibility | 3 | -0.066 | +0.0293 | -0.076 |
| nf_only | all | 45 | +0.046 | -0.0205 | +0.045 |
| nf_only | narrow histone | 23 | +0.023 | -0.0106 | +0.030 |
| nf_only | broad histone | 19 | +0.061 | -0.0229 | +0.038 |
| nf_only | accessibility | 3 | +0.124 | -0.0819 | +0.211 |
| pc3_only | all | 36 | +0.147 | -0.0488 | +0.113 |
| pc3_only | narrow histone | 17 | +0.322 | -0.0996 | +0.245 |
| pc3_only | broad histone | 16 | +0.003 | -0.0113 | +0.019 |
| pc3_only | accessibility | 3 | -0.080 | +0.0387 | -0.128 |
| ridge5_only | all | 45 | +0.009 | -0.0019 | -0.001 |
| ridge5_only | narrow histone | 23 | +0.005 | -0.0007 | -0.004 |
| ridge5_only | broad histone | 19 | +0.021 | -0.0070 | +0.012 |
| ridge5_only | accessibility | 3 | -0.044 | +0.0224 | -0.055 |

## Q3. Single seed against the 3-seed mean, and the height step

Each seed against the 3-seed mean of the same blend:

| blend | class | n | seed 0 | seed 1 | seed 2 | mean of seeds | noise floor | d_r | matched | seed spread | worst seed |
|---|---|---|---|---|---|---|---|---|---|---|---|
| none | all | 45 | +0.007 | +0.016 | +0.016 | +0.013 | 0.010 | -0.0051 | +0.010 | 0.108 | +0.089 |
| none | narrow histone | 23 | -0.002 | +0.032 | +0.022 | +0.017 | 0.036 | -0.0046 | +0.012 | 0.144 | +0.131 |
| none | broad histone | 19 | +0.019 | -0.003 | +0.012 | +0.009 | 0.022 | -0.0056 | +0.007 | 0.051 | +0.048 |
| none | accessibility | 3 | +0.012 | +0.013 | -0.004 | +0.007 | 0.019 | -0.0056 | +0.013 | 0.021 | +0.023 |
| ridge5 | all | 45 | -0.001 | +0.003 | +0.006 | +0.003 | 0.007 | -0.0006 | +0.002 | 0.059 | +0.042 |
| ridge5 | narrow histone | 23 | -0.004 | +0.009 | +0.004 | +0.003 | 0.014 | -0.0008 | +0.002 | 0.078 | +0.059 |
| ridge5 | broad histone | 19 | +0.004 | -0.007 | +0.009 | +0.002 | 0.016 | -0.0004 | +0.001 | 0.030 | +0.024 |
| ridge5 | accessibility | 3 | -0.003 | +0.013 | +0.003 | +0.004 | 0.016 | -0.0013 | +0.005 | 0.022 | +0.022 |

Shrink factor per mark group, fitted on the fold libraries (training only):

| blend | mark group | rho | libraries |
|---|---|---|---|
| none | accessibility | 0.6746 | 12 |
| none | broad active | 0.3887 | 11 |
| none | repressive | 0.2928 | 7 |
| none | sharp active | 0.5658 | 26 |
| ridge5 | accessibility | 0.7298 | 12 |
| ridge5 | broad active | 0.4910 | 10 |
| ridge5 | repressive | 0.3405 | 7 |
| ridge5 | sharp active | 0.6147 | 25 |

Strength chosen on the fold libraries (fold model, one seed; reference = the same rendering with no height step; primary below 0 = better):

| blend | strength | training shrink | libraries | primary | SE | libraries better |
|---|---|---|---|---|---|---|
| none | 0.00 | no | 45 | +0.000 | 0.000 | 0 of 45 |
| none | 0.25 | no | 45 | +0.034 | 0.029 | 24 of 45 |
| none | 0.50 | no | 45 | +0.131 | 0.061 | 21 of 45 |
| none | 0.75 | no | 45 | +0.316 | 0.101 | 15 of 45 |
| none | 1.00 | no | 45 | +0.588 | 0.147 | 12 of 45 |
| none | 0.00 | yes | 45 | -0.088 | 0.058 | 18 of 45 |
| none | 0.25 | yes | 45 | -0.098 | 0.052 | 21 of 45 |
| none | 0.50 | yes | 45 | -0.093 | 0.052 | 25 of 45 |
| none | 0.75 | yes | 45 | -0.056 | 0.062 | 27 of 45 |
| none | 1.00 | yes | 45 | +0.042 | 0.085 | 24 of 45 |
| ridge5 | 0.00 | no | 45 | +0.000 | 0.000 | 0 of 45 |
| ridge5 | 0.25 | no | 45 | +0.027 | 0.023 | 27 of 45 |
| ridge5 | 0.50 | no | 45 | +0.141 | 0.053 | 20 of 45 |
| ridge5 | 0.75 | no | 45 | +0.371 | 0.096 | 17 of 45 |
| ridge5 | 1.00 | no | 45 | +0.697 | 0.149 | 14 of 45 |
| ridge5 | 0.00 | yes | 45 | -0.038 | 0.045 | 16 of 45 |
| ridge5 | 0.25 | yes | 45 | -0.053 | 0.036 | 23 of 45 |
| ridge5 | 0.50 | yes | 45 | -0.047 | 0.036 | 25 of 45 |
| ridge5 | 0.75 | yes | 45 | +0.021 | 0.051 | 19 of 45 |
| ridge5 | 1.00 | yes | 45 | +0.184 | 0.086 | 16 of 45 |

Chosen on training: none: strength 0.25 with the shrink (best without shrink 0.0, best with shrink 0.25); ridge5: strength 0.25 with the shrink (best without shrink 0.0, best with shrink 0.25).

Validation, read once. Reference of every row: the 3-seed mean of the same blend with no height step. 'chosen' marks the strength picked on training.

| blend | class | strength | training shrink | chosen | seed 0 | seed 1 | seed 2 | mean of seeds | 3-seed mean with the step | noise floor | verdict (3-seed mean) | seed spread | worst seed | experiments better (3-seed mean) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | all | 0.00 | no | no_shrink | +0.007 | +0.016 | +0.016 | +0.013 | +0.000 | 0.010 | tie | 0.108 | +0.089 | 0 of 45 |
| none | all | 0.25 | no |  | +0.038 | +0.080 | +0.041 | +0.053 | +0.038 | 0.047 | tie | 0.103 | +0.128 | 26 of 45 |
| none | all | 0.50 | no |  | +0.170 | +0.227 | +0.166 | +0.188 | +0.174 | 0.068 | worse | 0.096 | +0.261 | 20 of 45 |
| none | all | 0.75 | no |  | +0.442 | +0.471 | +0.437 | +0.450 | +0.437 | 0.038 | worse | 0.066 | +0.504 | 18 of 45 |
| none | all | 1.00 | no |  | +0.830 | +0.802 | +0.847 | +0.826 | +0.811 | 0.045 | worse | 0.077 | +0.886 | 14 of 45 |
| none | all | 0.00 | yes |  | +0.053 | +0.032 | +0.064 | +0.050 | +0.046 | 0.033 | worse | 0.070 | +0.099 | 9 of 45 |
| none | all | 0.25 | yes | all,shrink | +0.029 | +0.017 | +0.038 | +0.028 | +0.022 | 0.021 | worse | 0.066 | +0.075 | 12 of 45 |
| none | all | 0.50 | yes |  | +0.020 | +0.020 | +0.025 | +0.022 | +0.014 | 0.010 | worse | 0.053 | +0.061 | 17 of 45 |
| none | all | 0.75 | yes |  | +0.061 | +0.068 | +0.062 | +0.064 | +0.056 | 0.010 | worse | 0.040 | +0.095 | 17 of 45 |
| none | all | 1.00 | yes |  | +0.203 | +0.190 | +0.202 | +0.198 | +0.188 | 0.014 | worse | 0.040 | +0.229 | 18 of 45 |
| none | narrow histone | 0.00 | no | no_shrink | -0.002 | +0.032 | +0.022 | +0.017 | +0.000 | 0.036 | tie | 0.144 | +0.131 | 0 of 23 |
| none | narrow histone | 0.25 | no |  | +0.034 | +0.117 | +0.053 | +0.068 | +0.049 | 0.088 | tie | 0.136 | +0.178 | 13 of 23 |
| none | narrow histone | 0.50 | no |  | +0.202 | +0.302 | +0.204 | +0.236 | +0.221 | 0.114 | worse | 0.124 | +0.337 | 10 of 23 |
| none | narrow histone | 0.75 | no |  | +0.539 | +0.597 | +0.530 | +0.555 | +0.543 | 0.073 | worse | 0.076 | +0.619 | 10 of 23 |
| none | narrow histone | 1.00 | no |  | +1.000 | +0.976 | +1.009 | +0.995 | +0.981 | 0.036 | worse | 0.073 | +1.058 | 8 of 23 |
| none | narrow histone | 0.00 | yes |  | +0.040 | +0.016 | +0.056 | +0.037 | +0.031 | 0.040 | tie | 0.095 | +0.116 | 3 of 23 |
| none | narrow histone | 0.25 | yes | all,shrink | +0.011 | +0.007 | +0.027 | +0.015 | +0.006 | 0.036 | tie | 0.090 | +0.089 | 3 of 23 |
| none | narrow histone | 0.50 | yes |  | +0.009 | +0.027 | +0.022 | +0.019 | +0.009 | 0.036 | tie | 0.072 | +0.080 | 8 of 23 |
| none | narrow histone | 0.75 | yes |  | +0.089 | +0.116 | +0.095 | +0.100 | +0.089 | 0.036 | worse | 0.053 | +0.144 | 7 of 23 |
| none | narrow histone | 1.00 | yes |  | +0.308 | +0.299 | +0.310 | +0.306 | +0.293 | 0.036 | worse | 0.048 | +0.344 | 8 of 23 |
| none | broad histone | 0.00 | no | no_shrink | +0.019 | -0.003 | +0.012 | +0.009 | +0.000 | 0.022 | tie | 0.051 | +0.048 | 0 of 19 |
| none | broad histone | 0.25 | no |  | +0.044 | +0.041 | +0.031 | +0.038 | +0.027 | 0.022 | worse | 0.050 | +0.079 | 11 of 19 |
| none | broad histone | 0.50 | no |  | +0.149 | +0.160 | +0.136 | +0.148 | +0.135 | 0.024 | worse | 0.057 | +0.196 | 8 of 19 |
| none | broad histone | 0.75 | no |  | +0.368 | +0.367 | +0.367 | +0.367 | +0.353 | 0.022 | worse | 0.057 | +0.413 | 6 of 19 |
| none | broad histone | 1.00 | no |  | +0.690 | +0.648 | +0.716 | +0.685 | +0.667 | 0.068 | worse | 0.084 | +0.743 | 5 of 19 |
| none | broad histone | 0.00 | yes |  | +0.089 | +0.066 | +0.097 | +0.084 | +0.083 | 0.032 | worse | 0.025 | +0.103 | 5 of 19 |
| none | broad histone | 0.25 | yes | all,shrink | +0.066 | +0.042 | +0.069 | +0.059 | +0.057 | 0.029 | worse | 0.023 | +0.077 | 7 of 19 |
| none | broad histone | 0.50 | yes |  | +0.045 | +0.024 | +0.043 | +0.037 | +0.034 | 0.024 | worse | 0.020 | +0.054 | 6 of 19 |
| none | broad histone | 0.75 | yes |  | +0.045 | +0.027 | +0.039 | +0.037 | +0.032 | 0.022 | worse | 0.019 | +0.053 | 8 of 19 |
| none | broad histone | 1.00 | yes |  | +0.100 | +0.078 | +0.094 | +0.091 | +0.084 | 0.023 | worse | 0.028 | +0.111 | 8 of 19 |
| none | accessibility | 0.00 | no | no_shrink | +0.012 | +0.013 | -0.004 | +0.007 | +0.000 | 0.019 | tie | 0.021 | +0.023 | 0 of 3 |
| none | accessibility | 0.25 | no |  | +0.035 | +0.041 | +0.022 | +0.033 | +0.025 | 0.019 | worse | 0.025 | +0.056 | 2 of 3 |
| none | accessibility | 0.50 | no |  | +0.068 | +0.077 | +0.061 | +0.068 | +0.058 | 0.019 | worse | 0.029 | +0.096 | 2 of 3 |
| none | accessibility | 0.75 | no |  | +0.162 | +0.175 | +0.168 | +0.168 | +0.158 | 0.019 | worse | 0.034 | +0.198 | 2 of 3 |
| none | accessibility | 1.00 | no |  | +0.418 | +0.445 | +0.437 | +0.433 | +0.427 | 0.028 | worse | 0.046 | +0.473 | 1 of 3 |
| none | accessibility | 0.00 | yes |  | -0.065 | -0.067 | -0.080 | -0.070 | -0.075 | 0.019 | better | 0.015 | -0.058 | 1 of 3 |
| none | accessibility | 0.25 | yes | all,shrink | -0.064 | -0.063 | -0.077 | -0.068 | -0.073 | 0.019 | better | 0.017 | -0.053 | 2 of 3 |
| none | accessibility | 0.50 | yes |  | -0.060 | -0.055 | -0.069 | -0.061 | -0.068 | 0.019 | better | 0.021 | -0.041 | 3 of 3 |
| none | accessibility | 0.75 | yes |  | -0.042 | -0.033 | -0.044 | -0.040 | -0.049 | 0.019 | better | 0.028 | -0.014 | 2 of 3 |
| none | accessibility | 1.00 | yes |  | +0.047 | +0.067 | +0.057 | +0.057 | +0.047 | 0.020 | worse | 0.037 | +0.090 | 2 of 3 |
| ridge5 | all | 0.00 | no | no_shrink | -0.001 | +0.003 | +0.006 | +0.003 | +0.000 | 0.007 | tie | 0.059 | +0.042 | 0 of 45 |
| ridge5 | all | 0.25 | no |  | +0.022 | +0.040 | +0.030 | +0.031 | +0.028 | 0.018 | worse | 0.048 | +0.066 | 25 of 45 |
| ridge5 | all | 0.50 | no |  | +0.149 | +0.181 | +0.159 | +0.163 | +0.161 | 0.033 | worse | 0.045 | +0.198 | 21 of 45 |
| ridge5 | all | 0.75 | no |  | +0.448 | +0.469 | +0.454 | +0.457 | +0.455 | 0.021 | worse | 0.033 | +0.482 | 14 of 45 |
| ridge5 | all | 1.00 | no |  | +0.877 | +0.868 | +0.876 | +0.873 | +0.871 | 0.009 | worse | 0.027 | +0.895 | 12 of 45 |
| ridge5 | all | 0.00 | yes |  | +0.044 | +0.035 | +0.044 | +0.041 | +0.039 | 0.010 | worse | 0.040 | +0.069 | 8 of 45 |
| ridge5 | all | 0.25 | yes | all,shrink | +0.017 | +0.013 | +0.021 | +0.017 | +0.015 | 0.009 | worse | 0.037 | +0.043 | 9 of 45 |
| ridge5 | all | 0.50 | yes |  | +0.015 | +0.018 | +0.020 | +0.017 | +0.016 | 0.007 | worse | 0.029 | +0.039 | 21 of 45 |
| ridge5 | all | 0.75 | yes |  | +0.082 | +0.090 | +0.088 | +0.087 | +0.085 | 0.008 | worse | 0.022 | +0.103 | 19 of 45 |
| ridge5 | all | 1.00 | yes |  | +0.288 | +0.283 | +0.288 | +0.286 | +0.284 | 0.007 | worse | 0.020 | +0.302 | 18 of 45 |
| ridge5 | narrow histone | 0.00 | no | no_shrink | -0.004 | +0.009 | +0.004 | +0.003 | +0.000 | 0.014 | tie | 0.078 | +0.059 | 0 of 23 |
| ridge5 | narrow histone | 0.25 | no |  | +0.033 | +0.063 | +0.047 | +0.048 | +0.045 | 0.030 | worse | 0.062 | +0.096 | 13 of 23 |
| ridge5 | narrow histone | 0.50 | no |  | +0.187 | +0.232 | +0.206 | +0.209 | +0.206 | 0.045 | worse | 0.053 | +0.251 | 9 of 23 |
| ridge5 | narrow histone | 0.75 | no |  | +0.548 | +0.573 | +0.554 | +0.558 | +0.556 | 0.027 | worse | 0.035 | +0.585 | 8 of 23 |
| ridge5 | narrow histone | 1.00 | no |  | +1.037 | +1.020 | +1.021 | +1.026 | +1.022 | 0.019 | worse | 0.030 | +1.051 | 7 of 23 |
| ridge5 | narrow histone | 0.00 | yes |  | +0.024 | +0.020 | +0.018 | +0.020 | +0.018 | 0.014 | worse | 0.052 | +0.061 | 4 of 23 |
| ridge5 | narrow histone | 0.25 | yes | all,shrink | +0.007 | +0.009 | +0.010 | +0.009 | +0.007 | 0.014 | tie | 0.049 | +0.047 | 4 of 23 |
| ridge5 | narrow histone | 0.50 | yes |  | +0.026 | +0.037 | +0.033 | +0.032 | +0.030 | 0.014 | worse | 0.037 | +0.062 | 12 of 23 |
| ridge5 | narrow histone | 0.75 | yes |  | +0.133 | +0.147 | +0.140 | +0.140 | +0.138 | 0.014 | worse | 0.027 | +0.162 | 8 of 23 |
| ridge5 | narrow histone | 1.00 | yes |  | +0.408 | +0.397 | +0.399 | +0.401 | +0.398 | 0.014 | worse | 0.024 | +0.422 | 7 of 23 |
| ridge5 | broad histone | 0.00 | no | no_shrink | +0.004 | -0.007 | +0.009 | +0.002 | +0.000 | 0.016 | tie | 0.030 | +0.024 | 0 of 19 |
| ridge5 | broad histone | 0.25 | no |  | +0.021 | +0.021 | +0.022 | +0.022 | +0.019 | 0.016 | worse | 0.025 | +0.041 | 10 of 19 |
| ridge5 | broad histone | 0.50 | no |  | +0.126 | +0.139 | +0.125 | +0.130 | +0.128 | 0.016 | worse | 0.033 | +0.155 | 10 of 19 |
| ridge5 | broad histone | 0.75 | no |  | +0.361 | +0.373 | +0.365 | +0.367 | +0.365 | 0.016 | worse | 0.030 | +0.388 | 4 of 19 |
| ridge5 | broad histone | 1.00 | no |  | +0.705 | +0.704 | +0.722 | +0.710 | +0.709 | 0.020 | worse | 0.022 | +0.728 | 4 of 19 |
| ridge5 | broad histone | 0.00 | yes |  | +0.064 | +0.048 | +0.072 | +0.061 | +0.061 | 0.024 | worse | 0.020 | +0.076 | 4 of 19 |
| ridge5 | broad histone | 0.25 | yes | all,shrink | +0.034 | +0.019 | +0.040 | +0.031 | +0.030 | 0.021 | worse | 0.018 | +0.044 | 4 of 19 |
| ridge5 | broad histone | 0.50 | yes |  | +0.011 | -0.000 | +0.014 | +0.008 | +0.007 | 0.016 | tie | 0.013 | +0.019 | 7 of 19 |
| ridge5 | broad histone | 0.75 | yes |  | +0.029 | +0.024 | +0.031 | +0.028 | +0.026 | 0.016 | worse | 0.010 | +0.036 | 9 of 19 |
| ridge5 | broad histone | 1.00 | yes |  | +0.137 | +0.133 | +0.143 | +0.138 | +0.136 | 0.016 | worse | 0.012 | +0.147 | 9 of 19 |
| ridge5 | accessibility | 0.00 | no | no_shrink | -0.003 | +0.013 | +0.003 | +0.004 | +0.000 | 0.016 | tie | 0.022 | +0.022 | 0 of 3 |
| ridge5 | accessibility | 0.25 | no |  | -0.055 | -0.012 | -0.048 | -0.039 | -0.044 | 0.046 | tie | 0.034 | -0.008 | 2 of 3 |
| ridge5 | accessibility | 0.50 | no |  | -0.003 | +0.054 | +0.013 | +0.021 | +0.016 | 0.059 | tie | 0.043 | +0.060 | 2 of 3 |
| ridge5 | accessibility | 0.75 | no |  | +0.235 | +0.271 | +0.254 | +0.253 | +0.250 | 0.036 | worse | 0.030 | +0.280 | 2 of 3 |
| ridge5 | accessibility | 1.00 | no |  | +0.732 | +0.745 | +0.738 | +0.738 | +0.738 | 0.016 | worse | 0.025 | +0.756 | 1 of 3 |
| ridge5 | accessibility | 0.00 | yes |  | +0.069 | +0.070 | +0.074 | +0.071 | +0.068 | 0.016 | worse | 0.020 | +0.087 | 0 of 3 |
| ridge5 | accessibility | 0.25 | yes | all,shrink | -0.016 | +0.000 | -0.012 | -0.009 | -0.013 | 0.017 | tie | 0.020 | +0.006 | 1 of 3 |
| ridge5 | accessibility | 0.50 | yes |  | -0.052 | -0.014 | -0.042 | -0.036 | -0.041 | 0.040 | better | 0.029 | -0.010 | 2 of 3 |
| ridge5 | accessibility | 0.75 | yes |  | +0.032 | +0.076 | +0.054 | +0.054 | +0.049 | 0.044 | worse | 0.031 | +0.080 | 2 of 3 |
| ridge5 | accessibility | 1.00 | yes |  | +0.331 | +0.358 | +0.354 | +0.347 | +0.344 | 0.029 | worse | 0.026 | +0.368 | 2 of 3 |

## Q4. Per-assay map a + b x model + c x Average

Coefficients fitted on the fold libraries (mean over libraries of the per-library least-squares fit; x = the fold model's rendering, A = the leave-one-out training Average of the official signal tracks):

| x | level | name | a | b (model) | c (Average) | libraries |
|---|---|---|---|---|---|---|
| none | group | accessibility | -1.442 | +8.265 | +0.485 | 3 |
| none | group | broad active | +0.098 | +0.449 | +0.394 | 10 |
| none | group | repressive | +0.078 | +0.247 | +0.494 | 7 |
| none | group | sharp active | -0.200 | +1.440 | +0.353 | 19 |
| none | assay | DNase-seq | -1.442 | +8.265 | +0.485 | 3 |
| none | assay | H2AFZ | -0.124 | +0.919 | +0.391 | 3 |
| none | assay | H2BK12ac | -0.067 | +1.110 | +0.034 | 1 |
| none | assay | H3K14ac | +0.054 | +0.713 | +0.036 | 1 |
| none | assay | H3K18ac | +0.063 | +0.944 | +0.062 | 1 |
| none | assay | H3K27ac | +0.077 | +0.555 | +0.444 | 2 |
| none | assay | H3K27me3 | +0.110 | +0.031 | +0.430 | 2 |
| none | assay | H3K36me3 | +0.061 | +0.326 | +0.632 | 3 |
| none | assay | H3K4ac | +0.128 | +0.327 | +0.029 | 1 |
| none | assay | H3K4me1 | +0.112 | +0.548 | +0.310 | 3 |
| none | assay | H3K4me2 | -0.200 | +0.687 | +0.501 | 1 |
| none | assay | H3K4me3 | -0.456 | +2.599 | +0.489 | 5 |
| none | assay | H3K79me1 | +0.201 | -0.009 | +0.355 | 2 |
| none | assay | H3K79me2 | -0.095 | +1.251 | +0.281 | 1 |
| none | assay | H3K9ac | -0.667 | +2.085 | +0.810 | 1 |
| none | assay | H3K9me3 | +0.064 | +0.333 | +0.519 | 5 |
| none | assay | H4K20me1 | +0.155 | +0.634 | +0.119 | 1 |
| none | assay | H4K8ac | -0.056 | +1.139 | +0.243 | 2 |
| none | assay | H4K91ac | -0.501 | +2.346 | +0.244 | 1 |
| ridge5 | group | accessibility | -1.226 | +6.972 | +0.442 | 3 |
| ridge5 | group | broad active | +0.055 | +0.867 | +0.182 | 10 |
| ridge5 | group | repressive | +0.050 | +0.447 | +0.410 | 7 |
| ridge5 | group | sharp active | -0.154 | +1.658 | +0.169 | 19 |
| ridge5 | assay | DNase-seq | -1.226 | +6.972 | +0.442 | 3 |
| ridge5 | assay | H2AFZ | -0.131 | +1.039 | +0.343 | 3 |
| ridge5 | assay | H2BK12ac | -0.062 | +1.126 | -0.070 | 1 |
| ridge5 | assay | H3K14ac | +0.101 | +0.528 | -0.005 | 1 |
| ridge5 | assay | H3K18ac | +0.025 | +1.079 | +0.067 | 1 |
| ridge5 | assay | H3K27ac | -0.005 | +1.227 | +0.256 | 2 |
| ridge5 | assay | H3K27me3 | +0.028 | +0.710 | +0.107 | 2 |
| ridge5 | assay | H3K36me3 | +0.100 | +0.787 | +0.299 | 3 |
| ridge5 | assay | H3K4ac | +0.113 | +0.361 | +0.043 | 1 |
| ridge5 | assay | H3K4me1 | -0.039 | +1.250 | +0.063 | 3 |
| ridge5 | assay | H3K4me2 | +0.004 | +0.319 | +0.412 | 1 |
| ridge5 | assay | H3K4me3 | -0.391 | +3.401 | +0.004 | 5 |
| ridge5 | assay | H3K79me1 | +0.196 | +0.111 | +0.270 | 2 |
| ridge5 | assay | H3K79me2 | -0.095 | +1.419 | +0.081 | 1 |
| ridge5 | assay | H3K9ac | -0.219 | +1.254 | +0.513 | 1 |
| ridge5 | assay | H3K9me3 | +0.058 | +0.342 | +0.532 | 5 |
| ridge5 | assay | H4K20me1 | +0.070 | +0.917 | +0.114 | 1 |
| ridge5 | assay | H4K8ac | -0.047 | +1.049 | +0.291 | 2 |
| ridge5 | assay | H4K91ac | -0.430 | +2.151 | +0.115 | 1 |

Validation, read once, recorded processing. Primary below 0 = the map is better than the reference on the same source.

| map input | coefficients | reference | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict (3-seed mean) | d_r | matched | experiments better | seed spread | worst seed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| x = model alone | per assay, else per group | recipe v2 | all | 45 | +0.478 | +0.554 | +0.458 | +0.493 | 0.102 | worse | -0.0331 | +0.082 | 16 of 45 | 0.142 | +0.585 |
| x = model alone | per assay, else per group | recipe v2 | narrow histone | 23 | +0.604 | +0.755 | +0.564 | +0.634 | 0.201 | worse | -0.0506 | +0.137 | 6 of 23 | 0.196 | +0.794 |
| x = model alone | per assay, else per group | recipe v2 | broad histone | 19 | +0.014 | +0.023 | +0.010 | +0.016 | 0.016 | tie | -0.0124 | +0.014 | 9 of 19 | 0.017 | +0.030 |
| x = model alone | per assay, else per group | recipe v2 | accessibility | 3 | +2.456 | +2.386 | +2.477 | +2.431 | 0.095 | worse | -0.0305 | +0.087 | 1 of 3 | 0.074 | +2.502 |
| x = model alone | per assay, else per group | model alone | all | 45 | +0.408 | +0.478 | +0.385 | +0.431 | 0.097 | worse | +0.0080 | -0.019 | 18 of 45 | 0.142 | +0.523 |
| x = model alone | per assay, else per group | model alone | narrow histone | 23 | +0.532 | +0.661 | +0.476 | +0.564 | 0.190 | worse | -0.0082 | +0.001 | 7 of 23 | 0.196 | +0.724 |
| x = model alone | per assay, else per group | model alone | broad histone | 19 | -0.017 | +0.002 | -0.008 | +0.000 | 0.022 | tie | +0.0153 | -0.015 | 10 of 19 | 0.017 | +0.014 |
| x = model alone | per assay, else per group | model alone | accessibility | 3 | +2.143 | +2.088 | +2.186 | +2.133 | 0.098 | worse | +0.0866 | -0.202 | 1 of 3 | 0.074 | +2.204 |
| x = model alone | per mark group | recipe v2 | all | 45 | +0.423 | +0.497 | +0.408 | +0.436 | 0.095 | worse | -0.0320 | +0.079 | 18 of 45 | 0.137 | +0.532 |
| x = model alone | per mark group | recipe v2 | narrow histone | 23 | +0.474 | +0.620 | +0.444 | +0.501 | 0.189 | worse | -0.0466 | +0.131 | 8 of 23 | 0.189 | +0.666 |
| x = model alone | per mark group | recipe v2 | broad histone | 19 | +0.039 | +0.049 | +0.038 | +0.043 | 0.016 | worse | -0.0145 | +0.016 | 9 of 19 | 0.020 | +0.059 |
| x = model alone | per mark group | recipe v2 | accessibility | 3 | +2.456 | +2.386 | +2.477 | +2.431 | 0.095 | worse | -0.0305 | +0.087 | 1 of 3 | 0.074 | +2.502 |
| x = model alone | per mark group | model alone | all | 45 | +0.352 | +0.421 | +0.336 | +0.374 | 0.090 | worse | +0.0091 | -0.021 | 21 of 45 | 0.137 | +0.470 |
| x = model alone | per mark group | model alone | narrow histone | 23 | +0.402 | +0.527 | +0.355 | +0.431 | 0.178 | worse | -0.0043 | -0.005 | 9 of 23 | 0.189 | +0.596 |
| x = model alone | per mark group | model alone | broad histone | 19 | +0.009 | +0.029 | +0.020 | +0.027 | 0.022 | worse | +0.0132 | -0.013 | 11 of 19 | 0.020 | +0.044 |
| x = model alone | per mark group | model alone | accessibility | 3 | +2.143 | +2.088 | +2.186 | +2.133 | 0.098 | worse | +0.0866 | -0.202 | 1 of 3 | 0.074 | +2.204 |
| x = current blend | per assay, else per group | recipe v2 | all | 45 | +0.278 | +0.323 | +0.297 | +0.300 | 0.046 | worse | +0.0108 | -0.028 | 22 of 45 | 0.081 | +0.356 |
| x = current blend | per assay, else per group | recipe v2 | narrow histone | 23 | +0.353 | +0.439 | +0.402 | +0.397 | 0.086 | worse | +0.0007 | -0.005 | 8 of 23 | 0.107 | +0.485 |
| x = current blend | per assay, else per group | recipe v2 | broad histone | 19 | -0.033 | -0.023 | -0.038 | -0.031 | 0.016 | better | +0.0127 | -0.018 | 13 of 19 | 0.020 | -0.016 |
| x = current blend | per assay, else per group | recipe v2 | accessibility | 3 | +1.667 | +1.632 | +1.615 | +1.651 | 0.053 | worse | +0.0761 | -0.268 | 1 of 3 | 0.095 | +1.722 |
| x = current blend | per assay, else per group | model alone | all | 45 | +0.207 | +0.247 | +0.225 | +0.238 | 0.040 | worse | +0.0519 | -0.129 | 24 of 45 | 0.081 | +0.293 |
| x = current blend | per assay, else per group | model alone | narrow histone | 23 | +0.281 | +0.346 | +0.313 | +0.327 | 0.065 | worse | +0.0431 | -0.141 | 9 of 23 | 0.107 | +0.415 |
| x = current blend | per assay, else per group | model alone | broad histone | 19 | -0.064 | -0.044 | -0.056 | -0.047 | 0.022 | better | +0.0404 | -0.047 | 14 of 19 | 0.020 | -0.032 |
| x = current blend | per assay, else per group | model alone | accessibility | 3 | +1.354 | +1.334 | +1.325 | +1.353 | 0.030 | worse | +0.1932 | -0.557 | 1 of 3 | 0.095 | +1.424 |
| x = current blend | per mark group | recipe v2 | all | 45 | +0.209 | +0.249 | +0.228 | +0.228 | 0.040 | worse | +0.0104 | -0.027 | 26 of 45 | 0.076 | +0.283 |
| x = current blend | per mark group | recipe v2 | narrow histone | 23 | +0.211 | +0.287 | +0.257 | +0.250 | 0.076 | worse | +0.0017 | -0.006 | 10 of 23 | 0.099 | +0.335 |
| x = current blend | per mark group | recipe v2 | broad histone | 19 | -0.025 | -0.016 | -0.027 | -0.022 | 0.016 | better | +0.0107 | -0.015 | 15 of 19 | 0.021 | -0.007 |
| x = current blend | per mark group | recipe v2 | accessibility | 3 | +1.667 | +1.632 | +1.615 | +1.651 | 0.053 | worse | +0.0761 | -0.268 | 1 of 3 | 0.095 | +1.722 |
| x = current blend | per mark group | model alone | all | 45 | +0.138 | +0.173 | +0.155 | +0.166 | 0.034 | worse | +0.0516 | -0.128 | 26 of 45 | 0.076 | +0.221 |
| x = current blend | per mark group | model alone | narrow histone | 23 | +0.139 | +0.194 | +0.168 | +0.179 | 0.055 | worse | +0.0440 | -0.142 | 11 of 23 | 0.099 | +0.265 |
| x = current blend | per mark group | model alone | broad histone | 19 | -0.055 | -0.037 | -0.045 | -0.038 | 0.022 | better | +0.0384 | -0.044 | 14 of 19 | 0.021 | -0.023 |
| x = current blend | per mark group | model alone | accessibility | 3 | +1.354 | +1.334 | +1.325 | +1.353 | 0.030 | worse | +0.1932 | -0.557 | 1 of 3 | 0.095 | +1.424 |

Diagnostic, not a recipe step: the same map with coefficients from the OTHER validation experiments (leave one experiment out), fitted on the same source's rendering by the final models.

| map input | coefficients | reference | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict (3-seed mean) | d_r | matched | experiments better | seed spread | worst seed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| x = model alone | per assay, else per group | recipe v2 | all | 45 | +0.258 | +0.255 | +0.275 | +0.255 | 0.022 | worse | -0.0303 | +0.080 | 15 of 45 | 0.077 | +0.320 |
| x = model alone | per assay, else per group | recipe v2 | narrow histone | 23 | +0.158 | +0.159 | +0.219 | +0.165 | 0.070 | worse | -0.0438 | +0.132 | 6 of 23 | 0.095 | +0.256 |
| x = model alone | per assay, else per group | recipe v2 | broad histone | 19 | +0.272 | +0.265 | +0.243 | +0.258 | 0.030 | worse | -0.0125 | +0.012 | 7 of 19 | 0.053 | +0.297 |
| x = model alone | per assay, else per group | recipe v2 | accessibility | 3 | +0.938 | +0.924 | +0.915 | +0.928 | 0.023 | worse | -0.0387 | +0.111 | 2 of 3 | 0.041 | +0.963 |
| x = model alone | per assay, else per group | model alone | all | 45 | +0.187 | +0.179 | +0.203 | +0.193 | 0.025 | worse | +0.0109 | -0.021 | 20 of 45 | 0.077 | +0.258 |
| x = model alone | per assay, else per group | model alone | narrow histone | 23 | +0.086 | +0.066 | +0.130 | +0.095 | 0.066 | worse | -0.0015 | -0.004 | 10 of 23 | 0.095 | +0.186 |
| x = model alone | per assay, else per group | model alone | broad histone | 19 | +0.241 | +0.244 | +0.224 | +0.242 | 0.022 | worse | +0.0151 | -0.017 | 8 of 19 | 0.053 | +0.281 |
| x = model alone | per assay, else per group | model alone | accessibility | 3 | +0.625 | +0.626 | +0.624 | +0.630 | 0.019 | worse | +0.0784 | -0.178 | 2 of 3 | 0.041 | +0.665 |
| x = model alone | per mark group | recipe v2 | all | 45 | +0.218 | +0.246 | +0.209 | +0.208 | 0.038 | worse | -0.0275 | +0.074 | 19 of 45 | 0.111 | +0.307 |
| x = model alone | per mark group | recipe v2 | narrow histone | 23 | +0.195 | +0.249 | +0.199 | +0.191 | 0.059 | worse | -0.0404 | +0.123 | 8 of 23 | 0.147 | +0.340 |
| x = model alone | per mark group | recipe v2 | broad histone | 19 | +0.132 | +0.135 | +0.110 | +0.116 | 0.028 | worse | -0.0100 | +0.009 | 9 of 19 | 0.049 | +0.162 |
| x = model alone | per mark group | recipe v2 | accessibility | 3 | +0.938 | +0.924 | +0.915 | +0.928 | 0.023 | worse | -0.0387 | +0.111 | 2 of 3 | 0.041 | +0.963 |
| x = model alone | per mark group | model alone | all | 45 | +0.148 | +0.170 | +0.137 | +0.146 | 0.034 | worse | +0.0137 | -0.027 | 22 of 45 | 0.111 | +0.244 |
| x = model alone | per mark group | model alone | narrow histone | 23 | +0.123 | +0.156 | +0.111 | +0.121 | 0.046 | worse | +0.0019 | -0.012 | 10 of 23 | 0.147 | +0.270 |
| x = model alone | per mark group | model alone | broad histone | 19 | +0.102 | +0.115 | +0.092 | +0.100 | 0.023 | worse | +0.0176 | -0.020 | 10 of 19 | 0.049 | +0.146 |
| x = model alone | per mark group | model alone | accessibility | 3 | +0.625 | +0.626 | +0.624 | +0.630 | 0.019 | worse | +0.0784 | -0.178 | 2 of 3 | 0.041 | +0.665 |
| x = current blend | per assay, else per group | recipe v2 | all | 45 | +0.178 | +0.206 | +0.188 | +0.189 | 0.028 | worse | +0.0068 | -0.017 | 23 of 45 | 0.076 | +0.246 |
| x = current blend | per assay, else per group | recipe v2 | narrow histone | 23 | +0.051 | +0.092 | +0.084 | +0.070 | 0.044 | worse | -0.0010 | +0.002 | 14 of 23 | 0.077 | +0.144 |
| x = current blend | per assay, else per group | recipe v2 | broad histone | 19 | +0.239 | +0.269 | +0.214 | +0.242 | 0.055 | worse | +0.0088 | -0.014 | 7 of 19 | 0.054 | +0.274 |
| x = current blend | per assay, else per group | recipe v2 | accessibility | 3 | +0.761 | +0.676 | +0.812 | +0.756 | 0.138 | worse | +0.0538 | -0.189 | 2 of 3 | 0.148 | +0.853 |
| x = current blend | per assay, else per group | model alone | all | 45 | +0.107 | +0.130 | +0.115 | +0.126 | 0.023 | worse | +0.0479 | -0.118 | 23 of 45 | 0.076 | +0.184 |
| x = current blend | per assay, else per group | model alone | narrow histone | 23 | -0.021 | -0.001 | -0.005 | +0.000 | 0.036 | tie | +0.0413 | -0.134 | 13 of 23 | 0.077 | +0.074 |
| x = current blend | per assay, else per group | model alone | broad histone | 19 | +0.209 | +0.249 | +0.196 | +0.226 | 0.055 | worse | +0.0365 | -0.043 | 8 of 19 | 0.054 | +0.258 |
| x = current blend | per assay, else per group | model alone | accessibility | 3 | +0.448 | +0.378 | +0.521 | +0.458 | 0.144 | worse | +0.1709 | -0.479 | 2 of 3 | 0.148 | +0.554 |
| x = current blend | per mark group | recipe v2 | all | 45 | +0.153 | +0.162 | +0.140 | +0.149 | 0.022 | worse | +0.0085 | -0.021 | 25 of 45 | 0.073 | +0.208 |
| x = current blend | per mark group | recipe v2 | narrow histone | 23 | +0.087 | +0.114 | +0.072 | +0.086 | 0.043 | worse | +0.0018 | -0.007 | 14 of 23 | 0.075 | +0.155 |
| x = current blend | per mark group | recipe v2 | broad histone | 19 | +0.137 | +0.139 | +0.115 | +0.129 | 0.026 | worse | +0.0093 | -0.011 | 9 of 19 | 0.048 | +0.171 |
| x = current blend | per mark group | recipe v2 | accessibility | 3 | +0.761 | +0.676 | +0.812 | +0.756 | 0.138 | worse | +0.0538 | -0.189 | 2 of 3 | 0.148 | +0.853 |
| x = current blend | per mark group | model alone | all | 45 | +0.083 | +0.086 | +0.067 | +0.086 | 0.020 | worse | +0.0496 | -0.121 | 28 of 45 | 0.073 | +0.146 |
| x = current blend | per mark group | model alone | narrow histone | 23 | +0.015 | +0.021 | -0.016 | +0.016 | 0.040 | tie | +0.0442 | -0.142 | 15 of 23 | 0.075 | +0.085 |
| x = current blend | per mark group | model alone | broad histone | 19 | +0.106 | +0.118 | +0.097 | +0.113 | 0.022 | worse | +0.0370 | -0.040 | 11 of 19 | 0.048 | +0.155 |
| x = current blend | per mark group | model alone | accessibility | 3 | +0.448 | +0.378 | +0.521 | +0.458 | 0.144 | worse | +0.1709 | -0.479 | 2 of 3 | 0.148 | +0.554 |

One pooled least-squares fit per mark group in place of the mean of the per-library fits (3-seed mean, against recipe v2):

| map input | weights | fitted on | class | n | primary | d_r | matched | experiments better |
|---|---|---|---|---|---|---|---|---|
| x = model alone | none | fold libraries | all | 45 | +0.652 | -0.0393 | +0.092 | 14 of 45 |
| x = model alone | none | fold libraries | narrow histone | 23 | +1.011 | -0.0484 | +0.135 | 6 of 23 |
| x = model alone | none | fold libraries | broad histone | 19 | +0.101 | -0.0315 | +0.043 | 7 of 19 |
| x = model alone | none | fold libraries | accessibility | 3 | +1.379 | -0.0184 | +0.083 | 1 of 3 |
| x = model alone | none | other validation experiments (diagnostic) | all | 45 | +0.244 | -0.0319 | +0.091 | 17 of 45 |
| x = model alone | none | other validation experiments (diagnostic) | narrow histone | 23 | +0.135 | -0.0414 | +0.138 | 8 of 23 |
| x = model alone | none | other validation experiments (diagnostic) | broad histone | 19 | +0.235 | -0.0116 | +0.015 | 8 of 19 |
| x = model alone | none | other validation experiments (diagnostic) | accessibility | 3 | +1.133 | -0.0881 | +0.218 | 1 of 3 |
| x = model alone | per experiment 1 / variance | fold libraries | all | 45 | +0.110 | -0.0347 | +0.092 | 11 of 45 |
| x = model alone | per experiment 1 / variance | fold libraries | narrow histone | 23 | +0.094 | -0.0433 | +0.140 | 4 of 23 |
| x = model alone | per experiment 1 / variance | fold libraries | broad histone | 19 | +0.062 | -0.0278 | +0.037 | 5 of 19 |
| x = model alone | per experiment 1 / variance | fold libraries | accessibility | 3 | +0.533 | -0.0132 | +0.077 | 2 of 3 |
| x = model alone | per experiment 1 / variance | other validation experiments (diagnostic) | all | 45 | +0.148 | -0.0359 | +0.099 | 11 of 45 |
| x = model alone | per experiment 1 / variance | other validation experiments (diagnostic) | narrow histone | 23 | +0.160 | -0.0416 | +0.134 | 2 of 23 |
| x = model alone | per experiment 1 / variance | other validation experiments (diagnostic) | broad histone | 19 | -0.000 | -0.0104 | +0.010 | 8 of 19 |
| x = model alone | per experiment 1 / variance | other validation experiments (diagnostic) | accessibility | 3 | +0.989 | -0.1539 | +0.399 | 1 of 3 |
| x = current blend | none | fold libraries | all | 45 | +0.429 | -0.0158 | +0.042 | 20 of 45 |
| x = current blend | none | fold libraries | narrow histone | 23 | +0.684 | -0.0314 | +0.084 | 7 of 23 |
| x = current blend | none | fold libraries | broad histone | 19 | +0.013 | +0.0017 | +0.000 | 12 of 19 |
| x = current blend | none | fold libraries | accessibility | 3 | +1.105 | -0.0077 | -0.008 | 1 of 3 |
| x = current blend | none | other validation experiments (diagnostic) | all | 45 | +0.216 | +0.0039 | -0.011 | 24 of 45 |
| x = current blend | none | other validation experiments (diagnostic) | narrow histone | 23 | +0.089 | +0.0013 | -0.005 | 16 of 23 |
| x = current blend | none | other validation experiments (diagnostic) | broad histone | 19 | +0.235 | +0.0023 | -0.003 | 7 of 19 |
| x = current blend | none | other validation experiments (diagnostic) | accessibility | 3 | +1.074 | +0.0343 | -0.106 | 1 of 3 |
| x = current blend | per experiment 1 / variance | fold libraries | all | 45 | +0.043 | -0.0035 | +0.008 | 13 of 45 |
| x = current blend | per experiment 1 / variance | fold libraries | narrow histone | 23 | +0.055 | -0.0051 | +0.017 | 4 of 23 |
| x = current blend | per experiment 1 / variance | fold libraries | broad histone | 19 | +0.024 | -0.0049 | +0.010 | 7 of 19 |
| x = current blend | per experiment 1 / variance | fold libraries | accessibility | 3 | +0.069 | +0.0174 | -0.072 | 2 of 3 |
| x = current blend | per experiment 1 / variance | other validation experiments (diagnostic) | all | 45 | +0.054 | +0.0040 | -0.001 | 17 of 45 |
| x = current blend | per experiment 1 / variance | other validation experiments (diagnostic) | narrow histone | 23 | +0.069 | -0.0026 | +0.009 | 4 of 23 |
| x = current blend | per experiment 1 / variance | other validation experiments (diagnostic) | broad histone | 19 | -0.024 | +0.0109 | -0.015 | 11 of 19 |
| x = current blend | per experiment 1 / variance | other validation experiments (diagnostic) | accessibility | 3 | +0.425 | +0.0119 | +0.001 | 2 of 3 |

Mean least-squares coefficients per mark group on validation (3-seed mean; diagnostic) beside the coefficients fitted on the fold libraries:

| x | mark group | validation experiments | a (validation) | b (validation) | c (validation) | a (fold) | b (fold) | c (fold) |
|---|---|---|---|---|---|---|---|---|
| none | accessibility | 3 | -0.209 | +2.359 | +0.170 | -1.442 | +8.265 | +0.485 |
| none | broad active | 13 | -0.081 | +1.015 | +0.426 | +0.098 | +0.449 | +0.394 |
| none | repressive | 6 | +0.129 | +0.395 | +0.509 | +0.078 | +0.247 | +0.494 |
| none | sharp active | 23 | -0.092 | +1.349 | +0.103 | -0.200 | +1.440 | +0.353 |
| ridge5 | accessibility | 3 | -0.364 | +3.323 | +0.143 | -1.226 | +6.972 | +0.442 |
| ridge5 | broad active | 13 | -0.135 | +1.262 | +0.417 | +0.055 | +0.867 | +0.182 |
| ridge5 | repressive | 6 | +0.096 | +0.752 | +0.330 | +0.050 | +0.447 | +0.410 |
| ridge5 | sharp active | 23 | -0.094 | +1.360 | +0.097 | -0.154 | +1.658 | +0.169 |

The training Average of the official signal tracks alone (a = 0, b = 0, c = 1), against the 3-seed mean:

| class | reference | n | primary | d_r | matched | experiments better |
|---|---|---|---|---|---|---|
| all | recipe v2 | 45 | +0.731 | -0.1053 | +0.203 | 7 of 45 |
| all | model alone | 45 | +0.669 | -0.0642 | +0.102 | 12 of 45 |
| narrow histone | recipe v2 | 23 | +0.904 | -0.1532 | +0.318 | 2 of 23 |
| narrow histone | model alone | 23 | +0.834 | -0.1108 | +0.182 | 3 of 23 |
| broad histone | recipe v2 | 19 | +0.312 | -0.0462 | +0.063 | 5 of 19 |
| broad histone | model alone | 19 | +0.296 | -0.0185 | +0.034 | 9 of 19 |
| accessibility | recipe v2 | 3 | +2.063 | -0.1129 | +0.212 | 0 of 3 |
| accessibility | model alone | 3 | +1.765 | +0.0041 | -0.077 | 0 of 3 |
