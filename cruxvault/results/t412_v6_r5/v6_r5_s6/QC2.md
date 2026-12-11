# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r5_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r5/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 6 | 6 | 1 | 22.50 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 4 | 4 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 2 | 2 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K18ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | pass | pass |
| H3K23ac | no | 4 | 4 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.50 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 23.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.75 | pass | not run | not run | pass | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 23.00 | pass | fail | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.25 | pass | fail | pass | pass | fail |
| H3K56ac | no | 10 | 10 | 3 | 23.00 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 5 | 23.00 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.75 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 25.25 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H4K12ac | no | 2 | 2 | 1 | 23.00 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.25 | pass | not run | not run | fail | fail |
| H4K8ac | no | 12 | 12 | 5 | 23.25 | pass | fail | pass | fail | fail |
| H4K91ac | no | 6 | 6 | 4 | 24.00 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 21.75 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.7838 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.7018 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.3464 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.1318 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0905 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1487 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 5.2491 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.1309 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.1049 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.3996 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.6841 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.4064 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.3863 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7239 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 5.4127 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 18.5542 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.6127 | 0.5982 | [0.3978, 0.7230] | 0.0702 | 0.153 | 0.626 | pass |
| DNase-seq | acf_100bp | 26 | 16 | 0.4823 | 0.4835 | [0.3307, 0.5925] | 0.0185 | 0.903 | 1.000 | pass |
| DNase-seq | acf_1kb | 26 | 16 | 0.1950 | 0.1621 | [0.1064, 0.3056] | 0.0287 | 0.131 | 0.565 | pass |
| DNase-seq | acf_10kb | 26 | 16 | 0.0992 | 0.0743 | [0.0474, 0.1806] | 0.0269 | 0.016 | 0.101 | pass |
| DNase-seq | acf_100kb | 26 | 16 | 0.0705 | 0.0480 | [0.0282, 0.1236] | 0.0188 | 0.028 | 0.160 | pass |
| DNase-seq | top1_share | 26 | 16 | 0.1349 | 0.2079 | [0.1083, 0.3238] | 0.0734 | 0.001 | 0.007 | fail |
| DNase-seq | gc_slope | 26 | 16 | 4.6664 | 3.7705 | [1.0419, 5.8894] | 1.0499 | 0.057 | 0.297 | pass |
| DNase-seq | map_slope | 26 | 16 | -0.7756 | -0.7072 | [-0.8379, -0.5621] | 0.0689 | 0.025 | 0.146 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0617 | 0.0687 | [0.0431, 0.1150] | 0.0074 | 0.397 | 0.949 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.2428 | 0.2207 | [0.1619, 0.3175] | 0.0266 | 0.380 | 0.943 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6553 | 0.6431 | [0.5778, 0.7039] | 0.0142 | 0.540 | 0.989 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.5570 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 1.7877 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 5.6419 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 16.5312 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.7199 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.4843 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2124 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0872 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0484 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1853 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 5.8459 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.7336 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1339 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.5837 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5120 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7395 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 1.8841 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 8.3937 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 20.7246 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.6234 | 0.5854 | [0.4441, 0.7108] | 0.0765 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.4172 | 0.4917 | [0.3531, 0.5450] | 0.0794 | 0.657 | 1.000 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.1741 | 0.2726 | [0.2171, 0.3978] | 0.1150 | 0.057 | 0.343 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.1274 | 0.2055 | [0.1707, 0.2965] | 0.0924 | 0.057 | 0.343 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.0919 | 0.1524 | [0.1177, 0.1983] | 0.0611 | 0.057 | 0.343 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0975 | 0.1169 | [0.0785, 0.1947] | 0.0353 | 0.257 | 0.886 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 7.7796 | 11.3601 | [9.2125, 18.5474] | 4.6701 | 0.143 | 0.671 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6921 | -0.8474 | [-1.1233, -0.6483] | 0.1753 | 0.229 | 0.814 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1062 | 0.1029 | [0.0847, 0.1467] | 0.0145 | 0.814 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3020 | 0.3940 | [0.3621, 0.8457] | 0.2077 | 0.286 | 0.900 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7259 | 0.7733 | [0.6553, 0.7880] | 0.0462 | 0.357 | 0.957 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.6457 | 0.6969 | [0.5541, 0.7637] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.3972 | 2.8012 | [2.4100, 2.9088] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 5.6381 | 6.2775 | [4.8808, 9.6696] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 9.2933 | 11.8293 | [6.8706, 20.5758] | n/a | n/a | n/a | report |
| H2AK9ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK12ac | acf_25bp | 6 | 4 | 0.8697 | 0.8116 | [0.7674, 0.8841] | 0.0698 | 0.571 | 1.000 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.6612 | 0.6077 | [0.4825, 0.6301] | 0.1049 | 0.538 | 0.990 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3566 | 0.3097 | [0.2198, 0.3585] | 0.0643 | 0.543 | 0.990 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2411 | 0.2151 | [0.1634, 0.2680] | 0.0339 | 0.700 | 1.000 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1818 | 0.1466 | [0.1196, 0.1898] | 0.0351 | 0.486 | 0.971 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1435 | 0.1081 | [0.0752, 0.1537] | 0.0236 | 0.886 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 17.2387 | 16.3289 | [9.2889, 21.2386] | 3.6495 | 0.471 | 0.971 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6433 | -0.8045 | [-0.8245, -0.7573] | 0.1088 | 0.086 | 0.290 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0884 | 0.1060 | [0.0924, 0.1312] | 0.0200 | 0.790 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4514 | 0.4904 | [0.4784, 0.5400] | 0.0774 | 1.000 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7960 | 0.7663 | [0.7471, 0.7812] | 0.0517 | 0.467 | 0.967 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.5383 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.1417 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 7.1443 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 15.1051 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK5ac | acf_25bp | 2 | 3 | 0.5453 | 0.8050 | [0.6997, 0.8095] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 3 | 0.2453 | 0.6528 | [0.3812, 0.6731] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 3 | 0.0759 | 0.2947 | [0.1479, 0.4723] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 3 | 0.0584 | 0.1989 | [0.0983, 0.2684] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 3 | 0.0329 | 0.1405 | [0.0651, 0.1584] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 3 | 0.0630 | 0.0821 | [0.0780, 0.2271] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 3 | 0.0798 | 5.2110 | [4.0064, 7.7865] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 3 | -0.6919 | -0.7778 | [-0.8050, -0.7610] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1208 | 0.1268 | [0.1194, 0.1495] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3448 | 0.4817 | [0.3970, 0.6354] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5418 | 0.6170 | [0.5598, 0.6203] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 3 | 0.4584 | 0.4801 | [0.3972, 0.6002] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 3 | 0.2991 | 0.4624 | [0.0462, 0.7083] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 3 | 1.8659 | 1.9478 | [1.8595, 2.1811] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 3 | 3.4327 | 4.4140 | [4.1871, 9.2064] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 3 | 5.7829 | 8.3237 | [7.4534, 26.5430] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.8584 | 0.7635 | [0.7191, 0.8127] | 0.0980 | 0.429 | 1.000 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.6906 | 0.5694 | [0.5234, 0.6114] | 0.1532 | 0.314 | 0.943 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3589 | 0.3028 | [0.2455, 0.4108] | 0.0641 | 0.771 | 1.000 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2367 | 0.2140 | [0.1684, 0.3040] | 0.0251 | 1.000 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.1892 | 0.1678 | [0.1314, 0.2215] | 0.0293 | 1.000 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1325 | 0.1301 | [0.0988, 0.1591] | 0.0122 | 1.000 | 1.000 | pass |
| H3K14ac | gc_slope | 4 | 4 | 11.8365 | 15.9194 | [7.8578, 22.1388] | 3.7148 | 0.543 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.6444 | -0.8954 | [-1.0258, -0.7775] | 0.2422 | 0.086 | 0.414 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0669 | 0.0640 | [0.0488, 0.0907] | 0.0085 | 0.843 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4329 | 0.2203 | [0.1918, 0.3267] | 0.1717 | 0.214 | 0.743 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7854 | 0.7715 | [0.6076, 0.8013] | 0.0579 | 0.457 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.5416 | 0.6365 | [0.5604, 0.6592] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.1683 | 2.3192 | [1.9089, 2.5785] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 6.4542 | 6.5027 | [4.8974, 7.2910] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 14.2529 | 13.7173 | [9.6638, 17.2732] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 4 | 0.9019 | 0.8407 | [0.7734, 0.9118] | 0.0713 | 0.114 | 0.514 | pass |
| H3K18ac | acf_100bp | 4 | 4 | 0.7385 | 0.6279 | [0.5388, 0.7759] | 0.1082 | 0.371 | 0.929 | pass |
| H3K18ac | acf_1kb | 4 | 4 | 0.3835 | 0.3341 | [0.2517, 0.5765] | 0.0610 | 1.000 | 1.000 | pass |
| H3K18ac | acf_10kb | 4 | 4 | 0.2414 | 0.2450 | [0.1764, 0.3706] | 0.0321 | 1.000 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 4 | 0.1819 | 0.1874 | [0.1327, 0.2312] | 0.0112 | 1.000 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 4 | 0.1306 | 0.1120 | [0.0905, 0.2356] | 0.0355 | 1.000 | 1.000 | pass |
| H3K18ac | gc_slope | 4 | 4 | 11.6028 | 13.6643 | [7.7922, 20.8025] | 2.8555 | 0.771 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 4 | -0.6882 | -0.8207 | [-1.0232, -0.7324] | 0.1786 | 0.314 | 0.886 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0763 | 0.0893 | [0.0641, 0.1329] | 0.0200 | 0.643 | 1.000 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3620 | 0.4687 | [0.3142, 0.9163] | 0.2160 | 0.471 | 0.971 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7786 | 0.7776 | [0.4971, 0.8353] | 0.0737 | 0.500 | 1.000 | pass |
| H3K18ac | zero_frac | 4 | 4 | 0.4577 | 0.5735 | [0.4998, 0.6694] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 4 | 0.2717 | 0.0000 | [0.0000, 0.5178] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 4 | 2.0884 | 2.0078 | [1.6614, 2.4939] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 4 | 6.1817 | 5.8303 | [4.9064, 10.2334] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 4 | 14.1981 | 11.4069 | [8.9504, 26.5606] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 36 | 17 | 0.3406 | 0.3721 | [0.1911, 0.6416] | 0.0501 | 0.531 | 0.988 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2280 | 0.3040 | [0.1646, 0.6021] | 0.0562 | 0.405 | 0.949 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1078 | 0.1391 | [0.0755, 0.4216] | 0.0462 | 0.284 | 0.847 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0488 | 0.0691 | [0.0374, 0.1642] | 0.0202 | 0.193 | 0.702 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0326 | 0.0485 | [0.0195, 0.0833] | 0.0093 | 0.474 | 0.974 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1583 | 0.1920 | [0.0923, 0.4931] | 0.0411 | 0.266 | 0.822 | pass |
| H3K27ac | gc_slope | 36 | 17 | 4.9932 | 5.4064 | [0.1553, 10.3434] | 1.0879 | 0.306 | 0.871 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6801 | -0.6929 | [-0.9479, -0.5193] | 0.0399 | 0.389 | 0.941 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1137 | 0.1264 | [0.0982, 0.1716] | 0.0088 | 0.706 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3017 | 0.4056 | [0.2948, 1.0774] | 0.0910 | 0.512 | 0.985 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4831 | 0.4669 | [0.3794, 0.5335] | 0.0269 | 0.084 | 0.403 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7962 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.4138 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.2329 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 16.4878 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.5861 | 0.4664 | [0.3282, 0.7452] | 0.0774 | 0.211 | 0.723 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.4663 | 0.3305 | [0.2046, 0.6486] | 0.0835 | 0.201 | 0.702 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1791 | 0.1738 | [0.0812, 0.4513] | 0.0369 | 0.688 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1310 | 0.1170 | [0.0575, 0.3495] | 0.0307 | 0.544 | 0.991 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0864 | 0.0763 | [0.0318, 0.2211] | 0.0214 | 0.491 | 0.980 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0877 | 0.0950 | [0.0666, 0.1885] | 0.0146 | 0.449 | 0.970 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 5.5432 | 7.6142 | [1.0247, 12.1470] | 1.5763 | 0.252 | 0.792 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6503 | -0.7078 | [-1.0620, -0.5787] | 0.0902 | 0.053 | 0.270 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1174 | 0.0992 | [0.0798, 0.1785] | 0.0118 | 0.401 | 0.946 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1744 | 0.1672 | [0.1303, 0.8506] | 0.0561 | 0.785 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6241 | 0.5939 | [0.5217, 0.6960] | 0.0317 | 0.086 | 0.392 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.5722 | 0.6471 | [0.4516, 0.7118] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.7591] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0153 | 2.4763 | [1.7279, 2.8336] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 4.5955 | 5.2015 | [3.8543, 8.3481] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 8.7438 | 10.5315 | [6.0413, 24.7196] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.5729 | 0.4927 | [0.2435, 0.6670] | 0.1142 | 0.032 | 0.189 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.4586 | 0.3464 | [0.1937, 0.5912] | 0.1208 | 0.057 | 0.296 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2492 | 0.2173 | [0.0896, 0.4774] | 0.0903 | 0.128 | 0.558 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1866 | 0.1623 | [0.0686, 0.3679] | 0.0590 | 0.195 | 0.727 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.1041 | 0.0872 | [0.0351, 0.1719] | 0.0378 | 0.064 | 0.326 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1348 | 0.1247 | [0.0718, 0.2049] | 0.0133 | 0.599 | 0.998 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.8339 | 6.8900 | [-0.6275, 10.5850] | 1.6876 | 0.078 | 0.384 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6638 | -0.7544 | [-0.9455, -0.5871] | 0.0974 | 0.007 | 0.045 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1019 | 0.0930 | [0.0748, 0.1933] | 0.0073 | 0.905 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2968 | 0.3509 | [0.2440, 0.7378] | 0.1523 | 0.165 | 0.651 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5869 | 0.5879 | [0.4586, 0.6381] | 0.0206 | 0.636 | 0.998 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7202 | 0.7189 | [0.5501, 0.7980] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.1559 | 2.0162 | [1.5247, 2.7636] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.1098 | 6.6484 | [4.3698, 11.2906] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 13.5000 | 12.0659 | [6.2561, 19.7873] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.6637 | 0.6770 | [0.5245, 0.7849] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.2787 | 0.5017 | [0.4017, 0.6202] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.1256 | 0.2565 | [0.1671, 0.4528] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.0886 | 0.1949 | [0.1260, 0.2963] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.0658 | 0.1311 | [0.0963, 0.1859] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.0936 | 0.1120 | [0.0656, 0.2284] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 6.0403 | 10.7080 | [8.2763, 17.1398] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.7649 | -0.7413 | [-1.0676, -0.6492] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.1267 | 0.1336 | [0.1147, 0.1629] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.3338 | 0.4253 | [0.3683, 0.8562] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6602 | 0.7593 | [0.5747, 0.7753] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.6271 | 0.6516 | [0.4405, 0.7449] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.4547] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 2.4831 | 2.2666 | [1.7473, 2.3664] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 4.6803 | 5.6666 | [3.8611, 9.9411] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 8.8827 | 11.3331 | [5.6965, 25.8017] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5259 | 0.5221 | [0.2062, 0.7075] | 0.0660 | 0.465 | 0.974 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4165 | 0.3745 | [0.1705, 0.6544] | 0.0430 | 0.848 | 1.000 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2062 | 0.2144 | [0.0814, 0.4510] | 0.0278 | 0.933 | 1.000 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1218 | 0.1102 | [0.0507, 0.2483] | 0.0114 | 0.983 | 1.000 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0816 | 0.0687 | [0.0215, 0.1667] | 0.0156 | 0.603 | 0.997 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1080 | 0.1524 | [0.0650, 0.3228] | 0.0530 | 0.009 | 0.057 | fail |
| H3K4me1 | gc_slope | 36 | 13 | 4.8155 | 4.9159 | [-1.0937, 12.5227] | 1.2821 | 0.473 | 0.977 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6733 | -0.7655 | [-1.0206, -0.5195] | 0.1198 | 0.003 | 0.019 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.1329 | 0.0984 | [0.0752, 0.2205] | 0.0217 | 0.066 | 0.307 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5242 | 0.4502 | [0.3754, 0.8002] | 0.0548 | 0.909 | 1.000 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5217 | 0.4577 | [0.4124, 0.5182] | 0.0615 | 0.006 | 0.036 | fail |
| H3K4me1 | zero_frac | 36 | 13 | 0.6712 | 0.7435 | [0.5474, 0.7999] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.1071 | 2.1022 | [1.2859, 2.6617] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 5.7836 | 8.4090 | [3.3797, 13.7925] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 10.0872 | 14.9863 | [5.6329, 36.4028] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.5515 | 0.3866 | [0.1768, 0.6458] | 0.1417 | 0.012 | 0.073 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4331 | 0.3008 | [0.1356, 0.5698] | 0.1138 | 0.041 | 0.205 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2345 | 0.1490 | [0.0364, 0.3318] | 0.0818 | 0.026 | 0.137 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0304 | 0.0243 | [0.0138, 0.0497] | 0.0048 | 0.182 | 0.673 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0295 | 0.0211 | [0.0069, 0.0419] | 0.0082 | 0.021 | 0.113 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.4940 | 0.3356 | [0.1050, 0.7583] | 0.1010 | 0.113 | 0.475 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.5380 | 6.7311 | [0.1338, 12.3197] | 2.6281 | 0.014 | 0.082 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5311 | -0.5792 | [-0.9335, -0.4161] | 0.0694 | 0.078 | 0.351 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1284 | 0.1482 | [0.1019, 0.1860] | 0.0236 | 0.039 | 0.198 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.6921 | 0.5851 | [0.4224, 1.3196] | 0.2083 | 0.037 | 0.187 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3491 | 0.3994 | [0.3168, 0.4727] | 0.0211 | 0.106 | 0.451 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8752 | 0.8384 | [0.7105, 0.9449] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.4870 | 2.1031 | [0.0000, 3.6940] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 7.9401 | 6.7255 | [4.7966, 9.6627] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 85.1488 | 49.5988 | [11.2467, 144.9036] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.3926 | 0.5315 | [0.3666, 0.6384] | 0.0861 | 0.850 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.2452 | 0.3962 | [0.2249, 0.4586] | 0.1035 | 0.657 | 1.000 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.0795 | 0.1694 | [0.0689, 0.2007] | 0.0487 | 0.297 | 0.888 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0481 | 0.1089 | [0.0444, 0.1275] | 0.0402 | 0.077 | 0.402 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0355 | 0.0715 | [0.0288, 0.0967] | 0.0269 | 0.164 | 0.696 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1186 | 0.0900 | [0.0739, 0.1893] | 0.0371 | 0.129 | 0.612 | pass |
| H3K56ac | gc_slope | 10 | 3 | 5.1350 | 5.4090 | [4.0914, 7.0509] | 1.4062 | 0.776 | 1.000 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6675 | -0.7538 | [-1.0882, -0.5738] | 0.1365 | 0.374 | 0.958 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1348 | 0.1598 | [0.1391, 0.1715] | 0.0258 | 0.626 | 0.997 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.2007 | 0.3954 | [0.3181, 0.4714] | 0.1372 | 0.332 | 0.927 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.6331 | 0.6038 | [0.5335, 0.6152] | 0.0427 | 0.469 | 0.986 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.7396 | 0.6801 | [0.5502, 0.7581] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 2.4198 | 1.7900 | [1.6929, 1.9551] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 6.0520 | 5.0464 | [4.5320, 7.6090] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 11.7759 | 8.4107 | [6.4794, 22.1541] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.6942 | 0.5582 | [0.4491, 0.6413] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.4033 | 0.3982 | [0.3026, 0.5472] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.2410 | 0.1986 | [0.1253, 0.3943] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.1826 | 0.1552 | [0.0989, 0.3270] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.1209 | 0.0986 | [0.0718, 0.1798] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.1342 | 0.1106 | [0.0856, 0.1787] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 11.2013 | 7.7743 | [6.5206, 17.5231] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.7479 | -0.6963 | [-0.9218, -0.6574] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.0825 | 0.1146 | [0.0836, 0.1585] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 0.3848 | 0.4499 | [0.3472, 0.5970] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.6820 | 0.6612 | [0.5760, 0.6922] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.7554 | 0.7439 | [0.6196, 0.7776] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 2.5902 | 2.3667 | [2.0120, 3.0476] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 7.0475 | 6.2416 | [4.6038, 7.9073] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 12.6488 | 10.4026 | [8.4554, 18.7016] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.7155 | 0.6671 | [0.5468, 0.7945] | 0.0573 | 0.778 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5062 | 0.4924 | [0.4851, 0.7175] | 0.0795 | 0.349 | 0.937 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.1873 | 0.3484 | [0.2398, 0.6277] | 0.1921 | 0.103 | 0.508 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1347 | 0.2308 | [0.1759, 0.4802] | 0.1494 | 0.111 | 0.548 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0524 | 0.1316 | [0.0679, 0.1849] | 0.0670 | 0.048 | 0.294 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0869 | 0.1732 | [0.0834, 0.2887] | 0.0870 | 0.127 | 0.627 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 2.1007 | 5.0350 | [-0.5366, 16.1012] | 5.2783 | 0.278 | 0.889 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6264 | -0.7499 | [-0.9600, -0.6002] | 0.1286 | 0.151 | 0.683 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1326 | 0.1605 | [0.1266, 0.1854] | 0.0181 | 0.873 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4842 | 0.7083 | [0.5579, 0.7734] | 0.2167 | 0.405 | 0.968 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5331 | 0.5505 | [0.4455, 0.6060] | 0.0429 | 0.611 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.5292 | 0.6563 | [0.4300, 0.7441] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.7262] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8421 | 1.7155 | [1.1162, 2.1270] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.6053 | 6.0195 | [4.0791, 13.4720] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 8.9405 | 21.0684 | [8.3776, 30.9336] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.5889 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.3751 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.1827 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.0852 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.0698 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.1701 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 6.1959 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.7992 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.0623 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.2386 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6587 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.6708 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 2.5562 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 5.7023 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 23.3007 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
| H3K9me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me3 | acf_25bp | 36 | 13 | 0.3970 | 0.4159 | [0.2396, 0.7311] | 0.0447 | 0.584 | 0.999 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2809 | 0.2863 | [0.1434, 0.5993] | 0.0405 | 0.515 | 0.992 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0820 | 0.1293 | [0.0657, 0.2453] | 0.0431 | 0.019 | 0.138 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0444 | 0.0754 | [0.0416, 0.1337] | 0.0328 | 0.000 | 0.005 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0210 | 0.0491 | [0.0234, 0.0781] | 0.0248 | 0.000 | 0.005 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0791 | 0.0889 | [0.0531, 0.1199] | 0.0094 | 0.181 | 0.730 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.2784 | 0.1870 | [-3.2561, 10.0203] | 2.7359 | 0.007 | 0.051 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5726 | -0.5243 | [-0.7527, -0.3373] | 0.0468 | 0.415 | 0.976 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1247 | 0.1374 | [0.1125, 0.1749] | 0.0152 | 0.320 | 0.925 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1875 | 0.1956 | [0.1637, 0.2957] | 0.0210 | 0.980 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5117 | 0.4892 | [0.3624, 0.5520] | 0.0335 | 0.239 | 0.837 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6356 | 0.6040 | [0.4192, 0.7103] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8572] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 1.9052 | 2.1167 | [1.5934, 2.8191] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 4.4731 | 4.9451 | [3.1975, 6.3735] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 7.5790 | 7.8965 | [4.5197, 13.4050] | n/a | n/a | n/a | report |
| H3T11ph | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K5ac | acf_25bp | 4 | 3 | 0.7683 | 0.5058 | [0.3756, 0.6786] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6576 | 0.4236 | [0.2159, 0.5713] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3030 | 0.1513 | [0.1060, 0.4041] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1617 | 0.1101 | [0.0609, 0.2534] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1111 | 0.0843 | [0.0418, 0.1605] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1609 | 0.1087 | [0.0807, 0.2375] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 9.6401 | 8.0655 | [5.6776, 8.1786] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6229 | -0.9012 | [-1.2076, -0.6741] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1011 | 0.1612 | [0.1450, 0.1866] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.7156 | 0.5965 | [0.5960, 1.0695] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6499 | 0.6056 | [0.4674, 0.6064] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6866 | 0.7317 | [0.5749, 0.7869] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 1.9661 | 1.8966 | [1.5850, 1.9944] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 7.8027 | 6.0158 | [4.8689, 10.3690] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 17.7431 | 10.0263 | [7.8303, 27.5141] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 5 | 0.6781 | 0.5968 | [0.5789, 0.8280] | 0.0767 | 0.525 | 0.994 | pass |
| H4K8ac | acf_100bp | 12 | 5 | 0.5260 | 0.4490 | [0.3718, 0.5171] | 0.1044 | 0.210 | 0.771 | pass |
| H4K8ac | acf_1kb | 12 | 5 | 0.2768 | 0.1955 | [0.1459, 0.2313] | 0.0633 | 0.121 | 0.549 | pass |
| H4K8ac | acf_10kb | 12 | 5 | 0.1871 | 0.1467 | [0.1042, 0.1611] | 0.0373 | 0.157 | 0.649 | pass |
| H4K8ac | acf_100kb | 12 | 5 | 0.1473 | 0.1094 | [0.0821, 0.1301] | 0.0314 | 0.148 | 0.623 | pass |
| H4K8ac | top1_share | 12 | 5 | 0.1748 | 0.1391 | [0.0773, 0.1611] | 0.0466 | 0.011 | 0.075 | fail |
| H4K8ac | gc_slope | 12 | 5 | 15.6562 | 18.3448 | [8.9693, 20.2260] | 2.1931 | 0.666 | 1.000 | pass |
| H4K8ac | map_slope | 12 | 5 | -0.5946 | -0.7092 | [-0.7574, -0.6144] | 0.0695 | 0.245 | 0.829 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 5 | 0.0762 | 0.0650 | [0.0480, 0.1776] | 0.0280 | 0.161 | 0.656 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 5 | 0.3185 | 0.2837 | [0.2612, 0.4613] | 0.0468 | 0.870 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 5 | 0.7548 | 0.7577 | [0.6893, 0.7622] | 0.0254 | 0.282 | 0.873 | pass |
| H4K8ac | zero_frac | 12 | 5 | 0.7181 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 5 | 2.2880 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 5 | 8.3121 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 5 | 19.3700 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.8081 | 0.7995 | [0.6465, 0.8672] | 0.0404 | 0.719 | 1.000 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.6216 | 0.5307 | [0.5131, 0.6409] | 0.1374 | 0.238 | 0.786 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.2572 | 0.2493 | [0.1996, 0.4546] | 0.0650 | 0.729 | 1.000 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.1695 | 0.1771 | [0.1462, 0.2963] | 0.0471 | 0.643 | 1.000 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.1230 | 0.1298 | [0.1099, 0.1815] | 0.0287 | 0.571 | 0.995 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.1067 | 0.1042 | [0.0797, 0.2461] | 0.0314 | 0.771 | 1.000 | pass |
| H4K91ac | gc_slope | 6 | 4 | 8.8040 | 13.1656 | [8.0250, 20.3475] | 3.9265 | 0.419 | 0.967 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.6269 | -0.7287 | [-1.1734, -0.6748] | 0.1774 | 0.119 | 0.543 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0982 | 0.1388 | [0.0944, 0.1589] | 0.0331 | 0.114 | 0.529 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4316 | 0.4400 | [0.2795, 0.7950] | 0.1010 | 0.814 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7175 | 0.7352 | [0.5436, 0.7501] | 0.0427 | 0.686 | 1.000 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.5573 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 2.0340 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 5.2396 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 10.9656 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1331 | 0.1222 | [0.0495, 0.2719] | 0.0413 | 0.186 | 0.760 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.0807 | 0.0693 | [0.0384, 0.1729] | 0.0217 | 0.648 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0203 | 0.0177 | [0.0134, 0.0566] | 0.0032 | 0.347 | 0.933 | pass |
| chipseq-control | acf_10kb | 36 | 35 | 0.0160 | 0.0148 | [0.0107, 0.0443] | 0.0023 | 0.487 | 0.985 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0087 | 0.0088 | [0.0048, 0.0329] | 0.0024 | 0.228 | 0.833 | pass |
| chipseq-control | top1_share | 36 | 35 | 0.1152 | 0.1027 | [0.0819, 0.1434] | 0.0095 | 0.133 | 0.633 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.3407 | 0.2936 | [-2.9082, 7.9934] | 1.3143 | 0.082 | 0.455 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6083 | -0.7288 | [-0.9996, -0.4859] | 0.0997 | 0.002 | 0.017 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1100 | 0.1002 | [0.0854, 0.1505] | 0.0125 | 0.286 | 0.897 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1355 | 0.1635 | [0.1261, 0.2691] | 0.0390 | 0.160 | 0.702 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4489 | 0.5545 | [0.4535, 0.6051] | 0.0957 | 0.000 | 0.005 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8269 | 0.7991 | [0.7384, 0.8648] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 3.6207 | 3.1617 | [2.3522, 4.8861] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 7.1908 | 6.2033 | [4.7906, 9.6368] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 10.2563 | 9.3050 | [7.0566, 13.3494] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.386 | 0.429 | 0.308 | 0.142 |
| DNase-seq | 0.192 | 0.325 | 0.206 | 0.208 |
| H2AFZ | 0.153 | 0.337 | 0.190 | 0.202 |
| H2AK5ac | 0.153 | 0.375 | 0.230 | 0.436 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.543 | 0.356 | 0.688 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.110 | 0.589 | 0.074 | 0.364 |
| H3K14ac | 0.309 | 0.193 | 0.714 | 0.245 |
| H3K18ac | 0.239 | 0.437 | 0.398 | 0.437 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.464 | 0.550 | 0.475 | 0.544 |
| H3K27me3 | 0.351 | 0.452 | 0.371 | 0.433 |
| H3K36me3 | 0.395 | 0.445 | 0.656 | 0.473 |
| H3K4ac | 0.065 | 0.525 | 0.072 | 0.400 |
| H3K4me1 | 0.490 | 0.545 | 0.812 | 0.523 |
| H3K4me3 | 0.581 | 0.695 | 0.706 | 0.627 |
| H3K56ac | 0.269 | 0.513 | 0.292 | 0.262 |
| H3K79me1 | 0.009 | 0.268 | 0.042 | 0.356 |
| H3K79me2 | 0.245 | 0.615 | 0.218 | 0.614 |
| H3K9ac | 0.111 | 0.584 | 0.105 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.289 | 0.361 | 0.175 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.091 | 0.735 | 0.148 | 0.642 |
| H4K8ac | 0.205 | 0.287 | 0.414 | 0.301 |
| H4K91ac | 0.394 | 0.548 | 0.599 | 0.405 |
| chipseq-control | 0.075 | 0.168 | 0.048 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 13 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 6 | 1.000 | nearest settings |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 18 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | nearest settings |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 5 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 5 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 3 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H2BK12ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK20ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK20ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K18ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K18ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 4 | 1.000 | exact |
| H3K4ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 5 | 1.000 | exact |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 7 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K4me3, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K56ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 4 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H4K8ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 6 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |

Effects: depth0.50 fail, depth0.25 fail, depth0.125 fail, nodedup fail, mapq0 fail, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.479 of tracks gated against real tracks at the nearest settings (38 cells; relaxed axes {'depth': 1, 'read length': 175, 'run type': 173}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 2 of 8 high-weight; 8 of 32 all
Gate: fail
