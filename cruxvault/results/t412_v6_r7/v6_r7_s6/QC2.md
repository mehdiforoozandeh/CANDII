# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r7_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r7/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 23.75 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 6 | 6 | 1 | 24.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 6 | 6 | 3 | 22.75 | pass | pass | fail | pass | fail |
| H2BK20ac | no | 4 | 4 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K18ac | no | 4 | 4 | 5 | 23.75 | pass | pass | pass | pass | pass |
| H3K23ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.75 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 23.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | fail | pass | pass | fail |
| H3K56ac | no | 10 | 10 | 3 | 22.50 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.25 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 22.50 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 25.50 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.00 | pass | not run | not run | fail | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 12 | 12 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H4K91ac | no | 6 | 6 | 3 | 24.25 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 21.75 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | effect | floor | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.8933 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.6960 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.2907 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.1145 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0740 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1231 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 4.4933 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.1614 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.1020 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.3543 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.6798 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.3937 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.4071 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.8190 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 4.8294 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 14.6268 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.6124 | 0.5982 | [0.3978, 0.7230] | 0.0434 | n/a | n/a | 0.424 | 0.972 | pass |
| DNase-seq | acf_100bp | 26 | 16 | 0.4649 | 0.4835 | [0.3307, 0.5925] | 0.0274 | n/a | n/a | 0.428 | 0.972 | pass |
| DNase-seq | acf_1kb | 26 | 16 | 0.1885 | 0.1621 | [0.1064, 0.3056] | 0.0339 | n/a | n/a | 0.050 | 0.290 | pass |
| DNase-seq | acf_10kb | 26 | 16 | 0.0998 | 0.0743 | [0.0474, 0.1806] | 0.0294 | n/a | n/a | 0.004 | 0.034 | fail |
| DNase-seq | acf_100kb | 26 | 16 | 0.0698 | 0.0480 | [0.0282, 0.1236] | 0.0213 | n/a | n/a | 0.008 | 0.055 | fail |
| DNase-seq | top1_share | 26 | 16 | 0.1367 | 0.2079 | [0.1083, 0.3238] | 0.0764 | n/a | n/a | 0.000 | 0.004 | fail |
| DNase-seq | gc_slope | 26 | 16 | 4.8074 | 3.7705 | [1.0419, 5.8894] | 0.9444 | n/a | n/a | 0.078 | 0.415 | pass |
| DNase-seq | map_slope | 26 | 16 | -0.7780 | -0.7072 | [-0.8379, -0.5621] | 0.0662 | n/a | n/a | 0.014 | 0.093 | fail |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0573 | 0.0687 | [0.0431, 0.1150] | 0.0092 | n/a | n/a | 0.262 | 0.865 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.1948 | 0.2207 | [0.1619, 0.3175] | 0.0199 | n/a | n/a | 0.780 | 1.000 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6691 | 0.6431 | [0.5778, 0.7039] | 0.0236 | n/a | n/a | 0.155 | 0.656 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.5535 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 1.7858 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 5.4876 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 16.2448 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.7235 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.4747 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2054 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0830 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0465 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1829 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 5.5432 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.7474 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1232 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.5850 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5079 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7453 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.8538 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 7.7790 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 21.2656 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7142 | 0.6356 | [0.4901, 0.7541] | 0.0940 | n/a | n/a | 0.171 | 0.786 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.5163 | 0.5338 | [0.3907, 0.5793] | 0.0247 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.2408 | 0.2966 | [0.2400, 0.4222] | 0.0849 | n/a | n/a | 0.429 | 1.000 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.1729 | 0.2236 | [0.1893, 0.3171] | 0.0678 | n/a | n/a | 0.429 | 1.000 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1238 | 0.1657 | [0.1302, 0.2137] | 0.0441 | n/a | n/a | 0.314 | 0.957 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.1060 | 0.1132 | [0.0756, 0.1914] | 0.0232 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 9.0769 | 11.3258 | [9.2090, 18.6071] | 2.5266 | n/a | n/a | 0.657 | 1.000 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6744 | -0.8048 | [-1.0858, -0.6196] | 0.1568 | n/a | n/a | 0.314 | 0.957 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1002 | 0.1112 | [0.0895, 0.1397] | 0.0152 | n/a | n/a | 0.814 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3059 | 0.3898 | [0.3646, 0.8476] | 0.1867 | n/a | n/a | 0.429 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7363 | 0.7819 | [0.6604, 0.7945] | 0.0384 | n/a | n/a | 0.771 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.6297 | 0.6646 | [0.5141, 0.7409] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5615] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.1835 | 2.3535 | [2.0248, 2.4446] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 5.8213 | 6.4507 | [4.2836, 9.3359] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 10.3043 | 11.1150 | [6.5169, 20.5805] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | acf_25bp | 6 | 4 | 0.7811 | 0.6006 | [0.5126, 0.6871] | 0.1667 | n/a | n/a | 0.133 | 0.543 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.5414 | 0.4535 | [0.3271, 0.4855] | 0.1387 | n/a | n/a | 0.219 | 0.738 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.2858 | 0.2323 | [0.1468, 0.2833] | 0.0584 | n/a | n/a | 0.495 | 0.986 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1923 | 0.1578 | [0.1092, 0.2098] | 0.0340 | n/a | n/a | 0.629 | 1.000 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1447 | 0.1062 | [0.0791, 0.1460] | 0.0341 | n/a | n/a | 0.429 | 0.976 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1403 | 0.1200 | [0.0905, 0.1656] | 0.0170 | n/a | n/a | 0.981 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 15.3887 | 16.4261 | [9.2617, 21.2239] | 4.1727 | n/a | n/a | 0.395 | 0.962 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6995 | -0.8003 | [-0.8379, -0.7299] | 0.0825 | n/a | n/a | 0.219 | 0.738 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0896 | 0.0961 | [0.0749, 0.1424] | 0.0133 | n/a | n/a | 0.748 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3621 | 0.4940 | [0.4872, 0.5508] | 0.1410 | n/a | n/a | 0.610 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7628 | 0.7474 | [0.7231, 0.7598] | 0.0555 | n/a | n/a | 0.724 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.6472 | 0.7004 | [0.6057, 0.7492] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.3275 | 2.8781 | [2.1531, 3.0545] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 7.0569 | 6.4578 | [5.2153, 7.5824] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 14.5069 | 12.1422 | [8.2559, 16.6812] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 6 | 3 | 0.7050 | 0.5661 | [0.2910, 0.6566] | 0.1371 | n/a | n/a | 0.488 | 0.952 | pass |
| H2BK15ac | acf_100bp | 6 | 3 | 0.5399 | 0.3123 | [0.1607, 0.4744] | 0.1444 | n/a | n/a | 0.321 | 0.786 | pass |
| H2BK15ac | acf_1kb | 6 | 3 | 0.3127 | 0.1599 | [0.0803, 0.3414] | 0.0748 | n/a | n/a | 0.619 | 1.000 | pass |
| H2BK15ac | acf_10kb | 6 | 3 | 0.2107 | 0.1176 | [0.0605, 0.2499] | 0.0461 | n/a | n/a | 0.643 | 1.000 | pass |
| H2BK15ac | acf_100kb | 6 | 3 | 0.1359 | 0.0859 | [0.0408, 0.1596] | 0.0253 | n/a | n/a | 0.679 | 1.000 | pass |
| H2BK15ac | top1_share | 6 | 3 | 0.1761 | 0.1535 | [0.1184, 0.1671] | 0.0162 | n/a | n/a | 0.488 | 0.952 | pass |
| H2BK15ac | gc_slope | 6 | 3 | 10.9725 | 7.1174 | [6.3421, 12.4969] | 2.1720 | n/a | n/a | 0.512 | 0.988 | pass |
| H2BK15ac | map_slope | 6 | 3 | -0.7093 | -0.9428 | [-1.0439, -0.5864] | 0.1618 | n/a | n/a | 0.286 | 0.762 | pass |
| H2BK15ac | w1_log1p_cpm_25bp | 6 | 3 | 0.0682 | 0.0739 | [0.0670, 0.0868] | 0.0115 | n/a | n/a | 0.631 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 6 | 3 | 0.3373 | 0.4845 | [0.4603, 0.6292] | 0.1650 | n/a | n/a | 0.500 | 0.976 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 6 | 3 | 0.6943 | 0.5126 | [0.5108, 0.5163] | 0.1601 | n/a | n/a | 0.012 | 0.060 | fail |
| H2BK15ac | zero_frac | 6 | 3 | 0.7720 | 0.7888 | [0.7659, 0.8135] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 6 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 6 | 3 | 2.6428 | 2.6707 | [1.8315, 2.7391] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 6 | 3 | 8.4197 | 8.0122 | [5.7453, 8.6235] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 6 | 3 | 18.1883 | 16.0245 | [11.4905, 17.2470] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | acf_25bp | 2 | 4 | 0.5461 | 0.6079 | [0.4502, 0.7432] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 4 | 0.2704 | 0.5050 | [0.2572, 0.6551] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 4 | 0.0480 | 0.2506 | [0.1019, 0.3824] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 4 | 0.0351 | 0.1766 | [0.0668, 0.2221] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 4 | 0.0193 | 0.1101 | [0.0441, 0.1700] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 4 | 0.0820 | 0.0922 | [0.0746, 0.2260] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 4 | 0.7955 | 6.6485 | [4.0530, 10.5652] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 4 | -0.6766 | -0.7407 | [-0.7947, -0.5500] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1202 | 0.1312 | [0.1278, 0.1629] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3380 | 0.4346 | [0.2647, 0.5536] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.4662 | 0.5961 | [0.5327, 0.6451] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 4 | 0.6464 | 0.6095 | [0.5124, 0.7287] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 4 | 2.1413 | 1.8978 | [1.3814, 2.7942] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 4 | 4.6525 | 4.5822 | [4.4346, 9.5262] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 4 | 6.7938 | 9.0377 | [6.8403, 26.7812] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.9133 | 0.7635 | [0.7191, 0.8127] | 0.1117 | n/a | n/a | 0.143 | 0.671 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.6857 | 0.5694 | [0.5234, 0.6114] | 0.1376 | n/a | n/a | 0.257 | 0.943 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3415 | 0.3028 | [0.2455, 0.4108] | 0.0486 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2250 | 0.2140 | [0.1684, 0.3040] | 0.0240 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.1792 | 0.1678 | [0.1314, 0.2215] | 0.0305 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1300 | 0.1301 | [0.0988, 0.1591] | 0.0061 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K14ac | gc_slope | 4 | 4 | 12.5859 | 15.9194 | [7.8578, 22.1388] | 3.3640 | n/a | n/a | 0.657 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.7477 | -0.8954 | [-1.0258, -0.7775] | 0.1805 | n/a | n/a | 0.171 | 0.729 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0700 | 0.0640 | [0.0488, 0.0907] | 0.0133 | n/a | n/a | 0.643 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3304 | 0.2203 | [0.1918, 0.3267] | 0.0929 | n/a | n/a | 0.657 | 1.000 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7931 | 0.7715 | [0.6076, 0.8013] | 0.0599 | n/a | n/a | 0.514 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.5541 | 0.6365 | [0.5604, 0.6592] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.1142 | 2.3192 | [1.9089, 2.5785] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 6.4202 | 6.5027 | [4.8974, 7.2910] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 13.5822 | 13.7173 | [9.6638, 17.2732] | n/a | n/a | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 5 | 0.8588 | 0.6180 | [0.5683, 0.7836] | 0.1612 | n/a | n/a | 0.048 | 0.262 | pass |
| H3K18ac | acf_100bp | 4 | 5 | 0.6364 | 0.4242 | [0.3349, 0.6662] | 0.1747 | n/a | n/a | 0.183 | 0.754 | pass |
| H3K18ac | acf_1kb | 4 | 5 | 0.3472 | 0.2148 | [0.1639, 0.4863] | 0.0903 | n/a | n/a | 0.492 | 0.992 | pass |
| H3K18ac | acf_10kb | 4 | 5 | 0.2162 | 0.1525 | [0.1024, 0.3062] | 0.0415 | n/a | n/a | 0.786 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 5 | 0.1620 | 0.1217 | [0.0666, 0.1899] | 0.0230 | n/a | n/a | 0.802 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 5 | 0.1362 | 0.1061 | [0.1016, 0.2368] | 0.0338 | n/a | n/a | 0.786 | 1.000 | pass |
| H3K18ac | gc_slope | 4 | 5 | 12.1292 | 11.2238 | [6.8254, 20.5749] | 2.8073 | n/a | n/a | 0.881 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 5 | -0.6792 | -0.9112 | [-0.9935, -0.7579] | 0.2313 | n/a | n/a | 0.040 | 0.238 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 5 | 0.1124 | 0.0669 | [0.0509, 0.1224] | 0.0307 | n/a | n/a | 0.214 | 0.833 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 5 | 0.4237 | 0.3727 | [0.2746, 0.9622] | 0.1534 | n/a | n/a | 0.643 | 1.000 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.7435 | 0.6913 | [0.4716, 0.7639] | 0.0696 | n/a | n/a | 0.548 | 0.992 | pass |
| H3K18ac | zero_frac | 4 | 5 | 0.5742 | 0.6842 | [0.6454, 0.7550] | n/a | n/a | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 5 | 2.3462 | 2.4393 | [2.1761, 2.6434] | n/a | n/a | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 5 | 6.5118 | 6.3695 | [4.9698, 11.0935] | n/a | n/a | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 5 | 14.4660 | 10.6694 | [9.8439, 26.3144] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.6147 | 0.5036 | [0.4974, 0.5315] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.4775 | 0.3893 | [0.3125, 0.3934] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.2080 | 0.1857 | [0.1508, 0.2614] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.1430 | 0.1416 | [0.1144, 0.1895] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1136 | 0.1160 | [0.0925, 0.1374] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1142 | 0.1246 | [0.0985, 0.1649] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 10.4389 | 15.1786 | [7.3064, 20.0849] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.6144 | -0.8379 | [-1.1220, -0.5588] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1042 | 0.0807 | [0.0793, 0.1351] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4993 | 0.3500 | [0.2565, 0.3713] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6974 | 0.6626 | [0.5337, 0.6785] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.6671 | 0.7846 | [0.6964, 0.7887] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.1634 | 2.3023 | [2.1844, 2.8252] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 6.3667 | 6.9068 | [5.8806, 8.5073] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 11.3465 | 11.5113 | [8.9361, 16.7843] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 36 | 17 | 0.3536 | 0.3379 | [0.1681, 0.6126] | 0.0325 | n/a | n/a | 0.860 | 1.000 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2434 | 0.2646 | [0.1440, 0.5765] | 0.0507 | n/a | n/a | 0.453 | 0.972 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1075 | 0.1287 | [0.0645, 0.3996] | 0.0390 | n/a | n/a | 0.396 | 0.951 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0461 | 0.0611 | [0.0326, 0.1544] | 0.0183 | n/a | n/a | 0.237 | 0.783 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0289 | 0.0420 | [0.0173, 0.0778] | 0.0088 | n/a | n/a | 0.500 | 0.983 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1740 | 0.2008 | [0.0957, 0.4971] | 0.0370 | n/a | n/a | 0.361 | 0.924 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.2421 | 5.4084 | [0.1785, 10.3541] | 1.1049 | n/a | n/a | 0.300 | 0.863 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6748 | -0.6566 | [-0.9363, -0.5443] | 0.0501 | n/a | n/a | 0.411 | 0.958 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1096 | 0.1170 | [0.0933, 0.1635] | 0.0074 | n/a | n/a | 0.843 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3086 | 0.3999 | [0.2907, 1.0846] | 0.0801 | n/a | n/a | 0.565 | 0.995 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4711 | 0.4525 | [0.3706, 0.5207] | 0.0273 | n/a | n/a | 0.050 | 0.269 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.8228 | 0.7770 | [0.6849, 0.8881] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.9122 | 2.1716 | [1.3573, 3.4333] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 8.4466 | 7.1892 | [5.0962, 12.7265] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 18.2920 | 23.1360 | [10.0611, 70.2039] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4315 | 0.3181 | [0.2139, 0.6109] | 0.0896 | n/a | n/a | 0.202 | 0.714 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3467 | 0.2271 | [0.1296, 0.5399] | 0.0826 | n/a | n/a | 0.183 | 0.673 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1432 | 0.1242 | [0.0513, 0.3734] | 0.0333 | n/a | n/a | 0.685 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1042 | 0.0824 | [0.0361, 0.2830] | 0.0257 | n/a | n/a | 0.603 | 0.995 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0684 | 0.0510 | [0.0194, 0.1774] | 0.0173 | n/a | n/a | 0.581 | 0.993 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0984 | 0.1137 | [0.0780, 0.1990] | 0.0148 | n/a | n/a | 0.448 | 0.963 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.3077 | 7.6169 | [1.0550, 12.1197] | 1.4088 | n/a | n/a | 0.373 | 0.923 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6485 | -0.7334 | [-1.0401, -0.5804] | 0.0799 | n/a | n/a | 0.087 | 0.399 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1175 | 0.0773 | [0.0594, 0.1852] | 0.0225 | n/a | n/a | 0.124 | 0.520 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1752 | 0.1626 | [0.1302, 0.8530] | 0.0557 | n/a | n/a | 0.886 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6010 | 0.5589 | [0.4888, 0.6521] | 0.0258 | n/a | n/a | 0.237 | 0.768 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6881 | 0.7571 | [0.6030, 0.8002] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.1796 | 2.2152 | [1.7552, 3.0166] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.9772 | 6.4506 | [4.3294, 8.7930] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 9.8544 | 11.7912 | [6.6129, 24.7592] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.5843 | 0.4927 | [0.2435, 0.6670] | 0.1043 | n/a | n/a | 0.070 | 0.345 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.4837 | 0.3464 | [0.1937, 0.5912] | 0.1126 | n/a | n/a | 0.075 | 0.364 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2913 | 0.2173 | [0.0896, 0.4774] | 0.0870 | n/a | n/a | 0.125 | 0.535 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.2205 | 0.1623 | [0.0686, 0.3679] | 0.0569 | n/a | n/a | 0.192 | 0.706 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.1154 | 0.0872 | [0.0351, 0.1719] | 0.0376 | n/a | n/a | 0.051 | 0.269 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1359 | 0.1247 | [0.0718, 0.2049] | 0.0132 | n/a | n/a | 0.564 | 0.995 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.5775 | 6.8900 | [-0.6275, 10.5850] | 1.9921 | n/a | n/a | 0.017 | 0.101 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6562 | -0.7544 | [-0.9455, -0.5871] | 0.0980 | n/a | n/a | 0.009 | 0.059 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0971 | 0.0930 | [0.0748, 0.1933] | 0.0072 | n/a | n/a | 0.913 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2981 | 0.3509 | [0.2440, 0.7378] | 0.1522 | n/a | n/a | 0.128 | 0.542 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.6069 | 0.5879 | [0.4586, 0.6381] | 0.0225 | n/a | n/a | 0.548 | 0.990 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7149 | 0.7189 | [0.5501, 0.7980] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.0998 | 2.0162 | [1.5247, 2.7636] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.1971 | 6.6484 | [4.3698, 11.2906] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 13.1114 | 12.0659 | [6.2561, 19.7873] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.6047 | 0.6229 | [0.4688, 0.7250] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.2526 | 0.4616 | [0.3592, 0.5847] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.1147 | 0.2336 | [0.1510, 0.4282] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.0815 | 0.1777 | [0.1133, 0.2774] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.0567 | 0.1203 | [0.0854, 0.1732] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.0976 | 0.1169 | [0.0679, 0.2308] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 5.9665 | 10.6955 | [8.2685, 17.1450] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.7089 | -0.7508 | [-1.1851, -0.6441] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.1196 | 0.1376 | [0.1105, 0.1670] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.3214 | 0.4265 | [0.3712, 0.8624] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6497 | 0.7546 | [0.5706, 0.7698] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.6680 | 0.6851 | [0.4848, 0.7685] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5406] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 2.0565 | 2.2807 | [1.5326, 2.7861] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 5.6002 | 6.7524 | [4.1560, 10.4207] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 9.1438 | 12.1543 | [6.2339, 25.6307] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.6177 | 0.5221 | [0.2062, 0.7075] | 0.1106 | n/a | n/a | 0.097 | 0.411 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.5116 | 0.3745 | [0.1705, 0.6544] | 0.1111 | n/a | n/a | 0.096 | 0.406 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3066 | 0.2144 | [0.0814, 0.4510] | 0.0970 | n/a | n/a | 0.076 | 0.338 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1736 | 0.1102 | [0.0507, 0.2483] | 0.0491 | n/a | n/a | 0.065 | 0.299 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0997 | 0.0687 | [0.0215, 0.1667] | 0.0290 | n/a | n/a | 0.090 | 0.386 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1736 | 0.1524 | [0.0650, 0.3228] | 0.0317 | n/a | n/a | 0.389 | 0.932 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.1705 | 4.9159 | [-1.0937, 12.5227] | 1.4909 | n/a | n/a | 0.276 | 0.814 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6703 | -0.7655 | [-1.0206, -0.5195] | 0.1030 | n/a | n/a | 0.005 | 0.032 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.1084 | 0.0984 | [0.0752, 0.2205] | 0.0176 | n/a | n/a | 0.248 | 0.770 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5129 | 0.4502 | [0.3754, 0.8002] | 0.1573 | n/a | n/a | 0.246 | 0.767 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4396 | 0.4577 | [0.4124, 0.5182] | 0.0257 | n/a | n/a | 0.152 | 0.580 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7228 | 0.7435 | [0.5474, 0.7999] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 1.8498 | 2.1022 | [1.2859, 2.6617] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.0058 | 8.4090 | [3.3797, 13.7925] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 20.7383 | 14.9863 | [5.6329, 36.4028] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.4947 | 0.3503 | [0.1576, 0.6216] | 0.1282 | n/a | n/a | 0.024 | 0.123 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4248 | 0.2742 | [0.1172, 0.5551] | 0.1086 | n/a | n/a | 0.045 | 0.221 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2460 | 0.1377 | [0.0305, 0.3204] | 0.0768 | n/a | n/a | 0.031 | 0.159 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0265 | 0.0212 | [0.0120, 0.0448] | 0.0047 | n/a | n/a | 0.132 | 0.532 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0258 | 0.0187 | [0.0056, 0.0374] | 0.0079 | n/a | n/a | 0.018 | 0.100 | fail |
| H3K4me3 | top1_share | 36 | 23 | 0.5293 | 0.3364 | [0.1073, 0.7617] | 0.0957 | n/a | n/a | 0.138 | 0.549 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.8198 | 6.7197 | [0.1475, 12.3057] | 2.5646 | n/a | n/a | 0.014 | 0.081 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5400 | -0.6131 | [-0.8002, -0.4020] | 0.0429 | n/a | n/a | 0.302 | 0.858 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1204 | 0.1392 | [0.0956, 0.1789] | 0.0243 | n/a | n/a | 0.024 | 0.124 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.7429 | 0.6033 | [0.4313, 1.3391] | 0.1901 | n/a | n/a | 0.038 | 0.191 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3337 | 0.3794 | [0.3015, 0.4519] | 0.0179 | n/a | n/a | 0.150 | 0.580 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8942 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.1898 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 8.0328 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 90.1905 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.3230 | 0.4201 | [0.2789, 0.5134] | 0.0834 | n/a | n/a | 0.780 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.1526 | 0.3279 | [0.1757, 0.3636] | 0.1038 | n/a | n/a | 0.444 | 0.979 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.0485 | 0.1336 | [0.0514, 0.1678] | 0.0455 | n/a | n/a | 0.297 | 0.892 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0321 | 0.0874 | [0.0338, 0.0995] | 0.0307 | n/a | n/a | 0.150 | 0.671 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0225 | 0.0570 | [0.0231, 0.0744] | 0.0210 | n/a | n/a | 0.213 | 0.808 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1321 | 0.1066 | [0.0833, 0.1984] | 0.0366 | n/a | n/a | 0.126 | 0.601 | pass |
| H3K56ac | gc_slope | 10 | 3 | 4.3977 | 5.4177 | [4.1212, 7.0244] | 1.4570 | n/a | n/a | 0.794 | 1.000 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6517 | -0.7217 | [-1.1658, -0.5722] | 0.1702 | n/a | n/a | 0.287 | 0.892 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1235 | 0.1596 | [0.1398, 0.1855] | 0.0360 | n/a | n/a | 0.395 | 0.969 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.2323 | 0.3889 | [0.3160, 0.4771] | 0.1533 | n/a | n/a | 0.269 | 0.878 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.5940 | 0.5818 | [0.5126, 0.5948] | 0.0386 | n/a | n/a | 0.829 | 1.000 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.7971 | 0.7549 | [0.6362, 0.8136] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 3.0410 | 2.5307 | [2.3893, 2.7694] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 7.3134 | 5.0614 | [4.7787, 8.0550] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 11.7709 | 9.4945 | [7.7823, 23.5962] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.7962 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.5695 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.3345 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2560 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1735 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1106 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 10.6957 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7200 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1050 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.3631 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7386 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.6108 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.2253 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.0693 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 11.0259 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6238 | 0.7762 | [0.6581, 0.8658] | 0.1244 | n/a | n/a | 0.246 | 0.786 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.4728 | 0.5994 | [0.5732, 0.7781] | 0.1668 | n/a | n/a | 0.103 | 0.444 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2290 | 0.4111 | [0.2866, 0.6739] | 0.2277 | n/a | n/a | 0.071 | 0.365 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1669 | 0.2739 | [0.2083, 0.5179] | 0.1736 | n/a | n/a | 0.063 | 0.333 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0615 | 0.1544 | [0.0824, 0.2044] | 0.0787 | n/a | n/a | 0.024 | 0.175 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0813 | 0.1719 | [0.0792, 0.2851] | 0.0921 | n/a | n/a | 0.119 | 0.508 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.9293 | 5.0446 | [-0.5304, 16.1430] | 5.5203 | n/a | n/a | 0.198 | 0.714 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6904 | -0.7696 | [-0.9366, -0.6012] | 0.0851 | n/a | n/a | 0.556 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1413 | 0.1666 | [0.1336, 0.1798] | 0.0133 | n/a | n/a | 0.944 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5680 | 0.7034 | [0.5556, 0.7651] | 0.1210 | n/a | n/a | 0.841 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5895 | 0.5640 | [0.4526, 0.6155] | 0.0436 | n/a | n/a | 0.595 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.4287 | 0.5923 | [0.3317, 0.6854] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.6052 | 0.0000 | [0.0000, 0.5141] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8157 | 1.7572 | [1.4725, 2.2225] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 3.9590 | 5.8606 | [3.8956, 13.5907] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 8.5891 | 20.7784 | [7.9461, 30.2452] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.6606 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.4564 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.2386 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.1100 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.0908 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.2128 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 8.0622 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.7237 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.0771 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.3279 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6454 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.6935 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 2.4972 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 6.8040 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 30.5820 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | acf_25bp | 36 | 13 | 0.4033 | 0.4159 | [0.2396, 0.7311] | 0.0424 | n/a | n/a | 0.735 | 1.000 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2920 | 0.2863 | [0.1434, 0.5993] | 0.0362 | n/a | n/a | 0.657 | 0.999 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0868 | 0.1293 | [0.0657, 0.2453] | 0.0368 | n/a | n/a | 0.054 | 0.327 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0477 | 0.0754 | [0.0416, 0.1337] | 0.0307 | n/a | n/a | 0.001 | 0.008 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0218 | 0.0491 | [0.0234, 0.0781] | 0.0235 | n/a | n/a | 0.000 | 0.004 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0798 | 0.0889 | [0.0531, 0.1199] | 0.0083 | n/a | n/a | 0.294 | 0.910 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.3487 | 0.1870 | [-3.2561, 10.0203] | 2.7601 | n/a | n/a | 0.005 | 0.041 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5642 | -0.5243 | [-0.7527, -0.3373] | 0.0376 | n/a | n/a | 0.533 | 0.996 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1253 | 0.1374 | [0.1125, 0.1749] | 0.0147 | n/a | n/a | 0.305 | 0.921 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1904 | 0.1956 | [0.1637, 0.2957] | 0.0166 | n/a | n/a | 0.974 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5047 | 0.4892 | [0.3624, 0.5520] | 0.0301 | n/a | n/a | 0.436 | 0.987 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6336 | 0.6040 | [0.4192, 0.7103] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8572] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 1.9922 | 2.1167 | [1.5934, 2.8191] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 4.4918 | 4.9451 | [3.1975, 6.3735] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 7.5755 | 7.8965 | [4.5197, 13.4050] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | acf_25bp | 4 | 3 | 0.8657 | 0.6818 | [0.5391, 0.7985] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6594 | 0.5703 | [0.3057, 0.6705] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3073 | 0.2042 | [0.1502, 0.4765] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1687 | 0.1503 | [0.0900, 0.3076] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1134 | 0.1158 | [0.0604, 0.1973] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1497 | 0.0952 | [0.0708, 0.2292] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 9.2907 | 8.0607 | [5.6701, 8.2066] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7394 | -0.8749 | [-1.2002, -0.6490] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1048 | 0.1764 | [0.1425, 0.1781] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5639 | 0.5982 | [0.5923, 1.0614] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6825 | 0.6271 | [0.4840, 0.6272] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6028 | 0.6161 | [0.4469, 0.7153] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5074] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.0035 | 1.8474 | [1.7069, 2.3349] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.9473 | 4.7780 | [4.0295, 9.6224] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 16.5412 | 9.5561 | [6.5369, 26.7268] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 4 | 0.7784 | 0.6450 | [0.6356, 0.7505] | 0.1161 | n/a | n/a | 0.138 | 0.628 | pass |
| H4K8ac | acf_100bp | 12 | 4 | 0.5708 | 0.4647 | [0.4077, 0.5568] | 0.1120 | n/a | n/a | 0.251 | 0.856 | pass |
| H4K8ac | acf_1kb | 12 | 4 | 0.2702 | 0.2121 | [0.1580, 0.2452] | 0.0592 | n/a | n/a | 0.208 | 0.788 | pass |
| H4K8ac | acf_10kb | 12 | 4 | 0.1822 | 0.1565 | [0.1143, 0.1633] | 0.0342 | n/a | n/a | 0.269 | 0.876 | pass |
| H4K8ac | acf_100kb | 12 | 4 | 0.1480 | 0.1179 | [0.0893, 0.1251] | 0.0311 | n/a | n/a | 0.207 | 0.787 | pass |
| H4K8ac | top1_share | 12 | 4 | 0.1666 | 0.1145 | [0.0725, 0.1568] | 0.0507 | n/a | n/a | 0.024 | 0.151 | pass |
| H4K8ac | gc_slope | 12 | 4 | 13.6184 | 18.9173 | [8.9152, 20.3868] | 3.7997 | n/a | n/a | 0.318 | 0.925 | pass |
| H4K8ac | map_slope | 12 | 4 | -0.5632 | -0.6656 | [-0.7427, -0.6037] | 0.0633 | n/a | n/a | 0.262 | 0.870 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 4 | 0.0770 | 0.0892 | [0.0592, 0.1757] | 0.0285 | n/a | n/a | 0.250 | 0.856 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 4 | 0.2505 | 0.2339 | [0.1724, 0.3920] | 0.0701 | n/a | n/a | 0.785 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 4 | 0.7548 | 0.7712 | [0.7636, 0.7729] | 0.0247 | n/a | n/a | 0.271 | 0.881 | pass |
| H4K8ac | zero_frac | 12 | 4 | 0.6886 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 4 | 2.3221 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 4 | 7.7953 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 4 | 17.9413 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 3 | 0.7797 | 0.8084 | [0.6974, 0.9033] | 0.0541 | n/a | n/a | 0.869 | 1.000 | pass |
| H4K91ac | acf_100bp | 6 | 3 | 0.6064 | 0.5572 | [0.5568, 0.6745] | 0.1252 | n/a | n/a | 0.560 | 0.988 | pass |
| H4K91ac | acf_1kb | 6 | 3 | 0.2606 | 0.2786 | [0.2607, 0.4876] | 0.0896 | n/a | n/a | 0.607 | 1.000 | pass |
| H4K91ac | acf_10kb | 6 | 3 | 0.1763 | 0.2051 | [0.1812, 0.3188] | 0.0678 | n/a | n/a | 0.381 | 0.869 | pass |
| H4K91ac | acf_100kb | 6 | 3 | 0.1252 | 0.1571 | [0.1238, 0.1954] | 0.0396 | n/a | n/a | 0.440 | 0.929 | pass |
| H4K91ac | top1_share | 6 | 3 | 0.0999 | 0.1251 | [0.0820, 0.2510] | 0.0382 | n/a | n/a | 0.560 | 0.988 | pass |
| H4K91ac | gc_slope | 6 | 3 | 8.6167 | 9.5658 | [7.9217, 19.9642] | 2.6759 | n/a | n/a | 0.750 | 1.000 | pass |
| H4K91ac | map_slope | 6 | 3 | -0.6313 | -0.7095 | [-1.2321, -0.6758] | 0.2307 | n/a | n/a | 0.119 | 0.500 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 3 | 0.1089 | 0.1475 | [0.1240, 0.1725] | 0.0457 | n/a | n/a | 0.107 | 0.464 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 3 | 0.4271 | 0.7452 | [0.5582, 0.8341] | 0.2674 | n/a | n/a | 0.333 | 0.833 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 3 | 0.7140 | 0.6256 | [0.5430, 0.6454] | 0.1025 | n/a | n/a | 0.083 | 0.405 | pass |
| H4K91ac | zero_frac | 6 | 3 | 0.5280 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 3 | 1.9301 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 3 | 5.1225 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 3 | 10.2210 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1351 | 0.1222 | [0.0495, 0.2719] | 0.0416 | n/a | n/a | 0.178 | 0.740 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.0807 | 0.0693 | [0.0384, 0.1729] | 0.0222 | n/a | n/a | 0.595 | 0.997 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0201 | 0.0177 | [0.0134, 0.0566] | 0.0035 | n/a | n/a | 0.285 | 0.886 | pass |
| chipseq-control | acf_10kb | 36 | 35 | 0.0167 | 0.0148 | [0.0107, 0.0443] | 0.0025 | n/a | n/a | 0.370 | 0.942 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0091 | 0.0088 | [0.0048, 0.0329] | 0.0024 | n/a | n/a | 0.243 | 0.849 | pass |
| chipseq-control | top1_share | 36 | 35 | 0.1147 | 0.1027 | [0.0819, 0.1434] | 0.0094 | n/a | n/a | 0.133 | 0.636 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.3832 | 0.2936 | [-2.9082, 7.9934] | 1.3161 | n/a | n/a | 0.084 | 0.466 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6333 | -0.7288 | [-0.9996, -0.4859] | 0.0889 | n/a | n/a | 0.006 | 0.048 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1097 | 0.1002 | [0.0854, 0.1505] | 0.0125 | n/a | n/a | 0.285 | 0.886 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1344 | 0.1635 | [0.1261, 0.2691] | 0.0397 | n/a | n/a | 0.141 | 0.654 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4459 | 0.5545 | [0.4535, 0.6051] | 0.0954 | n/a | n/a | 0.000 | 0.005 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8267 | 0.7991 | [0.7384, 0.8648] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 3.6199 | 3.1617 | [2.3522, 4.8861] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 7.1984 | 6.2033 | [4.7906, 9.6368] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 10.4836 | 9.3050 | [7.0566, 13.3494] | n/a | n/a | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.285 | 0.429 | 0.219 | 0.142 |
| DNase-seq | 0.174 | 0.325 | 0.157 | 0.208 |
| H2AFZ | 0.005 | 0.337 | 0.009 | 0.202 |
| H2AK5ac | 0.243 | 0.376 | 0.496 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.492 | 0.355 | 0.600 | 0.407 |
| H2BK15ac | 0.303 | 0.603 | 0.585 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.253 | 0.503 | 0.147 | 0.331 |
| H3K14ac | 0.272 | 0.193 | 0.626 | 0.245 |
| H3K18ac | 0.324 | 0.419 | 0.535 | 0.468 |
| H3K23ac | 0.537 | 0.241 | 0.790 | 0.139 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.456 | 0.550 | 0.487 | 0.542 |
| H3K27me3 | 0.364 | 0.450 | 0.388 | 0.433 |
| H3K36me3 | 0.374 | 0.445 | 0.613 | 0.473 |
| H3K4ac | 0.109 | 0.525 | 0.087 | 0.400 |
| H3K4me1 | 0.440 | 0.545 | 0.693 | 0.523 |
| H3K4me3 | 0.617 | 0.695 | 0.701 | 0.627 |
| H3K56ac | 0.291 | 0.509 | 0.314 | 0.258 |
| H3K79me1 | 0.043 | 0.281 | 0.058 | 0.403 |
| H3K79me2 | 0.246 | 0.615 | 0.152 | 0.611 |
| H3K9ac | 0.048 | 0.584 | 0.032 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.294 | 0.361 | 0.185 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.228 | 0.734 | 0.349 | 0.643 |
| H4K8ac | 0.205 | 0.302 | 0.440 | 0.263 |
| H4K91ac | 0.411 | 0.564 | 0.631 | 0.467 |
| chipseq-control | 0.078 | 0.168 | 0.049 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | nearest settings |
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
Nearest settings (D27): 0.482 of tracks gated against real tracks at the nearest settings (39 cells; relaxed axes {'depth': 2, 'read length': 175, 'run type': 173}).

Ungated share: 0.000 (41 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated, floor calibrated)
Assays passing: 2 of 8 high-weight; 10 of 32 all; high-weight failing 6 (bar <=2 of 8 + floor)
Gate: fail
