# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r3/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r3/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.25 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.25 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.50 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 22.50 | pass | pass | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.75 | pass | pass | fail | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 22.50 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.50 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.7750 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.5793 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.2416 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.0899 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0551 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1051 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 4.0466 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.2493 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.0819 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.1372 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.7421 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.3175 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.4368 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7372 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 4.1561 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 12.9061 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.7102 | 0.5982 | [0.3978, 0.7230] | 0.1256 | 0.033 | 0.137 | pass |
| DNase-seq | acf_100bp | 20 | 16 | 0.5420 | 0.4835 | [0.3307, 0.5925] | 0.1267 | 0.036 | 0.150 | pass |
| DNase-seq | acf_1kb | 20 | 16 | 0.2452 | 0.1621 | [0.1064, 0.3056] | 0.0719 | 0.043 | 0.174 | pass |
| DNase-seq | acf_10kb | 20 | 16 | 0.1200 | 0.0743 | [0.0474, 0.1806] | 0.0240 | 0.177 | 0.566 | pass |
| DNase-seq | acf_100kb | 20 | 16 | 0.0901 | 0.0480 | [0.0282, 0.1236] | 0.0221 | 0.090 | 0.332 | pass |
| DNase-seq | top1_share | 20 | 16 | 0.1679 | 0.2079 | [0.1083, 0.3238] | 0.0307 | 0.418 | 0.903 | pass |
| DNase-seq | gc_slope | 20 | 16 | 6.4207 | 3.7705 | [1.0419, 5.8894] | 2.5393 | 0.008 | 0.038 | fail |
| DNase-seq | map_slope | 20 | 16 | -0.7084 | -0.7072 | [-0.8379, -0.5621] | 0.0393 | 0.489 | 0.938 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0835 | 0.0687 | [0.0431, 0.1150] | 0.0296 | 0.029 | 0.123 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.3454 | 0.2207 | [0.1619, 0.3175] | 0.3795 | 0.002 | 0.014 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.6314 | 0.6431 | [0.5778, 0.7039] | 0.0473 | 0.045 | 0.186 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.5858 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.7283 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 6.3568 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 20.4535 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.6336 | 0.5117 | [0.4304, 0.7240] | 0.1132 | 0.307 | 0.959 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.4433 | 0.4488 | [0.2825, 0.5278] | 0.0749 | 0.998 | 1.000 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1656 | 0.2072 | [0.0919, 0.2960] | 0.0344 | 0.753 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0673 | 0.1075 | [0.0573, 0.1902] | 0.0460 | 0.139 | 0.716 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0400 | 0.0638 | [0.0352, 0.1320] | 0.0385 | 0.061 | 0.407 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.1551 | 0.1402 | [0.0961, 0.1810] | 0.0251 | 0.775 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 5 | 4.0069 | 3.1351 | [0.6076, 16.6364] | 3.1684 | 0.535 | 1.000 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.7071 | -0.8775 | [-0.9340, -0.6497] | 0.0992 | 0.160 | 0.781 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.1155 | 0.1046 | [0.0836, 0.1566] | 0.0125 | 0.948 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.3720 | 0.2923 | [0.2396, 0.5900] | 0.0878 | 0.630 | 1.000 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.5488 | 0.5715 | [0.3696, 0.5911] | 0.0569 | 0.139 | 0.716 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.6973 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.2491 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 6.9611 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 17.3502 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7364 | 0.7325 | [0.5844, 0.8377] | 0.0750 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.3769 | 0.6156 | [0.4629, 0.6447] | 0.2217 | 0.200 | 0.743 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.1016 | 0.3412 | [0.2866, 0.4697] | 0.1802 | 0.143 | 0.571 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.0776 | 0.2570 | [0.2263, 0.3567] | 0.1415 | 0.143 | 0.571 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.0479 | 0.1921 | [0.1574, 0.2428] | 0.1072 | 0.143 | 0.571 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0676 | 0.1065 | [0.0695, 0.1863] | 0.0474 | 0.114 | 0.471 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 2.6836 | 11.3218 | [9.2067, 18.7092] | 9.0515 | 0.029 | 0.214 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6909 | -0.8589 | [-1.1189, -0.6237] | 0.1900 | 0.314 | 0.857 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1237 | 0.1166 | [0.0924, 0.1302] | 0.0088 | 1.000 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4999 | 0.3855 | [0.3664, 0.8488] | 0.1738 | 0.657 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6329 | 0.7961 | [0.6689, 0.8096] | 0.1300 | 0.200 | 0.743 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.4622 | 0.5976 | [0.4360, 0.6920] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.5349 | 0.0000 | [0.0000, 0.3969] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 1.9183 | 2.1377 | [1.7493, 2.5620] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 3.9531 | 5.7996 | [4.3485, 9.0437] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 6.3720 | 10.3349 | [6.0569, 20.1707] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.8154 | 0.5479 | [0.4544, 0.6361] | 0.2088 | 0.067 | 0.300 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.5915 | 0.4156 | [0.2901, 0.4492] | 0.1853 | 0.062 | 0.290 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.2742 | 0.2130 | [0.1314, 0.2642] | 0.0783 | 0.205 | 0.638 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1841 | 0.1446 | [0.0959, 0.1947] | 0.0426 | 0.357 | 0.824 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1359 | 0.0960 | [0.0700, 0.1351] | 0.0364 | 0.229 | 0.676 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1525 | 0.1244 | [0.0951, 0.1692] | 0.0211 | 0.367 | 0.838 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 17.0025 | 16.4155 | [9.2935, 21.3340] | 3.0380 | 0.405 | 0.871 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6771 | -0.7943 | [-0.9004, -0.7502] | 0.1233 | 0.110 | 0.433 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0809 | 0.0866 | [0.0682, 0.1393] | 0.0206 | 0.110 | 0.433 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3543 | 0.4985 | [0.4927, 0.5521] | 0.1254 | 0.467 | 0.924 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7614 | 0.7391 | [0.7161, 0.7500] | 0.0211 | 0.500 | 0.948 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.6994 | 0.7318 | [0.6454, 0.7737] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.3814 | 1.7895 | [1.6837, 2.3369] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 7.5631 | 6.8096 | [4.9159, 9.0087] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 15.7471 | 11.9064 | [8.5370, 17.7667] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.8634 | 0.8067 | [0.7753, 0.8604] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.6261 | 0.6022 | [0.5640, 0.6451] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3355 | 0.3204 | [0.2653, 0.4358] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2239 | 0.2265 | [0.1818, 0.3232] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1760 | 0.1780 | [0.1419, 0.2353] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.1656 | 0.1278 | [0.0960, 0.1565] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 15.3124 | 15.9184 | [7.8657, 22.1314] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.8069 | -0.8449 | [-0.9640, -0.7823] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0517 | 0.0604 | [0.0474, 0.0922] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3203 | 0.2176 | [0.1881, 0.3262] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7982 | 0.7757 | [0.6109, 0.8051] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6084 | 0.6087 | [0.5231, 0.6293] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.2267 | 2.0856 | [1.9381, 2.3049] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 7.4815 | 6.5257 | [4.8701, 7.5730] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 19.1918 | 13.2384 | [9.4597, 16.7988] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.6325 | 0.6589 | [0.6518, 0.7144] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.3613 | 0.5016 | [0.4206, 0.5229] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.1329 | 0.2471 | [0.2038, 0.3402] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.0999 | 0.1865 | [0.1557, 0.2540] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.0774 | 0.1542 | [0.1263, 0.1872] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.0922 | 0.1081 | [0.0854, 0.1523] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 6.6775 | 15.2051 | [7.3089, 20.0881] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.7164 | -0.8830 | [-1.1866, -0.5898] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1081 | 0.0745 | [0.0744, 0.1208] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4323 | 0.3383 | [0.2495, 0.3629] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6738 | 0.6831 | [0.5502, 0.6993] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6197 | 0.7028 | [0.5945, 0.7057] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.4066 | 2.5785 | [2.5721, 2.7187] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 4.9744 | 6.8356 | [5.3120, 7.6456] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 8.2906 | 9.5698 | [7.8997, 16.0414] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4577 | 0.4600 | [0.2469, 0.7027] | 0.0678 | 0.362 | 0.914 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3232 | 0.3906 | [0.2131, 0.6558] | 0.0491 | 0.750 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1621 | 0.1694 | [0.0974, 0.4617] | 0.0447 | 0.571 | 0.993 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0707 | 0.0896 | [0.0495, 0.1840] | 0.0141 | 0.663 | 0.999 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0527 | 0.0648 | [0.0266, 0.0954] | 0.0097 | 0.588 | 0.995 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1660 | 0.1840 | [0.0841, 0.4890] | 0.0344 | 0.577 | 0.994 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.2439 | 5.4186 | [0.1592, 10.3604] | 1.4499 | 0.169 | 0.626 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6433 | -0.6843 | [-0.9439, -0.5379] | 0.0479 | 0.307 | 0.870 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1239 | 0.1409 | [0.1069, 0.1843] | 0.0123 | 0.331 | 0.890 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3386 | 0.4111 | [0.2911, 1.0576] | 0.1170 | 0.410 | 0.944 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5301 | 0.4945 | [0.3955, 0.5562] | 0.0384 | 0.048 | 0.246 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7257 | 0.6758 | [0.5432, 0.8354] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 1.9332 | 2.0164 | [1.2941, 2.4056] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.7649 | 6.8699 | [4.0363, 11.2070] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 20.4301 | 23.2421 | [8.4692, 70.2639] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.3739 | 0.2411 | [0.1592, 0.5266] | 0.1050 | 0.084 | 0.400 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.2737 | 0.1724 | [0.0943, 0.4658] | 0.0716 | 0.279 | 0.831 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1165 | 0.0950 | [0.0366, 0.3220] | 0.0192 | 0.992 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0848 | 0.0644 | [0.0253, 0.2392] | 0.0173 | 0.907 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0595 | 0.0387 | [0.0138, 0.1503] | 0.0111 | 0.908 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1272 | 0.1306 | [0.0905, 0.2085] | 0.0117 | 0.800 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.7077 | 7.6518 | [1.0515, 12.1324] | 1.0462 | 0.832 | 1.000 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6745 | -0.7158 | [-1.0972, -0.5679] | 0.1009 | 0.055 | 0.285 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0992 | 0.0648 | [0.0455, 0.1799] | 0.0247 | 0.134 | 0.553 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2197 | 0.1609 | [0.1408, 0.8521] | 0.0734 | 0.596 | 0.995 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5618 | 0.5340 | [0.4566, 0.6105] | 0.0323 | 0.256 | 0.797 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7736 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.5625 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.2986 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 12.6287 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4195 | 0.3234 | [0.1384, 0.5028] | 0.1565 | 0.020 | 0.108 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3238 | 0.2357 | [0.1090, 0.4474] | 0.1472 | 0.042 | 0.202 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1896 | 0.1404 | [0.0518, 0.3638] | 0.1132 | 0.089 | 0.383 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1411 | 0.1077 | [0.0384, 0.2794] | 0.0769 | 0.114 | 0.462 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0820 | 0.0569 | [0.0183, 0.1237] | 0.0417 | 0.061 | 0.277 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1529 | 0.1636 | [0.0963, 0.2287] | 0.0152 | 0.552 | 0.991 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 7.1149 | 6.8375 | [-0.6105, 10.5749] | 1.3475 | 0.352 | 0.896 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6379 | -0.7460 | [-0.9338, -0.5696] | 0.1178 | 0.000 | 0.003 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0927 | 0.0797 | [0.0590, 0.1726] | 0.0104 | 0.532 | 0.990 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.4447 | 0.3363 | [0.2740, 0.7327] | 0.2110 | 0.052 | 0.242 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5368 | 0.5153 | [0.4063, 0.5652] | 0.0180 | 0.899 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.8018 | 0.8333 | [0.7301, 0.8821] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.5508 | 3.2141 | [2.1795, 4.8753] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.3536 | 8.1429 | [4.3590, 12.2247] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 15.7735 | 16.1006 | [8.7181, 22.5947] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.3629 | 0.4713 | [0.3208, 0.5908] | 0.1110 | 0.708 | 0.998 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.2372 | 0.3516 | [0.2458, 0.4805] | 0.1309 | 0.340 | 0.861 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.1041 | 0.1660 | [0.1025, 0.3527] | 0.0839 | 0.325 | 0.855 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.0694 | 0.1246 | [0.0768, 0.2219] | 0.0590 | 0.184 | 0.667 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.0510 | 0.0880 | [0.0594, 0.1332] | 0.0361 | 0.242 | 0.771 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.1107 | 0.1299 | [0.0798, 0.2425] | 0.0367 | 0.569 | 0.981 | pass |
| H3K4ac | gc_slope | 6 | 5 | 5.0531 | 10.6355 | [8.2675, 17.1672] | 5.3175 | 0.108 | 0.517 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.7398 | -0.7336 | [-1.0982, -0.6620] | 0.1048 | 0.877 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.0935 | 0.1344 | [0.0938, 0.1864] | 0.0357 | 0.641 | 0.991 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.5158 | 0.4332 | [0.3824, 0.8794] | 0.1373 | 0.710 | 0.998 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6235 | 0.7290 | [0.5501, 0.7384] | 0.0786 | 0.071 | 0.379 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.7597 | 0.7760 | [0.6176, 0.8312] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 2.4669 | 2.2737 | [1.9873, 2.3622] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 5.9970 | 6.8210 | [4.7859, 10.8675] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 10.8201 | 13.6419 | [6.9872, 27.8782] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5582 | 0.4807 | [0.1777, 0.6709] | 0.0870 | 0.309 | 0.874 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4093 | 0.3455 | [0.1470, 0.6242] | 0.0715 | 0.522 | 0.983 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.1863 | 0.1974 | [0.0695, 0.4307] | 0.0597 | 0.410 | 0.948 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1092 | 0.1009 | [0.0430, 0.2309] | 0.0210 | 0.701 | 1.000 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0726 | 0.0617 | [0.0183, 0.1558] | 0.0170 | 0.546 | 0.990 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1214 | 0.1581 | [0.0677, 0.3260] | 0.0445 | 0.028 | 0.159 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.0541 | 4.9162 | [-1.0913, 12.5298] | 1.3887 | 0.367 | 0.930 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6435 | -0.7626 | [-0.9797, -0.4951] | 0.1141 | 0.005 | 0.032 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0924 | 0.0926 | [0.0707, 0.2163] | 0.0138 | 0.491 | 0.976 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5896 | 0.4530 | [0.3816, 0.8062] | 0.1070 | 0.413 | 0.949 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5254 | 0.4499 | [0.4024, 0.5086] | 0.0651 | 0.031 | 0.172 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7522 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.2239 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.0855 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 11.8092 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.4286 | 0.6556 | [0.3344, 0.7211] | 0.1857 | 0.221 | 0.740 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.3579 | 0.5684 | [0.2584, 0.6924] | 0.1710 | 0.286 | 0.832 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.1838 | 0.3307 | [0.1326, 0.4497] | 0.1026 | 0.316 | 0.864 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0536 | 0.1001 | [0.0484, 0.1194] | 0.0317 | 0.190 | 0.683 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0373 | 0.0570 | [0.0288, 0.0742] | 0.0139 | 0.368 | 0.926 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2246 | 0.3756 | [0.2046, 0.4984] | 0.1134 | 0.221 | 0.740 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 4.8374 | 7.5901 | [4.7743, 8.0295] | 2.6922 | 0.126 | 0.495 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5866 | -0.7773 | [-0.9233, -0.4631] | 0.1325 | 0.277 | 0.823 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1055 | 0.0874 | [0.0650, 0.1256] | 0.0107 | 0.806 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.8019 | 0.4219 | [0.3280, 0.7466] | 0.3333 | 0.128 | 0.498 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4989 | 0.4251 | [0.4003, 0.4499] | 0.0735 | 0.013 | 0.076 | fail |
| H3K4me2 | zero_frac | 6 | 6 | 0.7998 | 0.8262 | [0.7437, 0.8862] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.9795 | 2.0247 | [1.8678, 3.1877] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.1340 | 13.7152 | [8.1104, 15.2780] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 28.5359 | 44.8199 | [24.3312, 62.6099] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.5457 | 0.5010 | [0.2578, 0.7438] | 0.0908 | 0.122 | 0.516 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4360 | 0.4018 | [0.2066, 0.6318] | 0.0823 | 0.208 | 0.722 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2064 | 0.1931 | [0.0526, 0.3740] | 0.0552 | 0.241 | 0.788 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0322 | 0.0338 | [0.0195, 0.0730] | 0.0052 | 0.360 | 0.922 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0307 | 0.0279 | [0.0110, 0.0612] | 0.0045 | 0.373 | 0.933 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3693 | 0.3311 | [0.0871, 0.7550] | 0.0445 | 0.775 | 1.000 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.8792 | 6.7022 | [0.1407, 12.3268] | 1.7158 | 0.144 | 0.577 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5363 | -0.5903 | [-0.8234, -0.4093] | 0.0659 | 0.103 | 0.463 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1554 | 0.1697 | [0.1177, 0.2083] | 0.0115 | 0.389 | 0.940 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4980 | 0.5599 | [0.4040, 1.2679] | 0.1683 | 0.200 | 0.703 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4631 | 0.4475 | [0.3497, 0.5215] | 0.0203 | 0.446 | 0.965 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7529 | 0.7530 | [0.5708, 0.9165] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.6400 | 1.8239 | [0.0000, 2.4800] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 6.3516 | 5.7721 | [3.7640, 8.5921] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 60.7753 | 49.7675 | [10.6450, 145.8023] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.5018 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.3776 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.1403 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0737 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0518 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.1103 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 4.9153 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6503 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1107 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4608 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6463 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.6080 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.4473 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 5.4388 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 11.7165 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8848 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.7643 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.4447 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.3357 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2214 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1206 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 11.3131 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6751 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0943 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4309 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7298 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5725 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.2748 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.7166 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 11.5449 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.5925 | 0.6671 | [0.5468, 0.7945] | 0.1198 | 0.643 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.4815 | 0.4924 | [0.4851, 0.7175] | 0.0947 | 0.524 | 1.000 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2992 | 0.3484 | [0.2398, 0.6277] | 0.0897 | 0.667 | 1.000 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.2126 | 0.2308 | [0.1759, 0.4802] | 0.0721 | 0.603 | 1.000 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0834 | 0.1316 | [0.0679, 0.1849] | 0.0346 | 0.429 | 0.992 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.1525 | 0.1732 | [0.0834, 0.2887] | 0.0447 | 0.683 | 1.000 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 3.0662 | 5.0350 | [-0.5366, 16.1012] | 4.4378 | 0.452 | 0.992 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6695 | -0.7499 | [-0.9600, -0.6002] | 0.1146 | 0.198 | 0.778 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1258 | 0.1605 | [0.1266, 0.1854] | 0.0404 | 0.167 | 0.698 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4476 | 0.7083 | [0.5579, 0.7734] | 0.2160 | 0.286 | 0.921 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6388 | 0.5505 | [0.4455, 0.6060] | 0.1030 | 0.008 | 0.048 | fail |
| H3K79me2 | zero_frac | 4 | 5 | 0.6349 | 0.6563 | [0.4300, 0.7441] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.7262] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.9925 | 1.7155 | [1.1162, 2.1270] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 6.7591 | 6.0195 | [4.0791, 13.4720] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 17.1224 | 21.0684 | [8.3776, 30.9336] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.4585 | 0.2852 | [0.1501, 0.5327] | 0.1484 | 0.014 | 0.088 | fail |
| H3K9me3 | acf_100bp | 36 | 13 | 0.3063 | 0.1965 | [0.0913, 0.4394] | 0.1127 | 0.063 | 0.313 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.1627 | 0.0908 | [0.0409, 0.1843] | 0.0935 | 0.024 | 0.145 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0544 | 0.0507 | [0.0264, 0.0976] | 0.0176 | 0.230 | 0.785 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0287 | 0.0296 | [0.0155, 0.0537] | 0.0109 | 0.211 | 0.751 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1219 | 0.1061 | [0.0660, 0.1337] | 0.0200 | 0.034 | 0.193 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.5518 | 0.2016 | [-3.2341, 10.0443] | 2.7623 | 0.005 | 0.031 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5535 | -0.5260 | [-0.7369, -0.3366] | 0.0297 | 0.917 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1029 | 0.1339 | [0.1100, 0.1941] | 0.0344 | 0.010 | 0.065 | fail |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.3311 | 0.2127 | [0.1640, 0.3043] | 0.2472 | 0.013 | 0.081 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.3810 | 0.4576 | [0.3321, 0.5168] | 0.0365 | 0.337 | 0.921 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7554 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.4446 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.5100 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 11.7663 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K20me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K5ac | acf_25bp | 4 | 3 | 0.5511 | 0.4532 | [0.3297, 0.6381] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.4253 | 0.3800 | [0.1886, 0.5379] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.1941 | 0.1340 | [0.0936, 0.3794] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1071 | 0.0975 | [0.0541, 0.2332] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.0770 | 0.0746 | [0.0360, 0.1464] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1572 | 0.1176 | [0.0846, 0.2404] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 8.9941 | 8.0938 | [5.7237, 8.2128] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7125 | -1.0010 | [-1.1455, -0.6733] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1096 | 0.1569 | [0.1422, 0.1923] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4559 | 0.5992 | [0.5963, 1.0714] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6670 | 0.5925 | [0.4596, 0.5978] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.7170 | 0.7658 | [0.6171, 0.8080] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.1808 | 2.2563 | [1.8879, 2.3771] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 8.1458 | 7.1717 | [4.7786, 10.6910] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 16.9170 | 11.9529 | [8.3028, 27.7923] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.7859 | 0.5968 | [0.5789, 0.8280] | 0.1466 | 0.137 | 0.598 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.6078 | 0.4490 | [0.3718, 0.5171] | 0.1639 | 0.127 | 0.567 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.3063 | 0.1955 | [0.1459, 0.2313] | 0.1027 | 0.096 | 0.467 | pass |
| H4K8ac | acf_10kb | 8 | 5 | 0.2066 | 0.1467 | [0.1042, 0.1611] | 0.0643 | 0.103 | 0.497 | pass |
| H4K8ac | acf_100kb | 8 | 5 | 0.1654 | 0.1094 | [0.0821, 0.1301] | 0.0547 | 0.085 | 0.417 | pass |
| H4K8ac | top1_share | 8 | 5 | 0.1698 | 0.1391 | [0.0773, 0.1611] | 0.0470 | 0.179 | 0.695 | pass |
| H4K8ac | gc_slope | 8 | 5 | 18.2910 | 18.3448 | [8.9693, 20.2260] | 2.1737 | 0.824 | 1.000 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.6881 | -0.7092 | [-0.7574, -0.6144] | 0.0392 | 0.604 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0865 | 0.0650 | [0.0480, 0.1776] | 0.0348 | 0.081 | 0.403 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.3518 | 0.2837 | [0.2612, 0.4613] | 0.0751 | 0.834 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.7844 | 0.7577 | [0.6893, 0.7622] | 0.0430 | 0.603 | 1.000 | pass |
| H4K8ac | zero_frac | 8 | 5 | 0.7165 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 2.1454 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 7.9557 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 18.3690 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.7745 | 0.7995 | [0.6465, 0.8672] | 0.0378 | 0.891 | 1.000 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.5630 | 0.5307 | [0.5131, 0.6409] | 0.0607 | 0.760 | 1.000 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.2616 | 0.2493 | [0.1996, 0.4546] | 0.0499 | 0.764 | 1.000 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1618 | 0.1771 | [0.1462, 0.2963] | 0.0350 | 0.580 | 0.996 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1148 | 0.1298 | [0.1099, 0.1815] | 0.0179 | 0.640 | 1.000 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1253 | 0.1042 | [0.0797, 0.2461] | 0.0403 | 0.319 | 0.931 | pass |
| H4K91ac | gc_slope | 8 | 4 | 11.2477 | 13.1656 | [8.0250, 20.3475] | 2.5770 | 0.533 | 0.992 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.7535 | -0.7287 | [-1.1734, -0.6748] | 0.1302 | 0.420 | 0.976 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0901 | 0.1388 | [0.0944, 0.1589] | 0.0397 | 0.030 | 0.204 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.3316 | 0.4400 | [0.2795, 0.7950] | 0.1691 | 0.265 | 0.881 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7433 | 0.7352 | [0.5436, 0.7501] | 0.0641 | 0.111 | 0.576 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.6147 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.2382 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 6.0703 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 12.8864 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3243 | 0.3187 | [0.1365, 0.6829] | 0.0552 | 0.300 | 0.899 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.1971 | 0.1817 | [0.1048, 0.3945] | 0.0262 | 0.528 | 0.996 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0288 | 0.0490 | [0.0370, 0.1315] | 0.0329 | 0.000 | 0.004 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0248 | 0.0391 | [0.0294, 0.1006] | 0.0251 | 0.000 | 0.004 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0117 | 0.0237 | [0.0149, 0.0759] | 0.0207 | 0.000 | 0.004 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0695 | 0.0636 | [0.0505, 0.0832] | 0.0060 | 0.033 | 0.206 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.4348 | 0.3006 | [-2.8803, 8.0274] | 1.6198 | 0.009 | 0.070 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6815 | -0.7382 | [-0.9354, -0.4708] | 0.0565 | 0.084 | 0.438 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1297 | 0.1328 | [0.1092, 0.1757] | 0.0077 | 0.375 | 0.954 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1160 | 0.1482 | [0.1106, 0.2579] | 0.0501 | 0.002 | 0.016 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5994 | 0.6686 | [0.5487, 0.7239] | 0.0481 | 0.001 | 0.013 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6207 | 0.5627 | [0.4378, 0.6853] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9702] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.0072 | 1.9469 | [1.5882, 2.8607] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 4.4396 | 3.8002 | [3.0089, 5.4507] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9602 | 5.8381 | [4.1545, 7.5384] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.205 | 0.429 | 0.169 | 0.142 |
| DNase-seq | 0.557 | 0.325 | 0.833 | 0.208 |
| H2AFZ | 0.348 | 0.337 | 0.447 | 0.202 |
| H2AK5ac | 0.393 | 0.375 | 0.445 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.216 | 0.355 | 0.416 | 0.405 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.299 | 0.192 | 0.730 | 0.245 |
| H3K23ac | 0.269 | 0.239 | 0.265 | 0.138 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.606 | 0.550 | 0.748 | 0.546 |
| H3K27me3 | 0.452 | 0.451 | 0.486 | 0.435 |
| H3K36me3 | 0.603 | 0.446 | 0.910 | 0.471 |
| H3K4ac | 0.444 | 0.524 | 0.517 | 0.397 |
| H3K4me1 | 0.584 | 0.546 | 0.995 | 0.523 |
| H3K4me2 | 0.709 | 0.433 | 1.259 | 0.485 |
| H3K4me3 | 0.633 | 0.695 | 0.862 | 0.626 |
| H3K56ac | 0.818 | 0.510 | 0.736 | 0.262 |
| H3K79me1 | 0.088 | 0.281 | 0.214 | 0.403 |
| H3K79me2 | 0.305 | 0.615 | 0.493 | 0.614 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.527 | 0.361 | 0.450 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.282 | 0.734 | 0.479 | 0.643 |
| H4K8ac | 0.469 | 0.287 | 0.674 | 0.301 |
| H4K91ac | 0.211 | 0.548 | 0.348 | 0.405 |
| chipseq-control | 0.065 | 0.166 | 0.043 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 10 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 18 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 4 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 4 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK20ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK20ac, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK20ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 5 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 3 | 1.000 | exact |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 7 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K4me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 8 | 1.000 | exact |
| H3K4me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | nearest settings |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |

Effects: depth0.50 fail, depth0.25 fail, depth0.125 fail, nodedup fail, mapq0 fail, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me1', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (37 cells; relaxed axes {'read length': 172, 'run type': 171, 'depth': 2}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 7 of 30 all
Gate: fail
