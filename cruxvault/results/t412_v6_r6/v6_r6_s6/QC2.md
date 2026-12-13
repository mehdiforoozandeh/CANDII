# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r6_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r6b/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 24.00 | pass | fail | fail | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 6 | 6 | 1 | 22.50 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 2 | 2 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| H3K18ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | pass | pass |
| H3K23ac | no | 4 | 4 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.75 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.00 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.25 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.25 | pass | not run | not run | pass | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | fail | pass | pass | fail |
| H3K56ac | no | 10 | 10 | 3 | 23.25 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.25 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.00 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 2 | 2 | 1 | 23.00 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 12 | 12 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H4K91ac | no | 6 | 6 | 4 | 23.75 | pass | pass | pass | pass | pass |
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
| DNase-seq | acf_25bp | 26 | 16 | 0.6784 | 0.5982 | [0.3978, 0.7230] | 0.1222 | 0.005 | 0.029 | fail |
| DNase-seq | acf_100bp | 26 | 16 | 0.5742 | 0.4835 | [0.3307, 0.5925] | 0.0970 | 0.004 | 0.023 | fail |
| DNase-seq | acf_1kb | 26 | 16 | 0.2732 | 0.1621 | [0.1064, 0.3056] | 0.0994 | 0.000 | 0.003 | fail |
| DNase-seq | acf_10kb | 26 | 16 | 0.1403 | 0.0743 | [0.0474, 0.1806] | 0.0430 | 0.002 | 0.014 | fail |
| DNase-seq | acf_100kb | 26 | 16 | 0.0850 | 0.0480 | [0.0282, 0.1236] | 0.0270 | 0.002 | 0.016 | fail |
| DNase-seq | top1_share | 26 | 16 | 0.1968 | 0.2079 | [0.1083, 0.3238] | 0.0445 | 0.018 | 0.108 | pass |
| DNase-seq | gc_slope | 26 | 16 | 5.2168 | 3.7705 | [1.0419, 5.8894] | 1.4004 | 0.007 | 0.043 | fail |
| DNase-seq | map_slope | 26 | 16 | -0.8032 | -0.7072 | [-0.8379, -0.5621] | 0.1105 | 0.000 | 0.003 | fail |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0714 | 0.0687 | [0.0431, 0.1150] | 0.0093 | 0.112 | 0.480 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.2680 | 0.2207 | [0.1619, 0.3175] | 0.1167 | 0.007 | 0.041 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.5724 | 0.6431 | [0.5778, 0.7039] | 0.0854 | 0.000 | 0.003 | fail |
| DNase-seq | zero_frac | 26 | 16 | 0.6016 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 1.7855 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 6.4525 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 24.2740 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.6299 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.4088 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.1785 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0760 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0397 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1679 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 5.2303 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.7885 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1295 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.4360 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5375 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7448 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.2560 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 7.6540 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 19.3362 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7907 | 0.7325 | [0.5844, 0.8377] | 0.0574 | 0.771 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.5617 | 0.6156 | [0.4629, 0.6447] | 0.0662 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.2831 | 0.3412 | [0.2866, 0.4697] | 0.0862 | 0.429 | 0.986 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2050 | 0.2570 | [0.2263, 0.3567] | 0.0753 | 0.257 | 0.871 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1500 | 0.1921 | [0.1574, 0.2428] | 0.0527 | 0.200 | 0.771 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.1049 | 0.1065 | [0.0695, 0.1863] | 0.0225 | 1.000 | 1.000 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 10.2711 | 11.3218 | [9.2067, 18.7092] | 2.8263 | 0.771 | 1.000 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.7644 | -0.8589 | [-1.1189, -0.6237] | 0.1442 | 0.371 | 0.943 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0846 | 0.1166 | [0.0924, 0.1302] | 0.0241 | 0.300 | 0.929 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4057 | 0.3855 | [0.3664, 0.8488] | 0.1659 | 0.414 | 0.943 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7670 | 0.7961 | [0.6689, 0.8096] | 0.0302 | 0.771 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.5649 | 0.5976 | [0.4360, 0.6920] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.3969] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.2715 | 2.1377 | [1.7493, 2.5620] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 5.4520 | 5.7996 | [4.3485, 9.0437] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 10.1945 | 10.3349 | [6.0569, 20.1707] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.8818 | 0.8116 | [0.7674, 0.8841] | 0.0739 | 0.505 | 0.986 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.6792 | 0.6077 | [0.4825, 0.6301] | 0.1003 | 0.510 | 0.986 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3300 | 0.3097 | [0.2198, 0.3585] | 0.0548 | 0.671 | 1.000 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2287 | 0.2151 | [0.1634, 0.2680] | 0.0297 | 0.838 | 1.000 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1688 | 0.1466 | [0.1196, 0.1898] | 0.0304 | 0.624 | 1.000 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1260 | 0.1081 | [0.0752, 0.1537] | 0.0202 | 0.986 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 13.9683 | 16.3289 | [9.2889, 21.2386] | 2.9616 | 0.671 | 1.000 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6824 | -0.8045 | [-0.8245, -0.7573] | 0.1110 | 0.019 | 0.105 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0916 | 0.1060 | [0.0924, 0.1312] | 0.0162 | 0.771 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3965 | 0.4904 | [0.4784, 0.5400] | 0.1158 | 0.790 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7908 | 0.7663 | [0.7471, 0.7812] | 0.0371 | 0.552 | 0.995 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.5089 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.2185 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.1735 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 6.3717 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 12.7886 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 2 | 3 | 0.5299 | 0.8050 | [0.6997, 0.8095] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 3 | 0.2568 | 0.6528 | [0.3812, 0.6731] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 3 | 0.0913 | 0.2947 | [0.1479, 0.4723] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 3 | 0.0645 | 0.1989 | [0.0983, 0.2684] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 3 | 0.0384 | 0.1405 | [0.0651, 0.1584] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 3 | 0.0656 | 0.0821 | [0.0780, 0.2271] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 3 | 1.3618 | 5.2110 | [4.0064, 7.7865] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 3 | -0.6601 | -0.7778 | [-0.8050, -0.7610] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1210 | 0.1268 | [0.1194, 0.1495] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3166 | 0.4817 | [0.3970, 0.6354] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6131 | 0.6170 | [0.5598, 0.6203] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 3 | 0.4605 | 0.4801 | [0.3972, 0.6002] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 3 | 0.2963 | 0.4624 | [0.0462, 0.7083] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 3 | 1.8441 | 1.9478 | [1.8595, 2.1811] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 3 | 3.8696 | 4.4140 | [4.1871, 9.2064] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 3 | 5.7137 | 8.3237 | [7.4534, 26.5430] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.8875 | 0.8474 | [0.8303, 0.9038] | 0.0565 | 0.486 | 1.000 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7224 | 0.6339 | [0.6034, 0.6760] | 0.1287 | 0.429 | 1.000 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3810 | 0.3356 | [0.2841, 0.4596] | 0.0474 | 1.000 | 1.000 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2565 | 0.2384 | [0.1957, 0.3429] | 0.0263 | 1.000 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2038 | 0.1866 | [0.1515, 0.2506] | 0.0246 | 1.000 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1223 | 0.1257 | [0.0938, 0.1552] | 0.0092 | 1.000 | 1.000 | pass |
| H3K14ac | gc_slope | 4 | 4 | 11.4934 | 15.9545 | [7.8515, 22.1685] | 3.5495 | 0.543 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.6624 | -0.8602 | [-0.9854, -0.7881] | 0.2259 | 0.029 | 0.157 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0637 | 0.0554 | [0.0460, 0.0931] | 0.0083 | 0.857 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3904 | 0.2187 | [0.1900, 0.3258] | 0.1469 | 0.286 | 0.900 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.8015 | 0.7789 | [0.6128, 0.8083] | 0.0637 | 0.371 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.4704 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0576 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.1270 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 6.0684 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 12.6556 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 4 | 0.9217 | 0.8407 | [0.7734, 0.9118] | 0.0814 | 0.114 | 0.557 | pass |
| H3K18ac | acf_100bp | 4 | 4 | 0.7483 | 0.6279 | [0.5388, 0.7759] | 0.1200 | 0.257 | 0.814 | pass |
| H3K18ac | acf_1kb | 4 | 4 | 0.4007 | 0.3341 | [0.2517, 0.5765] | 0.0696 | 1.000 | 1.000 | pass |
| H3K18ac | acf_10kb | 4 | 4 | 0.2529 | 0.2450 | [0.1764, 0.3706] | 0.0315 | 1.000 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 4 | 0.1912 | 0.1874 | [0.1327, 0.2312] | 0.0100 | 1.000 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 4 | 0.1337 | 0.1120 | [0.0905, 0.2356] | 0.0351 | 1.000 | 1.000 | pass |
| H3K18ac | gc_slope | 4 | 4 | 11.9540 | 13.6643 | [7.7922, 20.8025] | 2.5133 | 0.771 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 4 | -0.7153 | -0.8207 | [-1.0232, -0.7324] | 0.1553 | 0.314 | 0.886 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0768 | 0.0893 | [0.0641, 0.1329] | 0.0206 | 0.529 | 0.986 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4017 | 0.4687 | [0.3142, 0.9163] | 0.1751 | 0.543 | 1.000 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7779 | 0.7776 | [0.4971, 0.8353] | 0.0763 | 0.457 | 0.943 | pass |
| H3K18ac | zero_frac | 4 | 4 | 0.4625 | 0.5735 | [0.4998, 0.6694] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 4 | 0.2648 | 0.0000 | [0.0000, 0.5178] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 4 | 2.0333 | 2.0078 | [1.6614, 2.4939] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 4 | 6.2748 | 5.8303 | [4.9064, 10.2334] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 4 | 14.5877 | 11.4069 | [8.9504, 26.5606] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4113 | 0.4155 | [0.2180, 0.6697] | 0.0467 | 0.652 | 1.000 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2760 | 0.3443 | [0.1884, 0.6273] | 0.0645 | 0.342 | 0.915 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1395 | 0.1555 | [0.0849, 0.4406] | 0.0500 | 0.300 | 0.875 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0623 | 0.0783 | [0.0418, 0.1730] | 0.0215 | 0.197 | 0.708 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0404 | 0.0554 | [0.0223, 0.0879] | 0.0107 | 0.420 | 0.960 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1638 | 0.1874 | [0.0884, 0.4915] | 0.0371 | 0.372 | 0.939 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.3385 | 5.4266 | [0.1576, 10.3490] | 1.1714 | 0.237 | 0.785 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6607 | -0.6860 | [-0.9342, -0.5299] | 0.0432 | 0.420 | 0.959 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1170 | 0.1360 | [0.1030, 0.1788] | 0.0106 | 0.537 | 0.991 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3140 | 0.4086 | [0.2900, 1.0674] | 0.0710 | 0.680 | 1.000 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4913 | 0.4805 | [0.3889, 0.5465] | 0.0236 | 0.155 | 0.616 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7639 | 0.7133 | [0.5946, 0.8552] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0640 | 2.1499 | [1.3464, 2.5909] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.0515 | 6.9317 | [4.8011, 11.6688] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 18.5927 | 23.4858 | [9.3624, 69.5714] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4817 | 0.3609 | [0.2469, 0.6535] | 0.0879 | 0.120 | 0.515 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3631 | 0.2573 | [0.1523, 0.5759] | 0.0804 | 0.148 | 0.587 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1534 | 0.1397 | [0.0599, 0.3988] | 0.0352 | 0.560 | 0.992 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1106 | 0.0917 | [0.0420, 0.3046] | 0.0279 | 0.481 | 0.978 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0689 | 0.0584 | [0.0240, 0.1930] | 0.0181 | 0.496 | 0.982 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0966 | 0.1060 | [0.0733, 0.1950] | 0.0160 | 0.339 | 0.905 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 5.5562 | 7.6377 | [1.0318, 12.1489] | 1.5777 | 0.236 | 0.765 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6501 | -0.7235 | [-1.0005, -0.5757] | 0.0858 | 0.037 | 0.203 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1174 | 0.0864 | [0.0672, 0.1881] | 0.0200 | 0.187 | 0.674 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1725 | 0.1636 | [0.1299, 0.8559] | 0.0744 | 0.511 | 0.985 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6081 | 0.5703 | [0.5008, 0.6710] | 0.0285 | 0.131 | 0.546 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6486 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.3129 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.1532 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 9.7922 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4351 | 0.3602 | [0.1599, 0.5432] | 0.1144 | 0.055 | 0.287 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3666 | 0.2576 | [0.1271, 0.4839] | 0.1088 | 0.088 | 0.413 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2007 | 0.1577 | [0.0593, 0.3925] | 0.0805 | 0.163 | 0.643 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1482 | 0.1201 | [0.0446, 0.3005] | 0.0534 | 0.235 | 0.785 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0736 | 0.0640 | [0.0233, 0.1346] | 0.0327 | 0.076 | 0.365 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1505 | 0.1458 | [0.0871, 0.2212] | 0.0093 | 0.876 | 1.000 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.5957 | 6.8795 | [-0.6294, 10.5935] | 1.7558 | 0.057 | 0.296 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6547 | -0.7520 | [-1.0024, -0.6229] | 0.1170 | 0.001 | 0.005 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0892 | 0.0819 | [0.0637, 0.1797] | 0.0053 | 0.991 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2936 | 0.3350 | [0.2605, 0.7367] | 0.1489 | 0.162 | 0.642 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5522 | 0.5367 | [0.4214, 0.5869] | 0.0215 | 0.580 | 0.992 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7959 | 0.8090 | [0.6915, 0.8640] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.4556 | 2.6938 | [1.8408, 4.0915] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.0063 | 8.1201 | [5.2796, 11.4156] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 14.4342 | 14.5266 | [8.7012, 21.8126] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.6130 | 0.5706 | [0.4155, 0.6797] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.2346 | 0.4244 | [0.3202, 0.5484] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.1072 | 0.2103 | [0.1320, 0.4026] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.0746 | 0.1591 | [0.0986, 0.2584] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.0558 | 0.1086 | [0.0758, 0.1601] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.1052 | 0.1203 | [0.0717, 0.2340] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 6.1703 | 10.7055 | [8.2816, 17.2181] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.7194 | -0.7962 | [-1.0188, -0.6249] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.1143 | 0.1402 | [0.1064, 0.1739] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.2767 | 0.4283 | [0.3731, 0.8654] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6210 | 0.7473 | [0.5647, 0.7593] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.7032 | 0.7172 | [0.5292, 0.7907] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 2.4126 | 2.4066 | [1.6704, 3.1107] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 5.9226 | 6.4240 | [4.2910, 11.0480] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 9.6504 | 12.8480 | [6.4869, 25.7816] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.7121 | 0.5671 | [0.2425, 0.7471] | 0.1307 | 0.022 | 0.118 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.6323 | 0.4054 | [0.1988, 0.6866] | 0.1248 | 0.044 | 0.206 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3981 | 0.2347 | [0.0965, 0.4721] | 0.0967 | 0.078 | 0.339 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.2183 | 0.1219 | [0.0589, 0.2645] | 0.0517 | 0.066 | 0.291 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.1214 | 0.0749 | [0.0252, 0.1797] | 0.0315 | 0.091 | 0.381 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1969 | 0.1474 | [0.0601, 0.3206] | 0.0324 | 0.322 | 0.874 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.5258 | 4.9129 | [-1.0936, 12.5152] | 1.5157 | 0.269 | 0.810 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6781 | -0.8093 | [-1.0234, -0.5179] | 0.1103 | 0.012 | 0.064 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.1154 | 0.1033 | [0.0791, 0.2230] | 0.0195 | 0.184 | 0.647 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.4818 | 0.4457 | [0.3754, 0.7899] | 0.1532 | 0.200 | 0.683 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4191 | 0.4687 | [0.4181, 0.5294] | 0.0384 | 0.032 | 0.163 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.6973 | 0.7099 | [0.4932, 0.7772] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.9483] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 1.9562 | 1.8001 | [1.0797, 2.6393] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 8.2429 | 7.2004 | [3.7935, 13.7422] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 24.2584 | 14.4008 | [5.3103, 36.7297] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6048 | 0.4654 | [0.2272, 0.7060] | 0.1298 | 0.012 | 0.068 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4951 | 0.3650 | [0.1784, 0.6090] | 0.1117 | 0.040 | 0.197 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.3091 | 0.1777 | [0.0463, 0.3576] | 0.0868 | 0.023 | 0.123 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0415 | 0.0298 | [0.0177, 0.0646] | 0.0073 | 0.052 | 0.252 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0380 | 0.0234 | [0.0088, 0.0539] | 0.0088 | 0.019 | 0.103 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.5533 | 0.3312 | [0.0906, 0.7554] | 0.1040 | 0.114 | 0.479 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.9460 | 6.7139 | [0.1499, 12.2876] | 2.6894 | 0.011 | 0.065 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5713 | -0.5838 | [-0.8198, -0.4129] | 0.0588 | 0.125 | 0.513 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1426 | 0.1631 | [0.1125, 0.2004] | 0.0223 | 0.105 | 0.456 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.7548 | 0.5653 | [0.4057, 1.2823] | 0.2216 | 0.029 | 0.148 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3638 | 0.4302 | [0.3423, 0.5064] | 0.0274 | 0.052 | 0.253 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8429 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.7738 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 7.1228 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 92.8208 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.4298 | 0.5921 | [0.4200, 0.7072] | 0.1403 | 0.598 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.2637 | 0.4321 | [0.2587, 0.5089] | 0.1364 | 0.490 | 0.983 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.0749 | 0.1891 | [0.0781, 0.2193] | 0.0644 | 0.255 | 0.815 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0483 | 0.1217 | [0.0500, 0.1411] | 0.0460 | 0.084 | 0.451 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0346 | 0.0792 | [0.0335, 0.1070] | 0.0327 | 0.136 | 0.612 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1069 | 0.0863 | [0.0703, 0.1867] | 0.0327 | 0.213 | 0.752 | pass |
| H3K56ac | gc_slope | 10 | 3 | 3.9597 | 5.3940 | [4.0852, 7.0348] | 1.8358 | 0.559 | 0.997 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6596 | -0.7468 | [-1.0724, -0.5675] | 0.1474 | 0.178 | 0.685 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1254 | 0.1576 | [0.1378, 0.1622] | 0.0269 | 0.549 | 0.997 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.1998 | 0.3957 | [0.3172, 0.4684] | 0.1663 | 0.416 | 0.958 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.6451 | 0.6124 | [0.5408, 0.6228] | 0.0407 | 0.465 | 0.979 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.7042 | 0.6370 | [0.5051, 0.7263] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.6770] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 2.2393 | 2.2567 | [1.7202, 2.7658] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 5.4497 | 4.2335 | [3.8084, 7.8961] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 9.4908 | 8.4671 | [6.2628, 23.2650] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.6919 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.5016 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.2735 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2104 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1406 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0974 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 8.4767 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7881 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1074 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.3352 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7483 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5735 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.0020 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 5.3484 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 9.0236 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6881 | 0.7762 | [0.6581, 0.8658] | 0.0526 | 0.532 | 0.992 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5574 | 0.5994 | [0.5732, 0.7781] | 0.1171 | 0.143 | 0.603 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2349 | 0.4111 | [0.2866, 0.6739] | 0.1942 | 0.111 | 0.516 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1720 | 0.2739 | [0.2083, 0.5179] | 0.1523 | 0.087 | 0.452 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0694 | 0.1544 | [0.0824, 0.2044] | 0.0706 | 0.040 | 0.254 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0893 | 0.1719 | [0.0792, 0.2851] | 0.0824 | 0.143 | 0.603 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 2.4361 | 5.0446 | [-0.5304, 16.1430] | 5.2133 | 0.294 | 0.865 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6775 | -0.7696 | [-0.9366, -0.6012] | 0.1085 | 0.183 | 0.690 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1333 | 0.1666 | [0.1336, 0.1798] | 0.0184 | 0.873 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5070 | 0.7034 | [0.5556, 0.7651] | 0.1731 | 0.516 | 0.992 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5818 | 0.5640 | [0.4526, 0.6155] | 0.0436 | 0.500 | 0.992 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.4373 | 0.5923 | [0.3317, 0.6854] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.6044 | 0.0000 | [0.0000, 0.5141] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8132 | 1.7572 | [1.4725, 2.2225] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.5478 | 5.8606 | [3.8956, 13.5907] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 9.4287 | 20.7784 | [7.9461, 30.2452] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.6279 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.4536 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.2440 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.1101 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.0908 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.2168 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 8.2075 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.7992 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.0835 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.3309 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6553 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.6977 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 2.5200 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 6.8541 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 31.6977 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3954 | 0.3677 | [0.2042, 0.6605] | 0.0509 | 0.623 | 0.999 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2944 | 0.2544 | [0.1236, 0.5431] | 0.0442 | 0.519 | 0.994 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0839 | 0.1151 | [0.0551, 0.2241] | 0.0261 | 0.209 | 0.798 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0432 | 0.0662 | [0.0372, 0.1197] | 0.0243 | 0.004 | 0.032 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0209 | 0.0440 | [0.0205, 0.0685] | 0.0191 | 0.002 | 0.017 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0868 | 0.0941 | [0.0563, 0.1233] | 0.0076 | 0.451 | 0.983 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.1846 | 0.2139 | [-3.2462, 10.0358] | 2.7586 | 0.005 | 0.038 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5464 | -0.5230 | [-0.7395, -0.3403] | 0.0361 | 0.621 | 0.999 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1222 | 0.1362 | [0.1118, 0.1844] | 0.0178 | 0.266 | 0.875 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1901 | 0.1982 | [0.1624, 0.2946] | 0.0397 | 0.885 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4859 | 0.4771 | [0.3559, 0.5414] | 0.0175 | 0.877 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6761 | 0.6489 | [0.4746, 0.7431] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8636] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 1.8859 | 1.9506 | [1.6092, 2.8286] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.2287 | 4.9180 | [3.3000, 6.0878] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 8.2531 | 8.6600 | [4.8225, 13.6297] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.8609 | 0.6818 | [0.5391, 0.7985] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6770 | 0.5703 | [0.3057, 0.6705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3099 | 0.2042 | [0.1502, 0.4765] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1671 | 0.1503 | [0.0900, 0.3076] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1167 | 0.1158 | [0.0604, 0.1973] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1479 | 0.0952 | [0.0708, 0.2292] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 9.3048 | 8.0607 | [5.6701, 8.2066] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6475 | -0.8749 | [-1.2002, -0.6490] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1022 | 0.1764 | [0.1425, 0.1781] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5744 | 0.5982 | [0.5923, 1.0614] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6738 | 0.6271 | [0.4840, 0.6272] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.5962 | 0.6161 | [0.4469, 0.7153] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5074] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.0474 | 1.8474 | [1.7069, 2.3349] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.7619 | 4.7780 | [4.0295, 9.6224] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 16.2473 | 9.5561 | [6.5369, 26.7268] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 4 | 0.7594 | 0.6450 | [0.6356, 0.7505] | 0.1107 | 0.180 | 0.694 | pass |
| H4K8ac | acf_100bp | 12 | 4 | 0.5490 | 0.4647 | [0.4077, 0.5568] | 0.1076 | 0.293 | 0.871 | pass |
| H4K8ac | acf_1kb | 12 | 4 | 0.2489 | 0.2121 | [0.1580, 0.2452] | 0.0608 | 0.221 | 0.774 | pass |
| H4K8ac | acf_10kb | 12 | 4 | 0.1714 | 0.1565 | [0.1143, 0.1633] | 0.0355 | 0.272 | 0.845 | pass |
| H4K8ac | acf_100kb | 12 | 4 | 0.1375 | 0.1179 | [0.0893, 0.1251] | 0.0312 | 0.214 | 0.765 | pass |
| H4K8ac | top1_share | 12 | 4 | 0.1649 | 0.1145 | [0.0725, 0.1568] | 0.0524 | 0.016 | 0.104 | pass |
| H4K8ac | gc_slope | 12 | 4 | 13.6614 | 18.9173 | [8.9152, 20.3868] | 3.6614 | 0.338 | 0.907 | pass |
| H4K8ac | map_slope | 12 | 4 | -0.6050 | -0.6656 | [-0.7427, -0.6037] | 0.0614 | 0.350 | 0.914 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 4 | 0.0804 | 0.0892 | [0.0592, 0.1757] | 0.0292 | 0.243 | 0.804 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 4 | 0.2828 | 0.2339 | [0.1724, 0.3920] | 0.0836 | 0.658 | 0.999 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 4 | 0.7589 | 0.7712 | [0.7636, 0.7729] | 0.0185 | 0.347 | 0.913 | pass |
| H4K8ac | zero_frac | 12 | 4 | 0.6904 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 4 | 2.0797 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 4 | 7.5921 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 4 | 17.6182 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.6611 | 0.7376 | [0.5907, 0.8192] | 0.0778 | 0.848 | 1.000 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.4915 | 0.4896 | [0.4674, 0.6075] | 0.1055 | 0.619 | 1.000 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.1864 | 0.2298 | [0.1818, 0.4321] | 0.0684 | 0.648 | 1.000 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.1266 | 0.1629 | [0.1327, 0.2790] | 0.0505 | 0.500 | 0.976 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.0869 | 0.1197 | [0.0980, 0.1706] | 0.0318 | 0.405 | 0.938 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.1012 | 0.1075 | [0.0818, 0.2481] | 0.0303 | 0.824 | 1.000 | pass |
| H4K91ac | gc_slope | 6 | 4 | 7.6054 | 13.1796 | [8.0188, 20.3930] | 3.8665 | 0.414 | 0.938 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.6491 | -0.7458 | [-1.1728, -0.6870] | 0.1816 | 0.143 | 0.595 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0998 | 0.1396 | [0.0926, 0.1629] | 0.0306 | 0.200 | 0.729 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4381 | 0.4449 | [0.2813, 0.7979] | 0.1089 | 0.852 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7073 | 0.7309 | [0.5394, 0.7466] | 0.0497 | 0.467 | 0.971 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.6016 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 2.0862 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 5.6754 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 10.3084 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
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
| DNase-seq | 0.167 | 0.325 | 0.215 | 0.208 |
| H2AFZ | 0.053 | 0.337 | 0.075 | 0.202 |
| H2AK5ac | 0.267 | 0.375 | 0.486 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.489 | 0.356 | 0.669 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.265 | 0.589 | 0.155 | 0.364 |
| H3K14ac | 0.300 | 0.192 | 0.690 | 0.245 |
| H3K18ac | 0.257 | 0.437 | 0.456 | 0.437 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.452 | 0.551 | 0.494 | 0.544 |
| H3K27me3 | 0.340 | 0.450 | 0.337 | 0.432 |
| H3K36me3 | 0.393 | 0.444 | 0.666 | 0.472 |
| H3K4ac | 0.239 | 0.523 | 0.204 | 0.397 |
| H3K4me1 | 0.459 | 0.546 | 0.655 | 0.522 |
| H3K4me3 | 0.601 | 0.696 | 0.700 | 0.625 |
| H3K56ac | 0.323 | 0.510 | 0.347 | 0.262 |
| H3K79me1 | 0.161 | 0.281 | 0.309 | 0.403 |
| H3K79me2 | 0.259 | 0.615 | 0.209 | 0.611 |
| H3K9ac | 0.109 | 0.584 | 0.100 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.319 | 0.360 | 0.210 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.214 | 0.734 | 0.338 | 0.643 |
| H4K8ac | 0.204 | 0.302 | 0.458 | 0.263 |
| H4K91ac | 0.400 | 0.550 | 0.624 | 0.405 |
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
