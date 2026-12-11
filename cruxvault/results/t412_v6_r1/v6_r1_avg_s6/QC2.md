# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r1_avg_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C22/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 23.25 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 6 | 6 | 1 | 22.50 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H2BK5ac | no | 2 | 2 | 3 | 24.50 | pass | not run | not run | fail | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H3K18ac | no | 4 | 4 | 5 | 24.25 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 4 | 4 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.50 | pass | pass | pass | fail | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 23.00 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 36 | 36 | 15 | 22.75 | pass | fail | fail | fail | fail |
| H3K4ac | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 22.25 | pass | fail | pass | fail | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | fail | fail | fail | fail |
| H3K56ac | no | 10 | 10 | 3 | 22.50 | pass | pass | pass | fail | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.00 | pass | pass | pass | fail | fail |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | fail | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.50 | pass | not run | not run | fail | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 12 | 12 | 5 | 21.75 | pass | fail | pass | fail | fail |
| H4K91ac | no | 6 | 6 | 3 | 24.25 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 21.50 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 4 | 0.5968 | 0.4902 | [0.4498, 0.6506] | 0.1078 | 0.543 | 0.986 | pass |
| ATAC-seq | acf_100bp | 4 | 4 | 0.3915 | 0.4114 | [0.3258, 0.4592] | 0.1023 | 0.429 | 0.929 | pass |
| ATAC-seq | acf_1kb | 4 | 4 | 0.1423 | 0.1632 | [0.1181, 0.2152] | 0.0413 | 0.486 | 0.957 | pass |
| ATAC-seq | acf_10kb | 4 | 4 | 0.0575 | 0.0828 | [0.0570, 0.0977] | 0.0227 | 0.257 | 0.671 | pass |
| ATAC-seq | acf_100kb | 4 | 4 | 0.0363 | 0.0599 | [0.0299, 0.0693] | 0.0182 | 0.200 | 0.600 | pass |
| ATAC-seq | top1_share | 4 | 4 | 0.1141 | 0.1185 | [0.0786, 0.1888] | 0.0205 | 1.000 | 1.000 | pass |
| ATAC-seq | gc_slope | 4 | 4 | 3.6507 | 4.4988 | [3.2518, 5.0204] | 1.6235 | 0.314 | 0.829 | pass |
| ATAC-seq | map_slope | 4 | 4 | -0.2557 | 0.0211 | [-0.0496, 0.0664] | 0.2647 | 0.029 | 0.157 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 4 | 0.0868 | 0.0447 | [0.0439, 0.0751] | 0.0453 | 0.171 | 0.571 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 4 | 0.2972 | 0.1526 | [0.1227, 0.1888] | 0.2379 | 0.243 | 0.614 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 4 | 0.6345 | 0.7218 | [0.6895, 0.7480] | 0.0977 | 0.043 | 0.171 | pass |
| ATAC-seq | zero_frac | 4 | 4 | 0.5539 | 0.4771 | [0.4271, 0.4997] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 4 | 0.4007 | 0.7052 | [0.6954, 0.7469] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 4 | 1.9519 | 1.7951 | [1.4202, 2.1181] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 4 | 5.1825 | 4.3857 | [3.5876, 5.4546] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 4 | 13.1010 | 14.9732 | [8.7213, 26.1424] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.7038 | 0.5982 | [0.3978, 0.7230] | 0.1557 | 0.001 | 0.009 | fail |
| DNase-seq | acf_100bp | 26 | 16 | 0.5343 | 0.4835 | [0.3307, 0.5925] | 0.0986 | 0.041 | 0.192 | pass |
| DNase-seq | acf_1kb | 26 | 16 | 0.2532 | 0.1621 | [0.1064, 0.3056] | 0.0710 | 0.028 | 0.143 | pass |
| DNase-seq | acf_10kb | 26 | 16 | 0.1429 | 0.0743 | [0.0474, 0.1806] | 0.0427 | 0.013 | 0.073 | fail |
| DNase-seq | acf_100kb | 26 | 16 | 0.1125 | 0.0480 | [0.0282, 0.1236] | 0.0441 | 0.001 | 0.007 | fail |
| DNase-seq | top1_share | 26 | 16 | 0.1752 | 0.2079 | [0.1083, 0.3238] | 0.0287 | 0.325 | 0.863 | pass |
| DNase-seq | gc_slope | 26 | 16 | 8.6028 | 3.7705 | [1.0419, 5.8894] | 4.7482 | 0.000 | 0.005 | fail |
| DNase-seq | map_slope | 26 | 16 | -0.7102 | -0.7072 | [-0.8379, -0.5621] | 0.0157 | 0.989 | 1.000 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0798 | 0.0687 | [0.0431, 0.1150] | 0.0236 | 0.014 | 0.074 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.2821 | 0.2207 | [0.1619, 0.3175] | 0.2482 | 0.009 | 0.049 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6278 | 0.6431 | [0.5778, 0.7039] | 0.0390 | 0.038 | 0.181 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.5963 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 2.0686 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 6.1939 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 23.5581 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.6548 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.3709 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.1270 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0572 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0395 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1606 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 7.5755 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.6560 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1216 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.4012 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5071 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7357 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.9360 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 7.4074 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 17.8183 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7754 | 0.5349 | [0.4003, 0.6652] | 0.2431 | 0.057 | 0.357 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.5954 | 0.4496 | [0.3202, 0.5100] | 0.1868 | 0.029 | 0.171 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.3025 | 0.2496 | [0.1960, 0.3728] | 0.0333 | 0.771 | 1.000 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2127 | 0.1872 | [0.1530, 0.2749] | 0.0159 | 0.771 | 1.000 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1641 | 0.1383 | [0.1052, 0.1836] | 0.0222 | 0.771 | 1.000 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.1701 | 0.1229 | [0.0824, 0.1987] | 0.0465 | 0.371 | 0.957 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 13.6010 | 11.3403 | [9.2460, 18.7069] | 2.8479 | 0.771 | 1.000 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.5456 | -0.8328 | [-1.1207, -0.6067] | 0.3046 | 0.086 | 0.443 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0951 | 0.0934 | [0.0797, 0.1533] | 0.0160 | 0.843 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4802 | 0.4009 | [0.3625, 0.8452] | 0.1391 | 0.743 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6870 | 0.7643 | [0.6486, 0.7758] | 0.0441 | 0.629 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.7252 | 0.7280 | [0.5930, 0.7855] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.2943 | 1.7980 | [1.7253, 3.0098] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 8.6312 | 6.6609 | [4.9311, 9.8521] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 17.9464 | 11.5970 | [7.1070, 21.0310] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.9232 | 0.7601 | [0.7012, 0.8376] | 0.1496 | 0.010 | 0.043 | fail |
| H2BK12ac | acf_100bp | 6 | 4 | 0.7230 | 0.5700 | [0.4435, 0.5945] | 0.1830 | 0.010 | 0.043 | fail |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3971 | 0.2910 | [0.2004, 0.3406] | 0.0840 | 0.176 | 0.600 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2645 | 0.2014 | [0.1494, 0.2545] | 0.0472 | 0.252 | 0.743 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.2020 | 0.1366 | [0.1097, 0.1798] | 0.0493 | 0.100 | 0.381 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.2310 | 0.1103 | [0.0785, 0.1563] | 0.0957 | 0.052 | 0.229 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 20.9433 | 16.3695 | [9.2977, 21.3048] | 4.1372 | 0.429 | 0.890 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.5815 | -0.8031 | [-0.8121, -0.7605] | 0.1923 | 0.010 | 0.043 | fail |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1140 | 0.1056 | [0.0891, 0.1365] | 0.0124 | 0.957 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.6901 | 0.4913 | [0.4802, 0.5416] | 0.2494 | 0.257 | 0.757 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7495 | 0.7635 | [0.7430, 0.7778] | 0.0244 | 0.729 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.6440 | 0.6006 | [0.4843, 0.6705] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5156] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 1.8908 | 1.8240 | [1.7650, 2.3997] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 10.0624 | 5.7607 | [4.4581, 7.9923] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 25.9778 | 11.4449 | [7.1511, 16.2347] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 2 | 3 | 0.7382 | 0.8050 | [0.6997, 0.8095] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 3 | 0.5233 | 0.6528 | [0.3812, 0.6731] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 3 | 0.2109 | 0.2947 | [0.1479, 0.4723] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 3 | 0.1316 | 0.1989 | [0.0983, 0.2684] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 3 | 0.0963 | 0.1405 | [0.0651, 0.1584] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 3 | 0.1201 | 0.0821 | [0.0780, 0.2271] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 3 | 9.0407 | 5.2110 | [4.0064, 7.7865] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 3 | -0.5749 | -0.7778 | [-0.8050, -0.7610] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1466 | 0.1268 | [0.1194, 0.1495] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.6117 | 0.4817 | [0.3970, 0.6354] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5841 | 0.6170 | [0.5598, 0.6203] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 3 | 0.5196 | 0.4801 | [0.3972, 0.6002] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 3 | 0.2669 | 0.4624 | [0.0462, 0.7083] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 3 | 1.8227 | 1.9478 | [1.8595, 2.1811] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 3 | 5.6892 | 4.4140 | [4.1871, 9.2064] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 3 | 12.8770 | 8.3237 | [7.4534, 26.5430] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.9565 | 0.7635 | [0.7191, 0.8127] | 0.1932 | 0.029 | 0.143 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.8082 | 0.5694 | [0.5234, 0.6114] | 0.2642 | 0.029 | 0.143 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.4413 | 0.3028 | [0.2455, 0.4108] | 0.1362 | 0.086 | 0.400 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2839 | 0.2140 | [0.1684, 0.3040] | 0.0637 | 0.171 | 0.671 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2243 | 0.1678 | [0.1314, 0.2215] | 0.0578 | 0.143 | 0.629 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.3077 | 0.1301 | [0.0988, 0.1591] | 0.1718 | 0.029 | 0.143 | pass |
| H3K14ac | gc_slope | 4 | 4 | 22.0712 | 15.9194 | [7.8578, 22.1388] | 7.2464 | 0.200 | 0.743 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.6527 | -0.8954 | [-1.0258, -0.7775] | 0.2626 | 0.086 | 0.400 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1192 | 0.0640 | [0.0488, 0.0907] | 0.0461 | 0.114 | 0.529 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.7761 | 0.2203 | [0.1918, 0.3267] | 0.5063 | 0.029 | 0.143 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7549 | 0.7715 | [0.6076, 0.8013] | 0.0540 | 0.800 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.6682 | 0.6365 | [0.5604, 0.6592] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 1.6723 | 2.3192 | [1.9089, 2.5785] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 11.1907 | 6.5027 | [4.8974, 7.2910] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 40.5775 | 13.7173 | [9.6638, 17.2732] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 5 | 0.9253 | 0.7683 | [0.6775, 0.8510] | 0.1674 | 0.016 | 0.111 | pass |
| H3K18ac | acf_100bp | 4 | 5 | 0.7922 | 0.4991 | [0.4120, 0.7217] | 0.2399 | 0.032 | 0.198 | pass |
| H3K18ac | acf_1kb | 4 | 5 | 0.3759 | 0.2525 | [0.2036, 0.5281] | 0.1270 | 0.127 | 0.556 | pass |
| H3K18ac | acf_10kb | 4 | 5 | 0.2495 | 0.1807 | [0.1270, 0.3376] | 0.0745 | 0.167 | 0.667 | pass |
| H3K18ac | acf_100kb | 4 | 5 | 0.1962 | 0.1423 | [0.0830, 0.2122] | 0.0516 | 0.159 | 0.659 | pass |
| H3K18ac | top1_share | 4 | 5 | 0.2050 | 0.0976 | [0.0949, 0.2326] | 0.0623 | 0.183 | 0.690 | pass |
| H3K18ac | gc_slope | 4 | 5 | 16.1292 | 11.2160 | [6.8235, 20.4627] | 3.5469 | 0.452 | 0.976 | pass |
| H3K18ac | map_slope | 4 | 5 | -0.5311 | -0.8414 | [-1.0273, -0.7459] | 0.3129 | 0.056 | 0.294 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 5 | 0.0898 | 0.0783 | [0.0597, 0.1352] | 0.0187 | 0.381 | 0.952 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 5 | 0.5639 | 0.3696 | [0.2732, 0.9621] | 0.1843 | 0.294 | 0.865 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.7048 | 0.7001 | [0.4802, 0.7763] | 0.0619 | 0.865 | 1.000 | pass |
| H3K18ac | zero_frac | 4 | 5 | 0.5875 | 0.6218 | [0.5675, 0.7110] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 5 | 2.0879 | 1.8885 | [1.5763, 2.6242] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 5 | 8.3257 | 5.4001 | [4.8114, 10.6288] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 5 | 24.5708 | 9.4813 | [9.0887, 26.1838] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.8682 | 0.5036 | [0.4974, 0.5315] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.6367 | 0.3893 | [0.3125, 0.3934] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.3150 | 0.1857 | [0.1508, 0.2614] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.2071 | 0.1416 | [0.1144, 0.1895] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1680 | 0.1160 | [0.0925, 0.1374] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.2188 | 0.1246 | [0.0985, 0.1649] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 15.9487 | 15.1786 | [7.3064, 20.0849] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.4591 | -0.8379 | [-1.1220, -0.5588] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1061 | 0.0807 | [0.0793, 0.1351] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.6728 | 0.3500 | [0.2565, 0.3713] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.7029 | 0.6626 | [0.5337, 0.6785] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.7114 | 0.7846 | [0.6964, 0.7887] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.1225 | 2.3023 | [2.1844, 2.8252] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 9.5059 | 6.9068 | [5.8806, 8.5073] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 24.4582 | 11.5113 | [8.9361, 16.7843] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.6541 | 0.5770 | [0.3217, 0.7944] | 0.1062 | 0.032 | 0.182 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3928 | 0.4636 | [0.2732, 0.7140] | 0.0348 | 0.936 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1871 | 0.2008 | [0.1261, 0.4989] | 0.0580 | 0.313 | 0.890 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0873 | 0.1142 | [0.0669, 0.2041] | 0.0255 | 0.190 | 0.704 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0645 | 0.0822 | [0.0344, 0.1112] | 0.0115 | 0.442 | 0.965 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1856 | 0.1781 | [0.0791, 0.4851] | 0.0382 | 0.438 | 0.965 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.2294 | 5.4130 | [0.1596, 10.3442] | 1.8546 | 0.056 | 0.293 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6600 | -0.7039 | [-0.9252, -0.5250] | 0.0582 | 0.178 | 0.679 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1342 | 0.1388 | [0.1135, 0.1931] | 0.0067 | 0.883 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3698 | 0.4140 | [0.2940, 1.0461] | 0.1222 | 0.321 | 0.897 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4694 | 0.5116 | [0.4052, 0.5777] | 0.0278 | 0.086 | 0.405 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7118 | 0.5941 | [0.4332, 0.7888] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.7263] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0091 | 1.6194 | [1.2160, 2.5959] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.9896 | 6.8687 | [3.7573, 10.9551] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 24.3396 | 22.6722 | [8.0340, 69.4420] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.6285 | 0.3609 | [0.2469, 0.6535] | 0.2130 | 0.001 | 0.009 | fail |
| H3K27me3 | acf_100bp | 36 | 10 | 0.4753 | 0.2573 | [0.1523, 0.5759] | 0.1886 | 0.006 | 0.034 | fail |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1759 | 0.1397 | [0.0599, 0.3988] | 0.0652 | 0.373 | 0.905 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1232 | 0.0917 | [0.0420, 0.3046] | 0.0358 | 0.560 | 0.985 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0826 | 0.0584 | [0.0240, 0.1930] | 0.0241 | 0.523 | 0.978 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1223 | 0.1060 | [0.0733, 0.1950] | 0.0134 | 0.675 | 0.999 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.4164 | 7.6377 | [1.0318, 12.1489] | 1.4721 | 0.521 | 0.978 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6341 | -0.7235 | [-1.0005, -0.5757] | 0.1032 | 0.022 | 0.114 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0941 | 0.0864 | [0.0672, 0.1881] | 0.0135 | 0.278 | 0.808 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.3112 | 0.1636 | [0.1299, 0.8559] | 0.1571 | 0.191 | 0.655 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5773 | 0.5703 | [0.5008, 0.6710] | 0.0299 | 0.490 | 0.967 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6895 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.1487 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.1332 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 12.6302 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.5985 | 0.4455 | [0.2112, 0.6241] | 0.1615 | 0.016 | 0.087 | fail |
| H3K36me3 | acf_100bp | 36 | 15 | 0.4172 | 0.3160 | [0.1689, 0.5547] | 0.1511 | 0.051 | 0.251 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1766 | 0.1963 | [0.0793, 0.4498] | 0.1007 | 0.156 | 0.592 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1329 | 0.1488 | [0.0584, 0.3458] | 0.0652 | 0.226 | 0.751 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0702 | 0.0788 | [0.0309, 0.1603] | 0.0279 | 0.234 | 0.765 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1384 | 0.1315 | [0.0775, 0.2098] | 0.0155 | 0.466 | 0.966 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 5.4453 | 6.8890 | [-0.6191, 10.6283] | 1.7584 | 0.074 | 0.343 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6323 | -0.7586 | [-0.9690, -0.5770] | 0.1096 | 0.003 | 0.017 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1002 | 0.0914 | [0.0728, 0.1917] | 0.0100 | 0.668 | 0.998 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3291 | 0.3474 | [0.2484, 0.7364] | 0.2567 | 0.063 | 0.300 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5229 | 0.5736 | [0.4500, 0.6239] | 0.0520 | 0.017 | 0.093 | fail |
| H3K36me3 | zero_frac | 36 | 15 | 0.7688 | 0.7520 | [0.6007, 0.8217] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.4168 | 2.3197 | [1.6475, 2.9668] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.5167 | 7.2509 | [3.9000, 11.3922] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 12.4522 | 12.7894 | [7.4448, 21.4834] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 4 | 0.8277 | 0.7546 | [0.6356, 0.8318] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 4 | 0.5964 | 0.6141 | [0.4826, 0.6911] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 4 | 0.3109 | 0.3222 | [0.2055, 0.5112] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 4 | 0.2120 | 0.2381 | [0.1575, 0.3389] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 4 | 0.1666 | 0.1670 | [0.1181, 0.2142] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 4 | 0.1682 | 0.1010 | [0.0600, 0.2297] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 4 | 14.3147 | 9.8544 | [8.2233, 14.8972] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 4 | -0.6278 | -0.7399 | [-1.0929, -0.6349] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1152 | 0.1545 | [0.1409, 0.1978] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4982 | 0.4734 | [0.4419, 1.0208] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7489 | 0.7726 | [0.5471, 0.7842] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 4 | 0.6372 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 4 | 0.0000 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 4 | 2.2469 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 4 | 7.5192 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 4 | 18.7874 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5522 | 0.3969 | [0.1306, 0.5998] | 0.1945 | 0.004 | 0.025 | fail |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4611 | 0.2877 | [0.1082, 0.5642] | 0.1503 | 0.032 | 0.162 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2490 | 0.1636 | [0.0523, 0.3919] | 0.0718 | 0.243 | 0.752 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1260 | 0.0798 | [0.0316, 0.2012] | 0.0389 | 0.184 | 0.638 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0870 | 0.0532 | [0.0136, 0.1330] | 0.0332 | 0.086 | 0.364 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1748 | 0.1779 | [0.0835, 0.3315] | 0.0291 | 0.193 | 0.662 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 7.6175 | 4.9152 | [-1.1036, 12.4301] | 1.8537 | 0.215 | 0.706 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6087 | -0.7754 | [-1.0502, -0.5318] | 0.1766 | 0.000 | 0.003 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0906 | 0.0740 | [0.0647, 0.1989] | 0.0187 | 0.056 | 0.257 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.6111 | 0.4639 | [0.3870, 0.8152] | 0.1402 | 0.246 | 0.757 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4948 | 0.4282 | [0.3761, 0.4830] | 0.0472 | 0.187 | 0.646 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7751 | 0.8269 | [0.6926, 0.8580] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.3035 | 2.5920 | [1.8806, 3.5516] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 8.9852 | 9.2929 | [4.9285, 13.7456] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 17.8136 | 17.9622 | [7.5833, 38.4887] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6610 | 0.3503 | [0.1576, 0.6216] | 0.2373 | 0.000 | 0.003 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4537 | 0.2742 | [0.1172, 0.5551] | 0.1773 | 0.003 | 0.025 | fail |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2428 | 0.1377 | [0.0305, 0.3204] | 0.0977 | 0.019 | 0.111 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0293 | 0.0212 | [0.0120, 0.0448] | 0.0051 | 0.085 | 0.385 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0311 | 0.0187 | [0.0056, 0.0374] | 0.0096 | 0.001 | 0.010 | fail |
| H3K4me3 | top1_share | 36 | 23 | 0.4869 | 0.3364 | [0.1073, 0.7617] | 0.1184 | 0.072 | 0.345 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 9.5351 | 6.7197 | [0.1475, 12.3057] | 3.9679 | 0.000 | 0.003 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5038 | -0.6131 | [-0.8002, -0.4020] | 0.0647 | 0.104 | 0.452 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1242 | 0.1392 | [0.0956, 0.1789] | 0.0158 | 0.139 | 0.566 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.9494 | 0.6033 | [0.4313, 1.3391] | 0.3403 | 0.003 | 0.025 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3295 | 0.3794 | [0.3015, 0.4519] | 0.0406 | 0.006 | 0.040 | fail |
| H3K4me3 | zero_frac | 36 | 23 | 0.8890 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.5770 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 8.7081 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 77.8090 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.5071 | 0.4201 | [0.2789, 0.5134] | 0.0957 | 0.668 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.2553 | 0.3279 | [0.1757, 0.3636] | 0.0849 | 0.808 | 1.000 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.0481 | 0.1336 | [0.0514, 0.1678] | 0.0422 | 0.703 | 1.000 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0350 | 0.0874 | [0.0338, 0.0995] | 0.0252 | 0.437 | 0.979 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0256 | 0.0570 | [0.0231, 0.0744] | 0.0171 | 0.629 | 1.000 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1403 | 0.1066 | [0.0833, 0.1984] | 0.0323 | 0.322 | 0.913 | pass |
| H3K56ac | gc_slope | 10 | 3 | 6.5838 | 5.4177 | [4.1212, 7.0244] | 2.2687 | 0.619 | 1.000 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.5849 | -0.7217 | [-1.1658, -0.5722] | 0.2006 | 0.161 | 0.678 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1121 | 0.1596 | [0.1398, 0.1855] | 0.0427 | 0.266 | 0.871 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.2395 | 0.3889 | [0.3160, 0.4771] | 0.1461 | 0.524 | 0.993 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.5510 | 0.5818 | [0.5126, 0.5948] | 0.0370 | 0.920 | 1.000 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.7951 | 0.7549 | [0.6362, 0.8136] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 2.6182 | 2.5307 | [2.3893, 2.7694] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 7.5944 | 5.0614 | [4.7787, 8.0550] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 13.3279 | 9.4945 | [7.7823, 23.5962] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8509 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.6932 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.4326 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.3147 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2246 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1627 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 15.5496 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6691 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1189 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.6270 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7224 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.6051 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.3003 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 8.0590 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 16.8548 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6911 | 0.7226 | [0.6019, 0.8307] | 0.0707 | 0.833 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5466 | 0.5448 | [0.5312, 0.7475] | 0.0733 | 0.651 | 1.000 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2775 | 0.3798 | [0.2637, 0.6516] | 0.1225 | 0.516 | 1.000 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.2011 | 0.2538 | [0.1932, 0.5003] | 0.1040 | 0.397 | 0.976 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.1075 | 0.1430 | [0.0750, 0.1951] | 0.0283 | 0.730 | 1.000 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.1181 | 0.1728 | [0.0809, 0.2868] | 0.0524 | 0.524 | 1.000 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 6.0415 | 5.0402 | [-0.5450, 16.1752] | 4.7416 | 0.302 | 0.960 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6557 | -0.7698 | [-0.9396, -0.6034] | 0.1052 | 0.270 | 0.937 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1122 | 0.1634 | [0.1302, 0.1801] | 0.0494 | 0.056 | 0.286 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4117 | 0.7042 | [0.5557, 0.7681] | 0.2343 | 0.262 | 0.929 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5869 | 0.5580 | [0.4489, 0.6107] | 0.0611 | 0.579 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.5564 | 0.6241 | [0.3806, 0.7157] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.6117] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 2.0340 | 1.7130 | [1.4678, 1.8897] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 6.0501 | 6.3395 | [4.0307, 13.6685] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 12.0809 | 20.9204 | [8.2454, 30.8355] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.7197 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.5649 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.2940 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.1596 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.1322 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.2834 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 12.1625 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.6294 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.1012 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.3983 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6270 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.6884 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 1.7866 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 7.1463 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 46.3939 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.4787 | 0.3677 | [0.2042, 0.6605] | 0.1488 | 0.006 | 0.050 | fail |
| H3K9me3 | acf_100bp | 36 | 13 | 0.3452 | 0.2544 | [0.1236, 0.5431] | 0.0968 | 0.065 | 0.380 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0803 | 0.1151 | [0.0551, 0.2241] | 0.0473 | 0.177 | 0.710 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0370 | 0.0662 | [0.0372, 0.1197] | 0.0221 | 0.053 | 0.325 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0194 | 0.0440 | [0.0205, 0.0685] | 0.0178 | 0.010 | 0.078 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0990 | 0.0941 | [0.0563, 0.1233] | 0.0133 | 0.186 | 0.728 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -1.0429 | 0.2139 | [-3.2462, 10.0358] | 3.2348 | 0.002 | 0.019 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5814 | -0.5230 | [-0.7395, -0.3403] | 0.0466 | 0.481 | 0.987 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1206 | 0.1362 | [0.1118, 0.1844] | 0.0213 | 0.136 | 0.619 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1859 | 0.1982 | [0.1624, 0.2946] | 0.1387 | 0.105 | 0.518 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4205 | 0.4771 | [0.3559, 0.5414] | 0.0483 | 0.092 | 0.478 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6992 | 0.6489 | [0.4746, 0.7431] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8636] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.1819 | 1.9506 | [1.6092, 2.8286] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.4780 | 4.9180 | [3.3000, 6.0878] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 9.0913 | 8.6600 | [4.8225, 13.6297] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.8390 | 0.6818 | [0.5391, 0.7985] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6529 | 0.5703 | [0.3057, 0.6705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2295 | 0.2042 | [0.1502, 0.4765] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1464 | 0.1503 | [0.0900, 0.3076] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1080 | 0.1158 | [0.0604, 0.1973] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1248 | 0.0952 | [0.0708, 0.2292] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 8.9701 | 8.0607 | [5.6701, 8.2066] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6119 | -0.8749 | [-1.2002, -0.6490] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1145 | 0.1764 | [0.1425, 0.1781] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.3640 | 0.5982 | [0.5923, 1.0614] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6462 | 0.6271 | [0.4840, 0.6272] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6144 | 0.6161 | [0.4469, 0.7153] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5074] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.1752 | 1.8474 | [1.7069, 2.3349] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.0790 | 4.7780 | [4.0295, 9.6224] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 13.0878 | 9.5561 | [6.5369, 26.7268] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 5 | 0.6483 | 0.3229 | [0.2850, 0.4399] | 0.2879 | 0.005 | 0.032 | fail |
| H4K8ac | acf_100bp | 12 | 5 | 0.5054 | 0.2479 | [0.1858, 0.2752] | 0.2615 | 0.008 | 0.048 | fail |
| H4K8ac | acf_1kb | 12 | 5 | 0.2341 | 0.1006 | [0.0662, 0.1270] | 0.1395 | 0.011 | 0.067 | fail |
| H4K8ac | acf_10kb | 12 | 5 | 0.1525 | 0.0689 | [0.0499, 0.0830] | 0.0865 | 0.014 | 0.079 | fail |
| H4K8ac | acf_100kb | 12 | 5 | 0.1202 | 0.0539 | [0.0387, 0.0674] | 0.0689 | 0.011 | 0.067 | fail |
| H4K8ac | top1_share | 12 | 5 | 0.3019 | 0.1881 | [0.1087, 0.1978] | 0.1344 | 0.000 | 0.003 | fail |
| H4K8ac | gc_slope | 12 | 5 | 19.4531 | 18.4247 | [8.9249, 20.2711] | 5.0813 | 0.175 | 0.651 | pass |
| H4K8ac | map_slope | 12 | 5 | -0.5431 | -0.6753 | [-0.8800, -0.6134] | 0.1560 | 0.040 | 0.211 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 5 | 0.0762 | 0.0475 | [0.0326, 0.1844] | 0.0481 | 0.008 | 0.048 | fail |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 5 | 0.6210 | 0.2965 | [0.2717, 0.5208] | 0.2469 | 0.071 | 0.343 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 5 | 0.6531 | 0.6823 | [0.6357, 0.6862] | 0.0424 | 0.424 | 0.955 | pass |
| H4K8ac | zero_frac | 12 | 5 | 0.8624 | 0.8787 | [0.7579, 0.8879] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 5 | 1.8809 | 4.6243 | [2.5271, 5.2271] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 5 | 12.6123 | 9.2486 | [6.6835, 10.4542] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 5 | 34.1480 | 18.9239 | [9.2106, 22.7782] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 3 | 0.8509 | 0.8084 | [0.6974, 0.9033] | 0.0639 | 0.643 | 1.000 | pass |
| H4K91ac | acf_100bp | 6 | 3 | 0.6729 | 0.5572 | [0.5568, 0.6745] | 0.0943 | 0.405 | 0.940 | pass |
| H4K91ac | acf_1kb | 6 | 3 | 0.2691 | 0.2786 | [0.2607, 0.4876] | 0.0496 | 0.595 | 1.000 | pass |
| H4K91ac | acf_10kb | 6 | 3 | 0.1886 | 0.2051 | [0.1812, 0.3188] | 0.0363 | 0.583 | 1.000 | pass |
| H4K91ac | acf_100kb | 6 | 3 | 0.1456 | 0.1571 | [0.1238, 0.1954] | 0.0095 | 0.917 | 1.000 | pass |
| H4K91ac | top1_share | 6 | 3 | 0.1399 | 0.1251 | [0.0820, 0.2510] | 0.0357 | 0.952 | 1.000 | pass |
| H4K91ac | gc_slope | 6 | 3 | 11.3818 | 9.5658 | [7.9217, 19.9642] | 2.6228 | 0.917 | 1.000 | pass |
| H4K91ac | map_slope | 6 | 3 | -0.5906 | -0.7095 | [-1.2321, -0.6758] | 0.2936 | 0.048 | 0.298 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 3 | 0.0992 | 0.1475 | [0.1240, 0.1725] | 0.0458 | 0.143 | 0.595 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 3 | 0.3404 | 0.7452 | [0.5582, 0.8341] | 0.2775 | 0.274 | 0.845 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 3 | 0.6889 | 0.6256 | [0.5430, 0.6454] | 0.0872 | 0.143 | 0.595 | pass |
| H4K91ac | zero_frac | 6 | 3 | 0.5971 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 3 | 2.1521 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 3 | 6.8373 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 3 | 15.1308 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1799 | 0.1044 | [0.0406, 0.2345] | 0.0807 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100bp | 36 | 35 | 0.1004 | 0.0604 | [0.0300, 0.1492] | 0.0457 | 0.002 | 0.018 | fail |
| chipseq-control | acf_1kb | 36 | 35 | 0.0088 | 0.0146 | [0.0097, 0.0465] | 0.0098 | 0.000 | 0.003 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0079 | 0.0109 | [0.0077, 0.0373] | 0.0075 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0035 | 0.0076 | [0.0041, 0.0289] | 0.0068 | 0.000 | 0.003 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.1412 | 0.1175 | [0.0894, 0.1594] | 0.0208 | 0.006 | 0.051 | fail |
| chipseq-control | gc_slope | 36 | 35 | 0.4893 | 0.3291 | [-2.8720, 8.0743] | 1.3398 | 0.066 | 0.416 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6402 | -0.7348 | [-0.9806, -0.4896] | 0.1047 | 0.001 | 0.007 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1042 | 0.0939 | [0.0788, 0.1398] | 0.0126 | 0.229 | 0.847 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1574 | 0.1668 | [0.1368, 0.2719] | 0.0477 | 0.334 | 0.937 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.3855 | 0.5201 | [0.4263, 0.5695] | 0.1219 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8562 | 0.8265 | [0.7736, 0.8844] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 4.2718 | 3.7627 | [2.7855, 5.8062] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 8.5088 | 6.8205 | [5.4403, 10.4429] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 12.7633 | 10.7171 | [8.3565, 14.5016] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.552 | 0.351 | 0.421 | 0.123 |
| DNase-seq | 0.397 | 0.325 | 0.673 | 0.208 |
| H2AFZ | 0.372 | 0.337 | 0.376 | 0.202 |
| H2AK5ac | 0.330 | 0.375 | 0.694 | 0.436 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.343 | 0.356 | 0.634 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 1.003 | 0.589 | 1.150 | 0.364 |
| H3K14ac | 0.156 | 0.193 | 0.513 | 0.245 |
| H3K18ac | 0.234 | 0.418 | 0.534 | 0.469 |
| H3K23ac | 0.405 | 0.241 | 0.745 | 0.139 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.595 | 0.550 | 0.716 | 0.543 |
| H3K27me3 | 0.489 | 0.450 | 0.629 | 0.432 |
| H3K36me3 | 0.562 | 0.445 | 0.990 | 0.473 |
| H3K4ac | 0.158 | 0.606 | 0.245 | 0.462 |
| H3K4me1 | 0.563 | 0.546 | 1.076 | 0.524 |
| H3K4me3 | 0.663 | 0.695 | 0.911 | 0.627 |
| H3K56ac | 0.460 | 0.509 | 0.479 | 0.258 |
| H3K79me1 | 0.367 | 0.281 | 0.974 | 0.403 |
| H3K79me2 | 0.536 | 0.615 | 0.528 | 0.613 |
| H3K9ac | 0.113 | 0.584 | 0.141 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.474 | 0.360 | 0.355 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.455 | 0.734 | 0.751 | 0.643 |
| H4K8ac | 0.194 | 0.286 | 0.572 | 0.302 |
| H4K91ac | 0.384 | 0.564 | 0.700 | 0.467 |
| chipseq-control | 0.073 | 0.166 | 0.046 | 0.117 |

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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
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
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (37 cells; relaxed axes {'read length': 175, 'run type': 173}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 0 of 32 all
Gate: fail
