# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r2/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r2/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 6 | 22.25 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 4 | 4 | 1 | 25.00 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.00 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | fail | pass | pass | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.25 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.00 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | fail | pass | pass | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K79me1 | no | 2 | 2 | 5 | 24.00 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.00 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.00 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.00 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | fail | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 22.00 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.9123 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.7205 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.3295 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.1341 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0937 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1704 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 6.4466 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.1478 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.1229 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.5010 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.5928 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.4194 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.1677 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7106 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 5.9744 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 21.5676 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.5940 | 0.4028 | [0.2647, 0.5419] | 0.2101 | 0.002 | 0.008 | fail |
| DNase-seq | acf_100bp | 20 | 16 | 0.4563 | 0.3432 | [0.2158, 0.4573] | 0.1958 | 0.002 | 0.011 | fail |
| DNase-seq | acf_1kb | 20 | 16 | 0.2301 | 0.1161 | [0.0639, 0.2271] | 0.1231 | 0.002 | 0.008 | fail |
| DNase-seq | acf_10kb | 20 | 16 | 0.1248 | 0.0471 | [0.0268, 0.1304] | 0.0621 | 0.002 | 0.011 | fail |
| DNase-seq | acf_100kb | 20 | 16 | 0.0980 | 0.0302 | [0.0154, 0.0899] | 0.0580 | 0.000 | 0.003 | fail |
| DNase-seq | top1_share | 20 | 16 | 0.2410 | 0.2144 | [0.1181, 0.3291] | 0.0471 | 0.241 | 0.665 | pass |
| DNase-seq | gc_slope | 20 | 16 | 9.3760 | 3.7957 | [1.0411, 5.9054] | 6.0927 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 20 | 16 | -0.6904 | -0.7119 | [-0.8916, -0.5461] | 0.0452 | 0.497 | 0.938 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0687 | 0.0538 | [0.0339, 0.1038] | 0.0189 | 0.062 | 0.240 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.3512 | 0.2253 | [0.1650, 0.3225] | 0.4194 | 0.001 | 0.005 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.5951 | 0.5983 | [0.5363, 0.6552] | 0.0457 | 0.052 | 0.202 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.7223 | 0.7193 | [0.6890, 0.7937] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.6134 | 1.6793 | [1.5973, 1.9233] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 7.6479 | 6.7171 | [5.0979, 9.9904] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 33.9243 | 29.8987 | [13.5944, 51.9824] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 6 | 0.5125 | 0.3592 | [0.2309, 0.5575] | 0.1464 | 0.255 | 0.882 | pass |
| H2AFZ | acf_100bp | 6 | 6 | 0.3389 | 0.2691 | [0.1573, 0.3461] | 0.0869 | 0.342 | 0.953 | pass |
| H2AFZ | acf_1kb | 6 | 6 | 0.1051 | 0.1148 | [0.0366, 0.1897] | 0.0274 | 0.844 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 6 | 0.0428 | 0.0555 | [0.0231, 0.1148] | 0.0125 | 0.896 | 1.000 | pass |
| H2AFZ | acf_100kb | 6 | 6 | 0.0288 | 0.0332 | [0.0130, 0.0794] | 0.0086 | 0.688 | 1.000 | pass |
| H2AFZ | top1_share | 6 | 6 | 0.1751 | 0.1514 | [0.1225, 0.1986] | 0.0558 | 0.223 | 0.855 | pass |
| H2AFZ | gc_slope | 6 | 6 | 7.2008 | 3.3422 | [0.7329, 17.5160] | 4.0710 | 0.351 | 0.957 | pass |
| H2AFZ | map_slope | 6 | 6 | -0.6886 | -0.7507 | [-0.8854, -0.6591] | 0.0933 | 0.154 | 0.703 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 6 | 0.0805 | 0.0688 | [0.0601, 0.1510] | 0.0189 | 0.740 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 6 | 0.3742 | 0.4427 | [0.3538, 0.5643] | 0.1329 | 0.361 | 0.960 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 6 | 0.4830 | 0.4405 | [0.3454, 0.4962] | 0.0511 | 0.088 | 0.486 | pass |
| H2AFZ | zero_frac | 6 | 6 | 0.8208 | 0.8088 | [0.7210, 0.8389] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 6 | 2.5765 | 2.8909 | [1.9113, 3.3568] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 6 | 8.9201 | 7.1354 | [5.4743, 10.1113] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 6 | 18.8771 | 15.3970 | [12.7807, 23.7054] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.9618 | 0.7785 | [0.6328, 0.8759] | 0.1724 | 0.057 | 0.286 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.8508 | 0.6474 | [0.4996, 0.6824] | 0.1754 | 0.229 | 0.786 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.5121 | 0.3624 | [0.3093, 0.4909] | 0.1240 | 0.371 | 0.886 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.3531 | 0.2737 | [0.2448, 0.3739] | 0.0656 | 0.486 | 1.000 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.2687 | 0.2043 | [0.1700, 0.2551] | 0.0572 | 0.314 | 0.886 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.2082 | 0.1037 | [0.0668, 0.1845] | 0.0704 | 0.200 | 0.686 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 18.6060 | 11.3308 | [9.2104, 18.6663] | 5.0891 | 0.371 | 0.886 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6013 | -0.8121 | [-1.0904, -0.6118] | 0.2469 | 0.171 | 0.657 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1102 | 0.1151 | [0.0920, 0.1287] | 0.0082 | 0.986 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.8351 | 0.3836 | [0.3646, 0.8480] | 0.2892 | 0.429 | 0.929 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7620 | 0.8021 | [0.6724, 0.8159] | 0.0531 | 0.329 | 0.886 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.5443 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0105 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.0082 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 9.4211 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 22.6149 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.9332 | 0.8116 | [0.7674, 0.8841] | 0.0733 | 0.210 | 0.662 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.7886 | 0.6077 | [0.4825, 0.6301] | 0.1570 | 0.057 | 0.210 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.4375 | 0.3097 | [0.2198, 0.3585] | 0.1021 | 0.100 | 0.357 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2934 | 0.2151 | [0.1634, 0.2680] | 0.0567 | 0.119 | 0.400 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.2210 | 0.1466 | [0.1196, 0.1898] | 0.0561 | 0.038 | 0.157 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.2241 | 0.1081 | [0.0752, 0.1537] | 0.0923 | 0.029 | 0.129 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 22.4674 | 16.3289 | [9.2889, 21.2386] | 4.2558 | 0.262 | 0.752 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6404 | -0.8045 | [-0.8245, -0.7573] | 0.1591 | 0.019 | 0.090 | fail |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1175 | 0.1060 | [0.0924, 0.1312] | 0.0103 | 0.938 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.6486 | 0.4904 | [0.4784, 0.5400] | 0.1871 | 0.314 | 0.819 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7780 | 0.7663 | [0.7471, 0.7812] | 0.0159 | 0.938 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.5932 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 1.9044 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 9.9154 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 25.3918 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 8 | 3 | 0.6297 | 0.6106 | [0.3308, 0.7256] | 0.0678 | 0.964 | 1.000 | pass |
| H2BK15ac | acf_100bp | 8 | 3 | 0.3701 | 0.3449 | [0.1819, 0.5116] | 0.0623 | 0.885 | 1.000 | pass |
| H2BK15ac | acf_1kb | 8 | 3 | 0.1953 | 0.1770 | [0.0896, 0.3685] | 0.0328 | 0.891 | 1.000 | pass |
| H2BK15ac | acf_10kb | 8 | 3 | 0.1321 | 0.1313 | [0.0677, 0.2695] | 0.0309 | 0.794 | 1.000 | pass |
| H2BK15ac | acf_100kb | 8 | 3 | 0.0886 | 0.0966 | [0.0457, 0.1752] | 0.0200 | 0.818 | 1.000 | pass |
| H2BK15ac | top1_share | 8 | 3 | 0.1191 | 0.1497 | [0.1110, 0.1638] | 0.0162 | 0.691 | 1.000 | pass |
| H2BK15ac | gc_slope | 8 | 3 | 6.5724 | 7.1818 | [6.3701, 12.5439] | 1.5670 | 0.594 | 1.000 | pass |
| H2BK15ac | map_slope | 8 | 3 | -0.7702 | -0.9739 | [-1.0895, -0.5802] | 0.1901 | 0.103 | 0.442 | pass |
| H2BK15ac | w1_log1p_cpm_25bp | 8 | 3 | 0.0746 | 0.0791 | [0.0714, 0.0870] | 0.0202 | 0.618 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 8 | 3 | 0.3981 | 0.4867 | [0.4664, 0.6342] | 0.1243 | 0.764 | 1.000 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6567 | 0.5224 | [0.5183, 0.5275] | 0.1304 | 0.024 | 0.127 | pass |
| H2BK15ac | zero_frac | 8 | 3 | 0.7475 | 0.7582 | [0.7387, 0.7903] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 8 | 3 | 2.2477 | 2.3123 | [2.2544, 2.8625] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 8 | 3 | 6.2658 | 8.7710 | [7.1204, 8.9699] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 8 | 3 | 11.4539 | 13.4881 | [9.6732, 17.1365] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.9285 | 0.8474 | [0.8303, 0.9038] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.7427 | 0.6339 | [0.6034, 0.6760] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3944 | 0.3356 | [0.2841, 0.4596] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2571 | 0.2384 | [0.1957, 0.3429] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.2073 | 0.1866 | [0.1515, 0.2506] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.3508 | 0.1257 | [0.0938, 0.1552] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 19.6940 | 15.9545 | [7.8515, 22.1685] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.5857 | -0.8602 | [-0.9854, -0.7881] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1296 | 0.0554 | [0.0460, 0.0931] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.5702 | 0.2187 | [0.1900, 0.3258] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7418 | 0.7789 | [0.6128, 0.8083] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6731 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 1.4702 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 10.4517 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 49.7896 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.8631 | 0.7642 | [0.7533, 0.8359] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.6730 | 0.5788 | [0.4940, 0.6051] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.3541 | 0.2858 | [0.2393, 0.3953] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2456 | 0.2165 | [0.1829, 0.2989] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.2004 | 0.1792 | [0.1497, 0.2222] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1886 | 0.0978 | [0.0786, 0.1464] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 15.8659 | 15.1614 | [7.2998, 20.1412] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.5914 | -0.8620 | [-1.1682, -0.5813] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0818 | 0.0695 | [0.0684, 0.1062] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3061 | 0.3363 | [0.2478, 0.3595] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7950 | 0.6902 | [0.5566, 0.7066] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6292 | 0.6446 | [0.5268, 0.6460] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 1.9347 | 2.4262 | [1.8841, 2.8537] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 8.3837 | 5.8024 | [4.9474, 7.1464] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 21.4207 | 8.7037 | [6.8752, 15.6442] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4774 | 0.3721 | [0.1911, 0.6416] | 0.1101 | 0.067 | 0.325 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2832 | 0.3040 | [0.1646, 0.6021] | 0.0668 | 0.430 | 0.958 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1419 | 0.1391 | [0.0755, 0.4216] | 0.0427 | 0.547 | 0.987 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0662 | 0.0691 | [0.0374, 0.1642] | 0.0139 | 0.678 | 0.998 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0517 | 0.0485 | [0.0195, 0.0833] | 0.0144 | 0.248 | 0.788 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1868 | 0.1920 | [0.0923, 0.4931] | 0.0334 | 0.639 | 0.997 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.3467 | 5.4064 | [0.1553, 10.3434] | 2.4625 | 0.011 | 0.070 | fail |
| H3K27ac | map_slope | 36 | 17 | -0.6141 | -0.6929 | [-0.9479, -0.5193] | 0.0820 | 0.023 | 0.133 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1122 | 0.1264 | [0.0982, 0.1716] | 0.0123 | 0.451 | 0.967 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3187 | 0.4056 | [0.2948, 1.0774] | 0.1507 | 0.287 | 0.841 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4723 | 0.4669 | [0.3794, 0.5335] | 0.0188 | 0.497 | 0.979 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7790 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0831 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.2277 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 22.3168 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.3708 | 0.2411 | [0.1592, 0.5266] | 0.1088 | 0.111 | 0.467 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.2721 | 0.1724 | [0.0943, 0.4658] | 0.0835 | 0.233 | 0.747 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1314 | 0.0950 | [0.0366, 0.3220] | 0.0302 | 0.899 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0909 | 0.0644 | [0.0253, 0.2392] | 0.0208 | 0.885 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0589 | 0.0387 | [0.0138, 0.1503] | 0.0138 | 0.865 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1211 | 0.1306 | [0.0905, 0.2085] | 0.0107 | 0.914 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.4671 | 7.6518 | [1.0515, 12.1324] | 1.3655 | 0.685 | 0.998 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6974 | -0.7158 | [-1.0972, -0.5679] | 0.0962 | 0.087 | 0.390 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1021 | 0.0648 | [0.0455, 0.1799] | 0.0255 | 0.080 | 0.368 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2597 | 0.1609 | [0.1408, 0.8521] | 0.0720 | 0.725 | 0.999 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5693 | 0.5340 | [0.4566, 0.6105] | 0.0362 | 0.299 | 0.845 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7714 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.3526 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.8846 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 11.8034 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4019 | 0.3602 | [0.1599, 0.5432] | 0.1158 | 0.131 | 0.491 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3004 | 0.2576 | [0.1271, 0.4839] | 0.1188 | 0.134 | 0.500 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1536 | 0.1577 | [0.0593, 0.3925] | 0.0958 | 0.189 | 0.639 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1150 | 0.1201 | [0.0446, 0.3005] | 0.0634 | 0.254 | 0.761 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0619 | 0.0640 | [0.0233, 0.1346] | 0.0320 | 0.188 | 0.637 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1366 | 0.1458 | [0.0871, 0.2212] | 0.0150 | 0.568 | 0.986 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 5.5171 | 6.8795 | [-0.6294, 10.5935] | 1.1237 | 0.515 | 0.978 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6361 | -0.7520 | [-1.0024, -0.6229] | 0.1201 | 0.000 | 0.004 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0982 | 0.0819 | [0.0637, 0.1797] | 0.0136 | 0.492 | 0.970 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3718 | 0.3350 | [0.2605, 0.7367] | 0.1929 | 0.150 | 0.542 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5318 | 0.5367 | [0.4214, 0.5869] | 0.0190 | 0.719 | 0.999 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7739 | 0.8090 | [0.6915, 0.8640] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.3885 | 2.6938 | [1.8408, 4.0915] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.2785 | 8.1201 | [5.2796, 11.4156] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 13.4181 | 14.5266 | [8.7012, 21.8126] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.8355 | 0.7306 | [0.5817, 0.8498] | 0.0939 | 0.167 | 0.764 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.6389 | 0.5440 | [0.4449, 0.6546] | 0.0889 | 0.303 | 0.935 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.2997 | 0.2825 | [0.1853, 0.4772] | 0.0448 | 0.894 | 1.000 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.2147 | 0.2146 | [0.1391, 0.3152] | 0.0256 | 0.946 | 1.000 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.1664 | 0.1433 | [0.1068, 0.1983] | 0.0189 | 0.777 | 1.000 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.1377 | 0.1087 | [0.0624, 0.2260] | 0.0258 | 0.634 | 0.998 | pass |
| H3K4ac | gc_slope | 6 | 5 | 11.8012 | 10.6895 | [8.2802, 17.1274] | 2.3056 | 0.903 | 1.000 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.6799 | -0.7455 | [-1.0856, -0.6591] | 0.1724 | 0.145 | 0.714 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.1044 | 0.1281 | [0.1178, 0.1645] | 0.0265 | 0.442 | 0.994 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.3454 | 0.4232 | [0.3656, 0.8536] | 0.1249 | 0.515 | 0.996 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.7304 | 0.7650 | [0.5792, 0.7811] | 0.0464 | 0.563 | 0.998 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.6017 | 0.6174 | [0.3970, 0.7202] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.3818] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 2.0372 | 1.9833 | [1.9070, 2.3303] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 6.8037 | 5.7197 | [3.8592, 10.1490] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 15.0095 | 11.4395 | [5.6535, 26.0712] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5985 | 0.5221 | [0.2062, 0.7075] | 0.1108 | 0.148 | 0.568 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4843 | 0.3745 | [0.1705, 0.6544] | 0.0935 | 0.294 | 0.837 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2631 | 0.2144 | [0.0814, 0.4510] | 0.0710 | 0.312 | 0.859 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1614 | 0.1102 | [0.0507, 0.2483] | 0.0376 | 0.280 | 0.823 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.1129 | 0.0687 | [0.0215, 0.1667] | 0.0356 | 0.100 | 0.419 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1342 | 0.1524 | [0.0650, 0.3228] | 0.0340 | 0.141 | 0.545 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 7.2488 | 4.9159 | [-1.0937, 12.5227] | 1.9482 | 0.145 | 0.558 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6186 | -0.7655 | [-1.0206, -0.5195] | 0.1303 | 0.003 | 0.017 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0956 | 0.0984 | [0.0752, 0.2205] | 0.0114 | 0.581 | 0.990 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5244 | 0.4502 | [0.3754, 0.8002] | 0.1154 | 0.439 | 0.953 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5398 | 0.4577 | [0.4124, 0.5182] | 0.0754 | 0.022 | 0.107 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7196 | 0.7435 | [0.5474, 0.7999] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.1298 | 2.1022 | [1.2859, 2.6617] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.2198 | 8.4090 | [3.3797, 13.7925] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 13.5049 | 14.9863 | [5.6329, 36.4028] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.6583 | 0.7275 | [0.4030, 0.7973] | 0.1122 | 0.502 | 0.977 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5365 | 0.6290 | [0.3034, 0.7602] | 0.1041 | 0.723 | 1.000 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2919 | 0.3651 | [0.1534, 0.4863] | 0.0695 | 0.758 | 1.000 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.1033 | 0.1156 | [0.0582, 0.1361] | 0.0122 | 0.524 | 0.984 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0827 | 0.0662 | [0.0375, 0.0849] | 0.0139 | 0.416 | 0.949 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2970 | 0.3716 | [0.1949, 0.4960] | 0.0991 | 0.528 | 0.984 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 9.7214 | 7.5686 | [4.7683, 8.0330] | 3.9980 | 0.082 | 0.424 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5532 | -0.7362 | [-0.9337, -0.4463] | 0.1691 | 0.136 | 0.603 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1086 | 0.0970 | [0.0736, 0.1348] | 0.0180 | 0.679 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.7532 | 0.4078 | [0.3364, 0.7613] | 0.2690 | 0.286 | 0.872 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5151 | 0.4467 | [0.4312, 0.4648] | 0.0593 | 0.246 | 0.818 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7309 | 0.7738 | [0.6805, 0.8572] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.4191 | 1.4323 | [1.3231, 2.2511] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 8.6266 | 13.6137 | [8.1285, 15.9566] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 40.0281 | 43.1589 | [23.2498, 61.5429] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.5904 | 0.5010 | [0.2578, 0.7438] | 0.1206 | 0.024 | 0.152 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4554 | 0.4018 | [0.2066, 0.6318] | 0.1074 | 0.079 | 0.399 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2385 | 0.1931 | [0.0526, 0.3740] | 0.0662 | 0.126 | 0.552 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0438 | 0.0338 | [0.0195, 0.0730] | 0.0073 | 0.092 | 0.450 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0407 | 0.0279 | [0.0110, 0.0612] | 0.0105 | 0.009 | 0.064 | fail |
| H3K4me3 | top1_share | 36 | 23 | 0.3844 | 0.3311 | [0.0871, 0.7550] | 0.0609 | 0.506 | 0.983 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.2475 | 6.7022 | [0.1407, 12.3268] | 2.6948 | 0.011 | 0.077 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5216 | -0.5903 | [-0.8234, -0.4093] | 0.0751 | 0.081 | 0.406 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1462 | 0.1697 | [0.1177, 0.2083] | 0.0160 | 0.122 | 0.540 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4816 | 0.5599 | [0.4040, 1.2679] | 0.1238 | 0.388 | 0.943 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4482 | 0.4475 | [0.3497, 0.5215] | 0.0104 | 0.943 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7700 | 0.7530 | [0.5708, 0.9165] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.4958 | 1.8239 | [0.0000, 2.4800] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 5.7760 | 5.7721 | [3.7640, 8.5921] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 66.8799 | 49.7675 | [10.6450, 145.8023] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.7795 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.5360 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.2105 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.1215 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0951 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.1258 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 9.7149 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6179 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1080 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3311 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6397 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.6307 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.2544 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 5.8300 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 13.3693 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.9599 | 0.8138 | [0.7107, 0.8543] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.8664 | 0.5942 | [0.4675, 0.7121] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.5411 | 0.2983 | [0.1937, 0.5087] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.3887 | 0.2147 | [0.1523, 0.4310] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.2754 | 0.1387 | [0.1113, 0.2427] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.1905 | 0.0901 | [0.0725, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 17.0440 | 7.7708 | [6.5028, 17.5808] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.6100 | -0.7654 | [-0.9482, -0.6713] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.0988 | 0.1165 | [0.0958, 0.1493] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 0.8369 | 0.4395 | [0.3396, 0.5915] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.7122 | 0.6873 | [0.5978, 0.7150] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.5901 | 0.6205 | [0.4396, 0.6640] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.7282] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 2.0222 | 2.0821 | [1.8201, 2.2868] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 8.8296 | 5.2053 | [4.2292, 7.9182] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 20.4922 | 8.3285 | [6.7330, 18.4236] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6206 | 0.5070 | [0.4054, 0.6815] | 0.1502 | 0.421 | 0.992 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.3858 | 0.3728 | [0.3530, 0.6304] | 0.1316 | 0.476 | 0.992 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.1082 | 0.2716 | [0.1738, 0.5548] | 0.1380 | 0.405 | 0.992 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.0790 | 0.1770 | [0.1306, 0.4192] | 0.0888 | 0.452 | 0.992 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0446 | 0.0985 | [0.0500, 0.1505] | 0.0400 | 0.357 | 0.984 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0966 | 0.1779 | [0.0922, 0.2962] | 0.0517 | 0.516 | 0.992 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 5.1598 | 5.0136 | [-0.5306, 16.2250] | 3.3482 | 0.992 | 1.000 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.5968 | -0.7549 | [-0.8901, -0.5780] | 0.1089 | 0.302 | 0.952 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1254 | 0.1406 | [0.1126, 0.1949] | 0.0242 | 0.627 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5281 | 0.7131 | [0.5596, 0.7799] | 0.2362 | 0.698 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5838 | 0.5226 | [0.4261, 0.5814] | 0.0456 | 0.651 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.6752 | 0.7479 | [0.5786, 0.8143] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 2.4246 | 1.8440 | [1.4975, 2.4458] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 5.5005 | 7.3761 | [4.6129, 12.9985] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 9.5674 | 21.5430 | [9.2731, 31.8455] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.2919 | 0.2852 | [0.1501, 0.5327] | 0.1037 | 0.120 | 0.538 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.1984 | 0.1965 | [0.0913, 0.4394] | 0.0759 | 0.272 | 0.839 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0783 | 0.0908 | [0.0409, 0.1843] | 0.0649 | 0.104 | 0.483 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0299 | 0.0507 | [0.0264, 0.0976] | 0.0156 | 0.254 | 0.817 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0144 | 0.0296 | [0.0155, 0.0537] | 0.0129 | 0.060 | 0.312 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1049 | 0.1061 | [0.0660, 0.1337] | 0.0148 | 0.142 | 0.593 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.4088 | 0.2016 | [-3.2341, 10.0443] | 2.9169 | 0.006 | 0.046 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5722 | -0.5260 | [-0.7369, -0.3366] | 0.0486 | 0.404 | 0.951 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1047 | 0.1339 | [0.1100, 0.1941] | 0.0308 | 0.028 | 0.167 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1993 | 0.2127 | [0.1640, 0.3043] | 0.1788 | 0.073 | 0.368 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4596 | 0.4576 | [0.3321, 0.5168] | 0.0146 | 0.978 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7546 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.4613 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.4850 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 9.5252 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.8903 | 0.7970 | [0.6670, 0.8703] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.7362 | 0.6672 | [0.3745, 0.7293] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3658 | 0.2399 | [0.1838, 0.5202] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.2131 | 0.1763 | [0.1126, 0.3390] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1593 | 0.1345 | [0.0763, 0.2196] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1597 | 0.0892 | [0.0663, 0.2258] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 11.8995 | 8.0535 | [5.6794, 8.1976] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6247 | -0.9032 | [-1.1973, -0.6755] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1141 | 0.1647 | [0.1388, 0.1871] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5798 | 0.5983 | [0.5899, 1.0569] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6925 | 0.6358 | [0.4907, 0.6360] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.5109 | 0.5279 | [0.3661, 0.6615] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.2252 | 0.0000 | [0.0000, 0.3586] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 1.9218 | 1.9592 | [1.7179, 1.9890] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 7.1247 | 4.2276 | [3.6503, 9.8268] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 18.3443 | 9.3008 | [6.6679, 26.2035] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.8544 | 0.5968 | [0.5789, 0.8280] | 0.1537 | 0.057 | 0.291 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.6404 | 0.4490 | [0.3718, 0.5171] | 0.2069 | 0.020 | 0.121 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.3387 | 0.1955 | [0.1459, 0.2313] | 0.1346 | 0.009 | 0.059 | fail |
| H4K8ac | acf_10kb | 8 | 5 | 0.2201 | 0.1467 | [0.1042, 0.1611] | 0.0812 | 0.009 | 0.059 | fail |
| H4K8ac | acf_100kb | 8 | 5 | 0.1748 | 0.1094 | [0.0821, 0.1301] | 0.0665 | 0.009 | 0.055 | fail |
| H4K8ac | top1_share | 8 | 5 | 0.2505 | 0.1391 | [0.0773, 0.1611] | 0.1482 | 0.005 | 0.035 | fail |
| H4K8ac | gc_slope | 8 | 5 | 21.8762 | 18.3448 | [8.9693, 20.2260] | 4.8060 | 0.253 | 0.820 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.5674 | -0.7092 | [-0.7574, -0.6144] | 0.1173 | 0.102 | 0.464 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0857 | 0.0650 | [0.0480, 0.1776] | 0.0345 | 0.193 | 0.727 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.5730 | 0.2837 | [0.2612, 0.4613] | 0.2429 | 0.092 | 0.425 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.7408 | 0.7577 | [0.6893, 0.7622] | 0.0263 | 0.622 | 0.999 | pass |
| H4K8ac | zero_frac | 8 | 5 | 0.7606 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 2.0423 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 10.1838 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 30.1401 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.5924 | 0.3432 | [0.2573, 0.4976] | 0.2233 | 0.069 | 0.368 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.4635 | 0.2294 | [0.2030, 0.3832] | 0.1832 | 0.093 | 0.473 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.2143 | 0.1108 | [0.0777, 0.2725] | 0.0773 | 0.297 | 0.917 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1350 | 0.0752 | [0.0560, 0.1603] | 0.0460 | 0.285 | 0.901 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1003 | 0.0561 | [0.0410, 0.0931] | 0.0419 | 0.123 | 0.580 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1887 | 0.1523 | [0.1209, 0.2774] | 0.0441 | 0.190 | 0.749 | pass |
| H4K91ac | gc_slope | 8 | 4 | 16.3351 | 13.1327 | [7.9849, 20.3732] | 2.6196 | 0.679 | 0.996 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.6197 | -0.7455 | [-1.1259, -0.6622] | 0.1861 | 0.105 | 0.515 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0788 | 0.1005 | [0.0605, 0.1358] | 0.0193 | 0.519 | 0.986 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.4523 | 0.4875 | [0.3050, 0.8355] | 0.0906 | 0.735 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.6742 | 0.6521 | [0.4751, 0.6689] | 0.0557 | 0.329 | 0.937 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.8204 | 0.8464 | [0.7906, 0.8837] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.5601 | 3.7387 | [2.7778, 3.9501] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 9.7591 | 7.4775 | [5.5557, 11.2592] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 20.2600 | 13.1862 | [10.5808, 32.5956] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3257 | 0.3187 | [0.1365, 0.6829] | 0.0527 | 0.348 | 0.933 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.1958 | 0.1817 | [0.1048, 0.3945] | 0.0256 | 0.551 | 0.996 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0294 | 0.0490 | [0.0370, 0.1315] | 0.0330 | 0.000 | 0.004 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0238 | 0.0391 | [0.0294, 0.1006] | 0.0253 | 0.000 | 0.004 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0116 | 0.0237 | [0.0149, 0.0759] | 0.0206 | 0.000 | 0.004 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0696 | 0.0636 | [0.0505, 0.0832] | 0.0058 | 0.038 | 0.231 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.6066 | 0.3006 | [-2.8803, 8.0274] | 1.6639 | 0.006 | 0.045 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6624 | -0.7382 | [-0.9354, -0.4708] | 0.0747 | 0.010 | 0.072 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1291 | 0.1328 | [0.1092, 0.1757] | 0.0076 | 0.389 | 0.954 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1151 | 0.1482 | [0.1106, 0.2579] | 0.0505 | 0.002 | 0.017 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.6010 | 0.6686 | [0.5487, 0.7239] | 0.0498 | 0.001 | 0.013 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6220 | 0.5627 | [0.4378, 0.6853] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9702] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.0044 | 1.9469 | [1.5882, 2.8607] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 4.4249 | 3.8002 | [3.0089, 5.4507] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9437 | 5.8381 | [4.1545, 7.5384] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.838 | 0.429 | 0.604 | 0.142 |
| DNase-seq | 0.584 | 0.325 | 0.964 | 0.208 |
| H2AFZ | 0.406 | 0.320 | 0.507 | 0.187 |
| H2AK5ac | 0.460 | 0.376 | 1.047 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.257 | 0.356 | 0.554 | 0.407 |
| H2BK15ac | 0.372 | 0.606 | 0.608 | 0.496 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.170 | 0.192 | 0.532 | 0.245 |
| H3K23ac | 0.128 | 0.239 | 0.230 | 0.142 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.586 | 0.550 | 0.824 | 0.544 |
| H3K27me3 | 0.522 | 0.451 | 0.565 | 0.435 |
| H3K36me3 | 0.634 | 0.444 | 0.968 | 0.472 |
| H3K4ac | 0.347 | 0.524 | 0.543 | 0.399 |
| H3K4me1 | 0.495 | 0.545 | 1.052 | 0.523 |
| H3K4me2 | 0.667 | 0.431 | 1.472 | 0.485 |
| H3K4me3 | 0.573 | 0.695 | 0.768 | 0.626 |
| H3K56ac | 0.147 | 0.510 | 0.192 | 0.262 |
| H3K79me1 | 0.011 | 0.267 | 0.047 | 0.357 |
| H3K79me2 | 0.677 | 0.615 | 1.275 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.496 | 0.361 | 0.435 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.428 | 0.734 | 0.753 | 0.643 |
| H4K8ac | 0.265 | 0.287 | 0.608 | 0.301 |
| H4K91ac | 0.231 | 0.549 | 0.486 | 0.407 |
| chipseq-control | 0.061 | 0.166 | 0.043 | 0.117 |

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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | nearest settings |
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
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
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
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (37 cells; relaxed axes {'depth': 2, 'read length': 172, 'run type': 171}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 1 of 8 high-weight; 7 of 30 all
Gate: fail
