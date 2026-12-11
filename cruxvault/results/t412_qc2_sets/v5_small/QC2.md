# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v5_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 4 | 24.25 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 22.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 6 | 21.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 4 | 24.50 | pass | not run | not run | fail | fail |
| H2AK9ac | no | 2 | 2 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 22.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 23.00 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.50 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 22.75 | pass | fail | pass | fail | fail |
| H3K27me3 | yes | 16 | 16 | 10 | 22.25 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 22.50 | pass | pass | pass | fail | fail |
| H3K4ac | no | 4 | 4 | 5 | 23.00 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 16 | 13 | 22.25 | pass | fail | pass | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 22.50 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 16 | 16 | 23 | 23.00 | pass | fail | fail | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 24.00 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 23.25 | pass | fail | pass | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 22.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 25.25 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 5 | 23.00 | pass | not run | not run | pass | fail |
| H4K91ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | pass | fail |
| chipseq-control | yes | 16 | 16 | 35 | 22.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 4 | 0.6228 | 0.4902 | [0.4498, 0.6506] | 0.1013 | 0.514 | 0.981 | pass |
| ATAC-seq | acf_100bp | 6 | 4 | 0.3272 | 0.4114 | [0.3258, 0.4592] | 0.0913 | 0.519 | 0.986 | pass |
| ATAC-seq | acf_1kb | 6 | 4 | 0.1021 | 0.1632 | [0.1181, 0.2152] | 0.0629 | 0.343 | 0.910 | pass |
| ATAC-seq | acf_10kb | 6 | 4 | 0.0500 | 0.0828 | [0.0570, 0.0977] | 0.0262 | 0.214 | 0.757 | pass |
| ATAC-seq | acf_100kb | 6 | 4 | 0.0311 | 0.0599 | [0.0299, 0.0693] | 0.0195 | 0.286 | 0.867 | pass |
| ATAC-seq | top1_share | 6 | 4 | 0.0894 | 0.1185 | [0.0786, 0.1888] | 0.0290 | 0.676 | 1.000 | pass |
| ATAC-seq | gc_slope | 6 | 4 | 3.4107 | 4.4988 | [3.2518, 5.0204] | 2.1650 | 0.324 | 0.890 | pass |
| ATAC-seq | map_slope | 6 | 4 | -0.3681 | 0.0211 | [-0.0496, 0.0664] | 0.3681 | 0.014 | 0.095 | fail |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 4 | 0.0797 | 0.0447 | [0.0439, 0.0751] | 0.0375 | 0.238 | 0.810 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 4 | 0.1777 | 0.1526 | [0.1227, 0.1888] | 0.1476 | 0.886 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 4 | 0.5284 | 0.7218 | [0.6895, 0.7480] | 0.1471 | 0.076 | 0.419 | pass |
| ATAC-seq | zero_frac | 6 | 4 | 0.5313 | 0.4771 | [0.4271, 0.4997] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 4 | 0.0000 | 0.7052 | [0.6954, 0.7469] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 4 | 1.7937 | 1.7951 | [1.4202, 2.1181] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 4 | 4.4168 | 4.3857 | [3.5876, 5.4546] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 4 | 9.4961 | 14.9732 | [8.7213, 26.1424] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.4361 | 0.3157 | [0.1920, 0.4362] | 0.1714 | 0.006 | 0.037 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.3294 | 0.2620 | [0.1545, 0.3706] | 0.1067 | 0.052 | 0.245 | pass |
| DNase-seq | acf_1kb | 10 | 16 | 0.1351 | 0.0880 | [0.0420, 0.1785] | 0.0550 | 0.066 | 0.298 | pass |
| DNase-seq | acf_10kb | 10 | 16 | 0.0706 | 0.0338 | [0.0186, 0.0967] | 0.0272 | 0.084 | 0.365 | pass |
| DNase-seq | acf_100kb | 10 | 16 | 0.0560 | 0.0197 | [0.0112, 0.0674] | 0.0269 | 0.018 | 0.092 | fail |
| DNase-seq | top1_share | 10 | 16 | 0.2192 | 0.2251 | [0.1347, 0.3362] | 0.0276 | 0.525 | 0.983 | pass |
| DNase-seq | gc_slope | 10 | 16 | 8.2924 | 3.7704 | [1.0412, 5.8825] | 4.6802 | 0.000 | 0.004 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.7263 | -0.7355 | [-0.8657, -0.5695] | 0.0357 | 0.669 | 0.999 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.0476 | 0.0421 | [0.0263, 0.0896] | 0.0064 | 0.598 | 0.995 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.3359 | 0.2305 | [0.1692, 0.3329] | 0.2973 | 0.003 | 0.023 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5024 | 0.5393 | [0.4800, 0.5892] | 0.0394 | 0.044 | 0.207 | pass |
| DNase-seq | zero_frac | 10 | 16 | 0.8229 | 0.8124 | [0.7948, 0.8624] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 2.7591 | 2.8224 | [2.6825, 3.2335] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 8.5014 | 8.3546 | [5.7242, 11.2095] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 28.3381 | 31.2780 | [14.3105, 51.5503] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 6 | 0.6703 | 0.2618 | [0.1547, 0.3769] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 6 | 0.4359 | 0.1873 | [0.1070, 0.2633] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 6 | 0.0913 | 0.0824 | [0.0238, 0.1429] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 6 | 0.0329 | 0.0377 | [0.0156, 0.0821] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 6 | 0.0238 | 0.0234 | [0.0076, 0.0556] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 6 | 0.3119 | 0.1761 | [0.1465, 0.2193] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 6 | 8.6999 | 3.3278 | [0.7299, 17.4524] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 6 | -0.6031 | -0.7379 | [-0.9233, -0.6535] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 6 | 0.0911 | 0.0569 | [0.0490, 0.1350] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 6 | 1.1225 | 0.4249 | [0.3574, 0.5828] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 6 | 0.3174 | 0.3692 | [0.3084, 0.4369] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 6 | 0.9093 | 0.8750 | [0.8159, 0.8936] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 6 | 1.9322 | 4.8781 | [3.2101, 5.6358] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 6 | 15.9908 | 9.7563 | [6.4201, 11.2715] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 6 | 35.2295 | 19.0473 | [14.9387, 24.2675] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.9222 | 0.7785 | [0.6328, 0.8759] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.7735 | 0.6474 | [0.4996, 0.6824] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.4253 | 0.3624 | [0.3093, 0.4909] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.3025 | 0.2737 | [0.2448, 0.3739] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.2294 | 0.2043 | [0.1700, 0.2551] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.1575 | 0.1037 | [0.0668, 0.1845] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 17.9804 | 11.3308 | [9.2104, 18.6663] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.5878 | -0.8121 | [-1.0904, -0.6118] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0992 | 0.1151 | [0.0920, 0.1287] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.6488 | 0.3836 | [0.3646, 0.8480] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7666 | 0.8021 | [0.6724, 0.8159] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.6143 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 2.2436 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 7.9043 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 16.3867 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.7312 | 0.4021 | [0.3084, 0.4866] | 0.3290 | 0.029 | 0.171 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.5585 | 0.3085 | [0.1972, 0.3423] | 0.2840 | 0.029 | 0.171 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.2536 | 0.1582 | [0.0885, 0.2057] | 0.0744 | 0.229 | 0.729 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.1691 | 0.1055 | [0.0641, 0.1492] | 0.0458 | 0.257 | 0.786 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1334 | 0.0692 | [0.0462, 0.1023] | 0.0461 | 0.229 | 0.729 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2229 | 0.1438 | [0.1103, 0.1864] | 0.0715 | 0.057 | 0.329 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 15.0843 | 16.3780 | [9.2508, 20.9918] | 3.2048 | 0.486 | 0.986 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.5628 | -0.8243 | [-0.8866, -0.7619] | 0.2530 | 0.029 | 0.171 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0704 | 0.0685 | [0.0491, 0.1245] | 0.0197 | 0.557 | 0.986 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.6274 | 0.5063 | [0.5042, 0.5728] | 0.1870 | 0.386 | 0.929 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6291 | 0.7023 | [0.6772, 0.7088] | 0.0958 | 0.186 | 0.614 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.8159 | 0.8136 | [0.7511, 0.8397] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.1239 | 2.8743 | [2.1524, 3.0585] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 10.4223 | 7.2530 | [5.9359, 9.1055] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 24.9422 | 14.2937 | [10.4360, 18.2111] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 6 | 4 | 0.8341 | 0.7574 | [0.6355, 0.9009] | 0.0786 | 0.590 | 0.995 | pass |
| H2BK5ac | acf_100bp | 6 | 4 | 0.5500 | 0.6242 | [0.3593, 0.7930] | 0.1134 | 0.643 | 0.995 | pass |
| H2BK5ac | acf_1kb | 6 | 4 | 0.2173 | 0.3153 | [0.1407, 0.4522] | 0.0723 | 0.752 | 1.000 | pass |
| H2BK5ac | acf_10kb | 6 | 4 | 0.1509 | 0.2228 | [0.0943, 0.2716] | 0.0447 | 0.714 | 1.000 | pass |
| H2BK5ac | acf_100kb | 6 | 4 | 0.1152 | 0.1405 | [0.0623, 0.2087] | 0.0281 | 0.895 | 1.000 | pass |
| H2BK5ac | top1_share | 6 | 4 | 0.1069 | 0.0819 | [0.0662, 0.2199] | 0.0299 | 0.567 | 0.986 | pass |
| H2BK5ac | gc_slope | 6 | 4 | 8.7334 | 6.6533 | [4.0715, 10.5776] | 4.4091 | 0.367 | 0.914 | pass |
| H2BK5ac | map_slope | 6 | 4 | -0.6386 | -0.7508 | [-0.7889, -0.5562] | 0.0976 | 0.271 | 0.800 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1051 | 0.1030 | [0.0959, 0.1531] | 0.0158 | 0.795 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3397 | 0.4428 | [0.2708, 0.5451] | 0.2447 | 0.452 | 0.952 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6130 | 0.6113 | [0.5548, 0.6664] | 0.0272 | 0.905 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 4 | 0.5760 | 0.4786 | [0.4050, 0.6302] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 4 | 0.0000 | 0.1930 | [0.0000, 0.5258] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 4 | 1.9909 | 1.7006 | [1.5621, 1.9026] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 4 | 5.9090 | 4.3892 | [3.9365, 9.2041] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 4 | 10.7236 | 8.0657 | [5.7735, 25.5546] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.7971 | 0.5287 | [0.4464, 0.5531] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.4678 | 0.3909 | [0.3249, 0.4259] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.2280 | 0.2092 | [0.1531, 0.2815] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1474 | 0.1439 | [0.1016, 0.1996] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1180 | 0.1115 | [0.0784, 0.1412] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2801 | 0.1493 | [0.1200, 0.1764] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 17.0133 | 15.9516 | [7.8767, 22.0811] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.5709 | -0.8813 | [-1.0772, -0.8380] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1131 | 0.0565 | [0.0441, 0.0736] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.5417 | 0.2289 | [0.2050, 0.3336] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6208 | 0.7375 | [0.5796, 0.7658] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.8411 | 0.7722 | [0.7361, 0.7951] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.0212 | 1.9672 | [1.8268, 2.1735] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 11.9025 | 7.8070 | [5.8183, 8.6942] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 35.1463 | 15.4844 | [11.6355, 19.2119] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.9546 | 0.6049 | [0.6010, 0.6517] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.7842 | 0.4641 | [0.3859, 0.4793] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.4310 | 0.2268 | [0.1867, 0.3158] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2831 | 0.1720 | [0.1413, 0.2330] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.2340 | 0.1409 | [0.1160, 0.1693] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1980 | 0.1118 | [0.0888, 0.1548] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 17.7923 | 15.1439 | [7.3198, 20.1287] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.5503 | -0.8751 | [-1.2187, -0.5969] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0991 | 0.0779 | [0.0771, 0.1274] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.6896 | 0.3423 | [0.2512, 0.3635] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7439 | 0.6767 | [0.5452, 0.6931] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6525 | 0.7316 | [0.6296, 0.7350] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.1241 | 3.0678 | [2.1445, 3.2313] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 8.9786 | 6.4989 | [5.2442, 7.5525] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 23.0274 | 9.7484 | [8.3258, 16.1605] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 16 | 17 | 0.6224 | 0.4155 | [0.2180, 0.6697] | 0.1924 | 0.008 | 0.055 | fail |
| H3K27ac | acf_100bp | 16 | 17 | 0.4206 | 0.3443 | [0.1884, 0.6273] | 0.0851 | 0.304 | 0.892 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.0847 | 0.1555 | [0.0849, 0.4406] | 0.0764 | 0.215 | 0.771 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0541 | 0.0783 | [0.0418, 0.1730] | 0.0257 | 0.310 | 0.900 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0425 | 0.0554 | [0.0223, 0.0879] | 0.0175 | 0.363 | 0.938 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.1345 | 0.1874 | [0.0884, 0.4915] | 0.0592 | 0.269 | 0.853 | pass |
| H3K27ac | gc_slope | 16 | 17 | 6.4458 | 5.4266 | [0.1576, 10.3490] | 2.3202 | 0.206 | 0.756 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.6427 | -0.6860 | [-0.9342, -0.5299] | 0.0626 | 0.289 | 0.877 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1349 | 0.1360 | [0.1030, 0.1788] | 0.0061 | 0.981 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.4689 | 0.4086 | [0.2900, 1.0674] | 0.2768 | 0.046 | 0.253 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.4044 | 0.4805 | [0.3889, 0.5465] | 0.0656 | 0.026 | 0.156 | pass |
| H3K27ac | zero_frac | 16 | 17 | 0.7859 | 0.7133 | [0.5946, 0.8552] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.0365 | 2.1499 | [1.3464, 2.5909] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 7.7434 | 6.9317 | [4.8011, 11.6688] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 12.5838 | 23.4858 | [9.3624, 69.5714] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.5658 | 0.2411 | [0.1592, 0.5266] | 0.2956 | 0.001 | 0.008 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.4078 | 0.1724 | [0.0943, 0.4658] | 0.2116 | 0.003 | 0.020 | fail |
| H3K27me3 | acf_1kb | 16 | 10 | 0.1500 | 0.0950 | [0.0366, 0.3220] | 0.0572 | 0.354 | 0.924 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.1019 | 0.0644 | [0.0253, 0.2392] | 0.0319 | 0.531 | 0.990 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.0686 | 0.0387 | [0.0138, 0.1503] | 0.0231 | 0.436 | 0.970 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1733 | 0.1306 | [0.0905, 0.2085] | 0.0324 | 0.087 | 0.431 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 9.4326 | 7.6518 | [1.0515, 12.1324] | 2.4529 | 0.200 | 0.739 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.6509 | -0.7158 | [-1.0972, -0.5679] | 0.1081 | 0.111 | 0.507 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.0705 | 0.0648 | [0.0455, 0.1799] | 0.0104 | 0.936 | 1.000 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.6849 | 0.1609 | [0.1408, 0.8521] | 0.3714 | 0.002 | 0.019 | fail |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5235 | 0.5340 | [0.4566, 0.6105] | 0.0453 | 0.338 | 0.911 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.8156 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.4613 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 8.8180 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 17.1588 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.4895 | 0.4081 | [0.1835, 0.5832] | 0.1521 | 0.062 | 0.293 | pass |
| H3K36me3 | acf_100bp | 16 | 15 | 0.3089 | 0.2878 | [0.1462, 0.5190] | 0.1166 | 0.185 | 0.662 | pass |
| H3K36me3 | acf_1kb | 16 | 15 | 0.1716 | 0.1759 | [0.0677, 0.4202] | 0.0984 | 0.242 | 0.772 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1257 | 0.1335 | [0.0527, 0.3234] | 0.0650 | 0.330 | 0.884 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0621 | 0.0711 | [0.0268, 0.1474] | 0.0293 | 0.293 | 0.846 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1703 | 0.1350 | [0.0802, 0.2149] | 0.0278 | 0.245 | 0.777 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 5.4902 | 6.8373 | [-0.6266, 10.6042] | 0.9143 | 0.941 | 1.000 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.7030 | -0.7650 | [-1.0495, -0.6008] | 0.0824 | 0.080 | 0.367 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.0985 | 0.0872 | [0.0704, 0.1867] | 0.0090 | 0.873 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.4888 | 0.3404 | [0.2527, 0.7441] | 0.3548 | 0.020 | 0.107 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.4996 | 0.5563 | [0.4381, 0.6063] | 0.0759 | 0.020 | 0.107 | pass |
| H3K36me3 | zero_frac | 16 | 15 | 0.8036 | 0.7813 | [0.6479, 0.8435] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.4371 | 2.3547 | [1.6724, 3.4454] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 8.7383 | 7.2961 | [4.6378, 11.1665] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 16.9825 | 14.1283 | [7.3073, 20.7832] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 5 | 0.7781 | 0.5196 | [0.3668, 0.6348] | 0.2807 | 0.016 | 0.119 | pass |
| H3K4ac | acf_100bp | 4 | 5 | 0.6313 | 0.3884 | [0.2825, 0.5132] | 0.2296 | 0.024 | 0.175 | pass |
| H3K4ac | acf_1kb | 4 | 5 | 0.2223 | 0.1854 | [0.1183, 0.3777] | 0.0433 | 0.643 | 1.000 | pass |
| H3K4ac | acf_10kb | 4 | 5 | 0.1459 | 0.1397 | [0.0878, 0.2383] | 0.0199 | 0.944 | 1.000 | pass |
| H3K4ac | acf_100kb | 4 | 5 | 0.1147 | 0.0980 | [0.0687, 0.1457] | 0.0263 | 0.587 | 1.000 | pass |
| H3K4ac | top1_share | 4 | 5 | 0.1411 | 0.1275 | [0.0765, 0.2381] | 0.0333 | 0.651 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 5 | 13.2292 | 10.7569 | [8.2924, 17.1863] | 3.7961 | 0.556 | 1.000 | pass |
| H3K4ac | map_slope | 4 | 5 | -0.6472 | -0.7443 | [-1.1183, -0.6303] | 0.1755 | 0.151 | 0.706 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 5 | 0.0912 | 0.1411 | [0.1011, 0.1803] | 0.0438 | 0.103 | 0.540 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 5 | 0.5234 | 0.4273 | [0.3760, 0.8730] | 0.1079 | 0.635 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.6839 | 0.7374 | [0.5575, 0.7493] | 0.0650 | 0.373 | 0.968 | pass |
| H3K4ac | zero_frac | 4 | 5 | 0.7334 | 0.7473 | [0.5745, 0.8121] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 5 | 2.5584 | 1.9107 | [1.6686, 1.9933] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 5 | 7.3871 | 7.6299 | [4.7866, 11.1659] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 5 | 14.4946 | 13.3523 | [6.9587, 27.1212] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.5979 | 0.3969 | [0.1306, 0.5998] | 0.1891 | 0.007 | 0.051 | fail |
| H3K4me1 | acf_100bp | 16 | 13 | 0.4023 | 0.2877 | [0.1082, 0.5642] | 0.0849 | 0.238 | 0.815 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.1161 | 0.1636 | [0.0523, 0.3919] | 0.0663 | 0.177 | 0.702 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.0693 | 0.0798 | [0.0316, 0.2012] | 0.0293 | 0.283 | 0.876 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0522 | 0.0532 | [0.0136, 0.1330] | 0.0136 | 0.711 | 1.000 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.1636 | 0.1779 | [0.0835, 0.3315] | 0.0344 | 0.252 | 0.834 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 5.8969 | 4.9152 | [-1.1036, 12.4301] | 1.1372 | 0.785 | 1.000 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.6655 | -0.7754 | [-1.0502, -0.5318] | 0.1420 | 0.020 | 0.132 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.0822 | 0.0740 | [0.0647, 0.1989] | 0.0161 | 0.392 | 0.963 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5462 | 0.4639 | [0.3870, 0.8152] | 0.0750 | 0.496 | 0.986 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.4103 | 0.4282 | [0.3761, 0.4830] | 0.0587 | 0.180 | 0.710 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.8225 | 0.8269 | [0.6926, 0.8580] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 2.5105 | 2.5920 | [1.8806, 3.5516] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 9.2627 | 9.2929 | [4.9285, 13.7456] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 15.5374 | 17.9622 | [7.5833, 38.4887] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.7967 | 0.6556 | [0.3344, 0.7211] | 0.1755 | 0.091 | 0.456 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5187 | 0.5684 | [0.2584, 0.6924] | 0.1426 | 0.416 | 0.970 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2759 | 0.3307 | [0.1326, 0.4497] | 0.0859 | 0.584 | 0.998 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0722 | 0.1001 | [0.0484, 0.1194] | 0.0242 | 0.333 | 0.919 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0583 | 0.0570 | [0.0288, 0.0742] | 0.0085 | 0.810 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.3654 | 0.3756 | [0.2046, 0.4984] | 0.0688 | 0.541 | 0.995 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 10.7202 | 7.5901 | [4.7743, 8.0295] | 3.4980 | 0.134 | 0.589 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6003 | -0.7773 | [-0.9233, -0.4631] | 0.1362 | 0.225 | 0.773 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.0834 | 0.0874 | [0.0650, 0.1256] | 0.0146 | 0.602 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6351 | 0.4219 | [0.3280, 0.7466] | 0.2999 | 0.142 | 0.602 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4595 | 0.4251 | [0.4003, 0.4499] | 0.0558 | 0.194 | 0.699 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.8594 | 0.8262 | [0.7437, 0.8862] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.1179 | 2.0247 | [1.8678, 3.1877] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 11.7880 | 13.7152 | [8.1104, 15.2780] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 48.9161 | 44.8199 | [24.3312, 62.6099] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.7350 | 0.5010 | [0.2578, 0.7438] | 0.2495 | 0.000 | 0.005 | fail |
| H3K4me3 | acf_100bp | 16 | 23 | 0.4904 | 0.4018 | [0.2066, 0.6318] | 0.1453 | 0.013 | 0.088 | fail |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1904 | 0.1931 | [0.0526, 0.3740] | 0.0454 | 0.430 | 0.973 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0415 | 0.0338 | [0.0195, 0.0730] | 0.0053 | 0.598 | 0.999 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0379 | 0.0279 | [0.0110, 0.0612] | 0.0074 | 0.187 | 0.739 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.3536 | 0.3311 | [0.0871, 0.7550] | 0.0311 | 0.981 | 1.000 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.4933 | 6.7022 | [0.1407, 12.3268] | 2.2610 | 0.127 | 0.580 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.5353 | -0.5903 | [-0.8234, -0.4093] | 0.0794 | 0.093 | 0.462 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1555 | 0.1697 | [0.1177, 0.2083] | 0.0122 | 0.488 | 0.990 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.7395 | 0.5599 | [0.4040, 1.2679] | 0.2603 | 0.020 | 0.129 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3357 | 0.4475 | [0.3497, 0.5215] | 0.0942 | 0.000 | 0.005 | fail |
| H3K4me3 | zero_frac | 16 | 23 | 0.7889 | 0.7530 | [0.5708, 0.9165] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 1.7447 | 1.8239 | [0.0000, 2.4800] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 6.9543 | 5.7721 | [3.7640, 8.5921] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 60.9173 | 49.7675 | [10.6450, 145.8023] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8335 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.6793 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.3012 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2338 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1627 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1086 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 9.9243 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.5770 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0969 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4457 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.6860 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5952 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.2168 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.0142 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 10.1199 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.9225 | 0.6136 | [0.4959, 0.7564] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.7708 | 0.4541 | [0.4411, 0.6884] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.5005 | 0.3203 | [0.2173, 0.6034] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.3496 | 0.2100 | [0.1617, 0.4594] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1409 | 0.1209 | [0.0606, 0.1740] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.2496 | 0.1746 | [0.0862, 0.2907] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 8.0579 | 5.0342 | [-0.5266, 16.1527] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.5535 | -0.7601 | [-0.9691, -0.5982] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1148 | 0.1548 | [0.1223, 0.1913] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.9627 | 0.7072 | [0.5574, 0.7726] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.5698 | 0.5423 | [0.4394, 0.5997] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.7680 | 0.6872 | [0.4811, 0.7693] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5916] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 1.9812 | 2.0409 | [1.3271, 2.5282] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 11.0184 | 6.5139 | [4.8057, 13.6597] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 27.4053 | 21.5329 | [8.2610, 30.6846] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 16 | 13 | 0.6316 | 0.4159 | [0.2396, 0.7311] | 0.1957 | 0.024 | 0.154 | pass |
| H3K9me3 | acf_100bp | 16 | 13 | 0.4348 | 0.2863 | [0.1434, 0.5993] | 0.1348 | 0.102 | 0.500 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0533 | 0.1293 | [0.0657, 0.2453] | 0.0738 | 0.095 | 0.476 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0300 | 0.0754 | [0.0416, 0.1337] | 0.0320 | 0.078 | 0.413 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0182 | 0.0491 | [0.0234, 0.0781] | 0.0217 | 0.058 | 0.336 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.1037 | 0.0889 | [0.0531, 0.1199] | 0.0211 | 0.010 | 0.074 | fail |
| H3K9me3 | gc_slope | 16 | 13 | -0.9141 | 0.1870 | [-3.2561, 10.0203] | 3.8121 | 0.011 | 0.076 | fail |
| H3K9me3 | map_slope | 16 | 13 | -0.6073 | -0.5243 | [-0.7527, -0.3373] | 0.0664 | 0.261 | 0.857 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.1240 | 0.1374 | [0.1125, 0.1749] | 0.0118 | 0.602 | 0.999 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.2564 | 0.1956 | [0.1637, 0.2957] | 0.2130 | 0.010 | 0.071 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3717 | 0.4892 | [0.3624, 0.5520] | 0.0855 | 0.041 | 0.251 | pass |
| H3K9me3 | zero_frac | 16 | 13 | 0.6957 | 0.6040 | [0.4192, 0.7103] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8572] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 2.2926 | 2.1167 | [1.5934, 2.8191] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 6.0739 | 4.9451 | [3.1975, 6.3735] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 9.7496 | 7.8965 | [4.5197, 13.4050] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 2 | 3 | 0.7934 | 0.9519 | [0.8744, 0.9603] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.3678 | 0.7967 | [0.4859, 0.8031] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.1469 | 0.2886 | [0.2409, 0.5729] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.1115 | 0.2126 | [0.1485, 0.3788] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.0789 | 0.1631 | [0.1013, 0.2468] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.0659 | 0.0825 | [0.0618, 0.2223] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 6.0077 | 8.0556 | [5.6790, 8.2056] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.7532 | -0.9262 | [-1.1725, -0.6731] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0829 | 0.1500 | [0.1310, 0.1985] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1500 | 0.6017 | [0.5905, 1.0547] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7036 | 0.6438 | [0.4971, 0.6451] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.4097 | 0.3938 | [0.2632, 0.5770] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.4947 | 0.4740 | [0.0474, 0.4997] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 1.9790 | 1.9416 | [1.6872, 2.0034] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 3.9580 | 4.0205 | [3.3882, 9.4887] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 5.9370 | 9.0462 | [6.2371, 26.0677] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 5 | 0.8001 | 0.5446 | [0.5239, 0.7572] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 5 | 0.6093 | 0.4098 | [0.3360, 0.4738] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 5 | 0.2784 | 0.1758 | [0.1303, 0.2099] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 5 | 0.1877 | 0.1320 | [0.0931, 0.1471] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 5 | 0.1504 | 0.0985 | [0.0734, 0.1182] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 5 | 0.2143 | 0.1465 | [0.0805, 0.1641] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 5 | 16.5779 | 18.2669 | [8.9466, 20.2012] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 5 | -0.4795 | -0.6812 | [-0.7781, -0.5976] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 5 | 0.0647 | 0.0634 | [0.0462, 0.1781] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 5 | 0.5315 | 0.2845 | [0.2651, 0.4673] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6727 | 0.7516 | [0.6838, 0.7537] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 5 | 0.7702 | 0.7721 | [0.5697, 0.7873] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 5 | 2.5500 | 1.9526 | [1.7491, 2.1974] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 5 | 8.9183 | 6.7455 | [4.5610, 7.9400] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 5 | 25.2156 | 13.9517 | [7.3730, 18.7685] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 4 | 0.8567 | 0.6736 | [0.5347, 0.7696] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 4 | 0.6066 | 0.4475 | [0.4232, 0.5738] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 4 | 0.2360 | 0.2098 | [0.1640, 0.4082] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 4 | 0.1584 | 0.1491 | [0.1197, 0.2619] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 4 | 0.1191 | 0.1099 | [0.0900, 0.1593] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 4 | 0.1397 | 0.1112 | [0.0849, 0.2507] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 4 | 11.9409 | 13.1793 | [8.0325, 20.3842] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 4 | -0.6868 | -0.7318 | [-1.1319, -0.6677] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0888 | 0.1375 | [0.0898, 0.1648] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3284 | 0.4468 | [0.2825, 0.7987] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6519 | 0.7229 | [0.5336, 0.7403] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 4 | 0.6682 | 0.6859 | [0.5706, 0.7713] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 4 | 2.7263 | 2.1875 | [1.4666, 2.7461] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 4 | 7.2678 | 5.9917 | [4.7234, 10.5358] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 4 | 14.5334 | 11.1764 | [7.6519, 29.3753] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 16 | 35 | 0.2620 | 0.1672 | [0.0673, 0.3701] | 0.1404 | 0.001 | 0.008 | fail |
| chipseq-control | acf_100bp | 16 | 35 | 0.1193 | 0.0955 | [0.0531, 0.2309] | 0.0890 | 0.008 | 0.054 | fail |
| chipseq-control | acf_1kb | 16 | 35 | 0.0161 | 0.0252 | [0.0185, 0.0749] | 0.0157 | 0.003 | 0.024 | fail |
| chipseq-control | acf_10kb | 16 | 35 | 0.0139 | 0.0201 | [0.0144, 0.0588] | 0.0115 | 0.006 | 0.041 | fail |
| chipseq-control | acf_100kb | 16 | 35 | 0.0073 | 0.0129 | [0.0071, 0.0433] | 0.0091 | 0.007 | 0.049 | fail |
| chipseq-control | top1_share | 16 | 35 | 0.1118 | 0.0867 | [0.0725, 0.1122] | 0.0278 | 0.000 | 0.003 | fail |
| chipseq-control | gc_slope | 16 | 35 | 1.5221 | 0.2922 | [-2.8827, 8.0285] | 1.0904 | 0.660 | 0.999 | pass |
| chipseq-control | map_slope | 16 | 35 | -0.6539 | -0.7205 | [-0.9137, -0.4723] | 0.0823 | 0.050 | 0.278 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 16 | 35 | 0.1281 | 0.1147 | [0.0959, 0.1688] | 0.0137 | 0.288 | 0.885 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 16 | 35 | 0.1444 | 0.1662 | [0.1144, 0.2539] | 0.1373 | 0.020 | 0.127 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 16 | 35 | 0.4549 | 0.6092 | [0.5007, 0.6599] | 0.1540 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 16 | 35 | 0.8007 | 0.7348 | [0.6529, 0.8162] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 16 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 16 | 35 | 2.8410 | 2.2993 | [1.6911, 3.4638] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 16 | 35 | 7.0664 | 5.0934 | [3.7246, 6.9276] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 16 | 35 | 10.1839 | 7.5970 | [5.7003, 10.8883] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.648 | 0.351 | 0.458 | 0.123 |
| DNase-seq | 0.457 | 0.324 | 0.688 | 0.208 |
| H2AFZ | 0.617 | 0.320 | 0.679 | 0.186 |
| H2AK5ac | 0.216 | 0.376 | 0.477 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.255 | 0.356 | 0.365 | 0.409 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.538 | 0.503 | 0.970 | 0.330 |
| H3K14ac | 0.395 | 0.194 | 0.752 | 0.249 |
| H3K23ac | 0.094 | 0.240 | 0.026 | 0.140 |
| H3K27ac | 0.798 | 0.551 | 0.928 | 0.544 |
| H3K27me3 | 0.468 | 0.451 | 0.569 | 0.435 |
| H3K36me3 | 0.804 | 0.446 | 1.144 | 0.473 |
| H3K4ac | 0.283 | 0.523 | 0.649 | 0.396 |
| H3K4me1 | 0.617 | 0.546 | 0.712 | 0.524 |
| H3K4me2 | 0.746 | 0.433 | 1.559 | 0.485 |
| H3K4me3 | 0.697 | 0.695 | 0.799 | 0.626 |
| H3K79me1 | 0.141 | 0.281 | 0.256 | 0.403 |
| H3K79me2 | 0.260 | 0.614 | 1.008 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.427 | 0.361 | 0.305 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.255 | 0.734 | 0.106 | 0.642 |
| H4K8ac | 0.321 | 0.288 | 0.569 | 0.301 |
| H4K91ac | 0.189 | 0.547 | 0.318 | 0.404 |
| chipseq-control | 0.118 | 0.167 | 0.075 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | nearest settings |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 101.0, Bing Ren, UCSD, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 50.0, Joseph Costello, UCSF, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 150.0, Bing Ren, UCSD, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 75.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 100.0, John Stamatoyannopoulos, UW, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bing Ren, UCSD, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 36.0, Bradley Bernstein, Broad, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 150.0, Joseph Costello, UCSF, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 150.0, Michael Snyder, Stanford, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me2, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 50.0, Bing Ren, UCSD, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 50.0, Peggy Farnham, USC, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Bing Ren, UCSD, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.
Nearest settings (D27): 0.443 of tracks gated against real tracks at the nearest settings (64 cells; relaxed axes {'depth': 2, 'read length': 53, 'run type': 61}).

Ungated share: 0.000 (89 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 0 of 27 all
Gate: incomplete
