# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/covfx_work/ablation/v5_no_enrich/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 23.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 3 | 25.00 | pass | not run | not run | fail | fail |
| H2AK9ac | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 22.50 | pass | pass | fail | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 6 | 4 | 21.75 | pass | fail | pass | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.00 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.50 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 23.00 | pass | fail | fail | fail | fail |
| H3K27me3 | yes | 16 | 16 | 10 | 23.25 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 23.25 | pass | fail | fail | fail | fail |
| H3K4ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 16 | 13 | 22.50 | pass | fail | pass | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 16 | 16 | 23 | 22.00 | pass | fail | fail | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 2 | 2 | 5 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 23.00 | pass | fail | pass | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 23.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | fail | fail |
| H4K91ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | fail | fail |
| chipseq-control | yes | 16 | 16 | 35 | 22.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 4 | 0.6356 | 0.5879 | [0.5639, 0.7813] | 0.0904 | 0.671 | 1.000 | pass |
| ATAC-seq | acf_100bp | 6 | 4 | 0.3336 | 0.4895 | [0.4097, 0.5483] | 0.1433 | 0.133 | 0.529 | pass |
| ATAC-seq | acf_1kb | 6 | 4 | 0.0942 | 0.1961 | [0.1473, 0.2541] | 0.0930 | 0.100 | 0.414 | pass |
| ATAC-seq | acf_10kb | 6 | 4 | 0.0540 | 0.0993 | [0.0725, 0.1198] | 0.0363 | 0.076 | 0.319 | pass |
| ATAC-seq | acf_100kb | 6 | 4 | 0.0321 | 0.0707 | [0.0391, 0.0857] | 0.0279 | 0.124 | 0.490 | pass |
| ATAC-seq | top1_share | 6 | 4 | 0.0688 | 0.1155 | [0.0746, 0.1874] | 0.0401 | 0.500 | 1.000 | pass |
| ATAC-seq | gc_slope | 6 | 4 | 2.0167 | 4.4881 | [3.2552, 5.0237] | 2.6541 | 0.100 | 0.414 | pass |
| ATAC-seq | map_slope | 6 | 4 | -0.3687 | 0.0212 | [-0.0489, 0.0664] | 0.4284 | 0.019 | 0.114 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 4 | 0.0640 | 0.0473 | [0.0464, 0.0780] | 0.0381 | 0.438 | 0.981 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 4 | 0.2234 | 0.1545 | [0.1216, 0.1881] | 0.1725 | 0.667 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 4 | 0.5964 | 0.7359 | [0.7021, 0.7595] | 0.1744 | 0.029 | 0.167 | pass |
| ATAC-seq | zero_frac | 6 | 4 | 0.4036 | 0.3730 | [0.3224, 0.4043] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 4 | 0.5419 | 0.4985 | [0.4916, 0.5279] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 4 | 1.6953 | 1.4956 | [1.4749, 1.5837] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 4 | 3.6762 | 4.1342 | [3.5216, 5.7006] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 4 | 7.2363 | 14.7201 | [8.0198, 25.8569] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.6223 | 0.4402 | [0.2919, 0.5827] | 0.1830 | 0.003 | 0.022 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.3691 | 0.3747 | [0.2430, 0.4897] | 0.0894 | 0.095 | 0.425 | pass |
| DNase-seq | acf_1kb | 10 | 16 | 0.1580 | 0.1265 | [0.0722, 0.2461] | 0.0478 | 0.202 | 0.722 | pass |
| DNase-seq | acf_10kb | 10 | 16 | 0.0870 | 0.0536 | [0.0321, 0.1421] | 0.0267 | 0.195 | 0.706 | pass |
| DNase-seq | acf_100kb | 10 | 16 | 0.0643 | 0.0335 | [0.0192, 0.0983] | 0.0286 | 0.046 | 0.229 | pass |
| DNase-seq | top1_share | 10 | 16 | 0.1610 | 0.2127 | [0.1156, 0.3275] | 0.0312 | 0.405 | 0.950 | pass |
| DNase-seq | gc_slope | 10 | 16 | 7.1853 | 3.7800 | [1.0346, 5.9019] | 4.3021 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.7240 | -0.7421 | [-0.8851, -0.5524] | 0.0355 | 0.780 | 1.000 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.0714 | 0.0581 | [0.0368, 0.1078] | 0.0168 | 0.039 | 0.196 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.3556 | 0.2254 | [0.1642, 0.3224] | 0.2370 | 0.001 | 0.011 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5606 | 0.6119 | [0.5505, 0.6710] | 0.0580 | 0.018 | 0.102 | pass |
| DNase-seq | zero_frac | 10 | 16 | 0.7249 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 2.7639 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 6.7536 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 19.9093 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.8491 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.6182 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2083 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0829 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0552 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.2240 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 10.1887 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.6213 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1564 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.8692 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.4724 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7580 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.0552 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 9.1098 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 27.8318 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 3 | 0.9126 | 0.8536 | [0.7174, 0.8669] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 3 | 0.7726 | 0.6849 | [0.5646, 0.7539] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 3 | 0.4357 | 0.3973 | [0.3511, 0.4032] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 3 | 0.3120 | 0.2957 | [0.2801, 0.3093] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 3 | 0.2398 | 0.2149 | [0.1957, 0.2364] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 3 | 0.1456 | 0.0848 | [0.0618, 0.1117] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 3 | 16.2193 | 10.7637 | [9.1227, 18.8807] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 3 | -0.5678 | -0.7858 | [-0.8082, -0.6169] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1104 | 0.0946 | [0.0772, 0.1012] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.5488 | 0.2159 | [0.2076, 0.3548] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.8144 | 0.8404 | [0.8198, 0.8475] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 3 | 0.5232 | 0.4548 | [0.3238, 0.5306] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 3 | 0.1601 | 0.5135 | [0.0514, 0.5517] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 3 | 2.0415 | 2.0541 | [1.9567, 2.3524] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 3 | 7.0051 | 4.6216 | [3.7146, 6.0443] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 3 | 15.4913 | 8.2162 | [5.3249, 11.1271] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.6496 | 0.4021 | [0.3084, 0.4866] | 0.2534 | 0.086 | 0.343 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.4833 | 0.3085 | [0.1972, 0.3423] | 0.2003 | 0.086 | 0.343 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.2338 | 0.1582 | [0.0885, 0.2057] | 0.0506 | 0.229 | 0.714 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.1515 | 0.1055 | [0.0641, 0.1492] | 0.0287 | 0.314 | 0.914 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1195 | 0.0692 | [0.0462, 0.1023] | 0.0331 | 0.171 | 0.543 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2290 | 0.1438 | [0.1103, 0.1864] | 0.0656 | 0.171 | 0.543 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 14.9229 | 16.3780 | [9.2508, 20.9918] | 3.0392 | 0.543 | 1.000 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.5766 | -0.8243 | [-0.8866, -0.7619] | 0.2455 | 0.029 | 0.157 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0696 | 0.0685 | [0.0491, 0.1245] | 0.0161 | 0.729 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4664 | 0.5063 | [0.5042, 0.5728] | 0.2292 | 0.657 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6263 | 0.7023 | [0.6772, 0.7088] | 0.0913 | 0.014 | 0.043 | fail |
| H2BK12ac | zero_frac | 4 | 4 | 0.8253 | 0.8136 | [0.7511, 0.8397] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.3115 | 2.8743 | [2.1524, 3.0585] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 10.8993 | 7.2530 | [5.9359, 9.1055] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 26.1582 | 14.2937 | [10.4360, 18.2111] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 6 | 4 | 0.5719 | 0.3045 | [0.1737, 0.3911] | 0.2971 | 0.038 | 0.205 | pass |
| H2BK5ac | acf_100bp | 6 | 4 | 0.4843 | 0.2617 | [0.1010, 0.3388] | 0.2475 | 0.090 | 0.390 | pass |
| H2BK5ac | acf_1kb | 6 | 4 | 0.2556 | 0.1151 | [0.0419, 0.2272] | 0.1054 | 0.229 | 0.805 | pass |
| H2BK5ac | acf_10kb | 6 | 4 | 0.1498 | 0.0810 | [0.0266, 0.1126] | 0.0620 | 0.229 | 0.805 | pass |
| H2BK5ac | acf_100kb | 6 | 4 | 0.1184 | 0.0504 | [0.0187, 0.0810] | 0.0541 | 0.133 | 0.552 | pass |
| H2BK5ac | top1_share | 6 | 4 | 0.2109 | 0.1402 | [0.1089, 0.2613] | 0.0556 | 0.271 | 0.876 | pass |
| H2BK5ac | gc_slope | 6 | 4 | 16.3183 | 6.6175 | [4.0370, 10.5682] | 7.5611 | 0.052 | 0.267 | pass |
| H2BK5ac | map_slope | 6 | 4 | -0.5412 | -0.7514 | [-0.7848, -0.5741] | 0.1293 | 0.057 | 0.271 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0928 | 0.1352 | [0.1261, 0.1776] | 0.0503 | 0.005 | 0.029 | fail |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 4 | 0.7885 | 0.3585 | [0.2322, 0.6103] | 0.3958 | 0.143 | 0.581 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.5328 | 0.5054 | [0.4111, 0.5204] | 0.0405 | 0.943 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 4 | 0.8356 | 0.8414 | [0.7643, 0.8861] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 4 | 2.5009 | 3.7441 | [2.3266, 4.8782] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 4 | 10.0964 | 8.2490 | [6.2726, 12.6528] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 4 | 23.7131 | 13.6708 | [9.3066, 28.2816] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.8744 | 0.7179 | [0.6616, 0.7633] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.6560 | 0.5351 | [0.4821, 0.5769] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3542 | 0.2853 | [0.2266, 0.3859] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2319 | 0.2007 | [0.1546, 0.2832] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1869 | 0.1571 | [0.1214, 0.2043] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2520 | 0.1328 | [0.1022, 0.1613] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 21.1580 | 15.9838 | [7.8748, 22.1783] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6111 | -0.8745 | [-1.0006, -0.8232] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0984 | 0.0637 | [0.0480, 0.0873] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.5302 | 0.2210 | [0.1932, 0.3270] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7385 | 0.7676 | [0.6050, 0.7974] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.7485 | 0.6642 | [0.5980, 0.6886] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 1.9687 | 1.9672 | [1.8274, 2.1736] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 10.3759 | 6.3047 | [5.6706, 7.4738] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 30.6818 | 13.4567 | [9.6067, 17.2196] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.8734 | 0.6049 | [0.6010, 0.6517] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.6987 | 0.4641 | [0.3859, 0.4793] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.3689 | 0.2268 | [0.1867, 0.3158] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2556 | 0.1720 | [0.1413, 0.2330] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.2101 | 0.1409 | [0.1160, 0.1693] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1803 | 0.1118 | [0.0888, 0.1548] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 17.3138 | 15.1439 | [7.3198, 20.1287] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.5445 | -0.8751 | [-1.2187, -0.5969] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1245 | 0.0779 | [0.0771, 0.1274] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4963 | 0.3423 | [0.2512, 0.3635] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7693 | 0.6767 | [0.5452, 0.6931] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6432 | 0.7316 | [0.6296, 0.7350] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.2007 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 1.9070 | 3.0678 | [2.1445, 3.2313] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 8.2311 | 6.4989 | [5.2442, 7.5525] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 20.1772 | 9.7484 | [8.3258, 16.1605] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 16 | 17 | 0.8127 | 0.4600 | [0.2469, 0.7027] | 0.2643 | 0.000 | 0.003 | fail |
| H3K27ac | acf_100bp | 16 | 17 | 0.5600 | 0.3906 | [0.2131, 0.6558] | 0.1464 | 0.041 | 0.237 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.1179 | 0.1694 | [0.0974, 0.4617] | 0.0741 | 0.281 | 0.851 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0603 | 0.0896 | [0.0495, 0.1840] | 0.0276 | 0.295 | 0.871 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0473 | 0.0648 | [0.0266, 0.0954] | 0.0209 | 0.202 | 0.733 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.2082 | 0.1840 | [0.0841, 0.4890] | 0.0527 | 0.406 | 0.958 | pass |
| H3K27ac | gc_slope | 16 | 17 | 7.5259 | 5.4186 | [0.1592, 10.3604] | 2.3954 | 0.184 | 0.695 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.6611 | -0.6843 | [-0.9439, -0.5379] | 0.0578 | 0.310 | 0.890 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1496 | 0.1409 | [0.1069, 0.1843] | 0.0079 | 0.894 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.7754 | 0.4111 | [0.2911, 1.0576] | 0.3787 | 0.007 | 0.047 | fail |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.4094 | 0.4945 | [0.3955, 0.5562] | 0.0862 | 0.007 | 0.045 | fail |
| H3K27ac | zero_frac | 16 | 17 | 0.7866 | 0.6758 | [0.5432, 0.8354] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.0507 | 2.0164 | [1.2941, 2.4056] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 8.6672 | 6.8699 | [4.0363, 11.2070] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 24.3540 | 23.2421 | [8.4692, 70.2639] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.7903 | 0.4124 | [0.2857, 0.6969] | 0.2661 | 0.002 | 0.011 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.5337 | 0.2922 | [0.1773, 0.6133] | 0.2000 | 0.013 | 0.078 | fail |
| H3K27me3 | acf_1kb | 16 | 10 | 0.2087 | 0.1554 | [0.0696, 0.4251] | 0.0654 | 0.545 | 0.993 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.1495 | 0.1034 | [0.0501, 0.3260] | 0.0352 | 0.752 | 1.000 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.1074 | 0.0670 | [0.0275, 0.2067] | 0.0261 | 0.622 | 0.999 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1292 | 0.1024 | [0.0708, 0.1917] | 0.0347 | 0.169 | 0.645 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 8.6852 | 7.6012 | [1.0470, 12.1864] | 2.4280 | 0.349 | 0.904 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.6202 | -0.7436 | [-1.0047, -0.5778] | 0.0973 | 0.152 | 0.606 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.1195 | 0.0913 | [0.0743, 0.1848] | 0.0185 | 0.465 | 0.971 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.4634 | 0.1615 | [0.1265, 0.8525] | 0.3315 | 0.011 | 0.068 | fail |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5507 | 0.5831 | [0.5136, 0.6854] | 0.0587 | 0.209 | 0.730 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.7264 | 0.6865 | [0.5046, 0.7435] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.3192 | 2.0592 | [1.5451, 2.9551] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 7.1121 | 5.5682 | [4.2825, 8.6561] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 13.6728 | 10.8817 | [6.8450, 24.9748] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.8203 | 0.5469 | [0.2788, 0.7095] | 0.1819 | 0.017 | 0.100 | pass |
| H3K36me3 | acf_100bp | 16 | 15 | 0.6460 | 0.3780 | [0.2222, 0.6288] | 0.1680 | 0.027 | 0.154 | pass |
| H3K36me3 | acf_1kb | 16 | 15 | 0.2245 | 0.2400 | [0.1041, 0.5057] | 0.0918 | 0.278 | 0.845 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1625 | 0.1798 | [0.0787, 0.3916] | 0.0571 | 0.398 | 0.946 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0868 | 0.0955 | [0.0402, 0.1845] | 0.0264 | 0.350 | 0.915 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1423 | 0.1221 | [0.0685, 0.2010] | 0.0340 | 0.134 | 0.556 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 5.3040 | 6.8534 | [-0.6250, 10.5943] | 0.6734 | 0.997 | 1.000 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.6981 | -0.7575 | [-0.9938, -0.5769] | 0.0654 | 0.175 | 0.650 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.1186 | 0.0963 | [0.0758, 0.1932] | 0.0181 | 0.296 | 0.867 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.7862 | 0.3527 | [0.2445, 0.7403] | 0.4661 | 0.001 | 0.005 | fail |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.5264 | 0.5979 | [0.4669, 0.6490] | 0.0833 | 0.005 | 0.028 | fail |
| H3K36me3 | zero_frac | 16 | 15 | 0.7475 | 0.6855 | [0.4962, 0.7726] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.2511] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.3084 | 2.1490 | [1.6623, 2.8263] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 8.0921 | 6.7867 | [3.6712, 10.9302] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 14.1599 | 11.6052 | [6.1736, 19.5087] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 4 | 0.8746 | 0.7546 | [0.6356, 0.8318] | 0.1065 | 0.229 | 0.843 | pass |
| H3K4ac | acf_100bp | 4 | 4 | 0.6276 | 0.6141 | [0.4826, 0.6911] | 0.0378 | 0.771 | 1.000 | pass |
| H3K4ac | acf_1kb | 4 | 4 | 0.2267 | 0.3222 | [0.2055, 0.5112] | 0.0901 | 0.543 | 1.000 | pass |
| H3K4ac | acf_10kb | 4 | 4 | 0.1554 | 0.2381 | [0.1575, 0.3389] | 0.0700 | 0.371 | 1.000 | pass |
| H3K4ac | acf_100kb | 4 | 4 | 0.1227 | 0.1670 | [0.1181, 0.2142] | 0.0334 | 0.371 | 1.000 | pass |
| H3K4ac | top1_share | 4 | 4 | 0.1160 | 0.1010 | [0.0600, 0.2297] | 0.0511 | 0.486 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 4 | 11.1781 | 9.8544 | [8.2233, 14.8972] | 1.2750 | 1.000 | 1.000 | pass |
| H3K4ac | map_slope | 4 | 4 | -0.6178 | -0.7399 | [-1.0929, -0.6349] | 0.1509 | 0.371 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1119 | 0.1545 | [0.1409, 0.1978] | 0.0511 | 0.100 | 0.471 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5183 | 0.4734 | [0.4419, 1.0208] | 0.2093 | 0.343 | 0.986 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7151 | 0.7726 | [0.5471, 0.7842] | 0.0672 | 0.500 | 1.000 | pass |
| H3K4ac | zero_frac | 4 | 4 | 0.5793 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 4 | 0.0000 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 4 | 2.1955 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 4 | 6.0893 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 4 | 11.8048 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.5623 | 0.4373 | [0.1526, 0.6340] | 0.0944 | 0.283 | 0.878 | pass |
| H3K4me1 | acf_100bp | 16 | 13 | 0.4098 | 0.3159 | [0.1249, 0.5929] | 0.0536 | 0.703 | 1.000 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.0630 | 0.1809 | [0.0598, 0.4099] | 0.1007 | 0.039 | 0.232 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.0399 | 0.0863 | [0.0378, 0.2152] | 0.0472 | 0.058 | 0.331 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0257 | 0.0558 | [0.0163, 0.1436] | 0.0244 | 0.181 | 0.714 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.1385 | 0.1654 | [0.0740, 0.3284] | 0.0508 | 0.041 | 0.242 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 4.6678 | 4.9272 | [-1.0963, 12.4829] | 1.8700 | 0.302 | 0.894 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.6164 | -0.7781 | [-1.0305, -0.5148] | 0.1539 | 0.003 | 0.023 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.0834 | 0.0830 | [0.0688, 0.2084] | 0.0129 | 0.673 | 0.999 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5252 | 0.4558 | [0.3816, 0.8140] | 0.0617 | 0.739 | 1.000 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.4240 | 0.4372 | [0.3901, 0.4983] | 0.0535 | 0.131 | 0.594 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.7929 | 0.8036 | [0.6483, 0.8398] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 2.1806 | 2.1871 | [1.5826, 2.9932] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 7.8762 | 8.8894 | [4.7871, 13.3236] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 12.9946 | 15.1917 | [6.3828, 37.3232] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.7583 | 0.7597 | [0.4433, 0.8374] | 0.0707 | 0.827 | 1.000 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5196 | 0.6612 | [0.3308, 0.7941] | 0.1103 | 0.476 | 0.984 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2003 | 0.3839 | [0.1654, 0.5053] | 0.1178 | 0.249 | 0.841 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0757 | 0.1225 | [0.0655, 0.1442] | 0.0429 | 0.063 | 0.373 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0618 | 0.0717 | [0.0429, 0.0901] | 0.0135 | 0.511 | 0.987 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2407 | 0.3702 | [0.1913, 0.4937] | 0.0877 | 0.416 | 0.972 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 8.8192 | 7.5937 | [4.7648, 8.0377] | 3.3955 | 0.238 | 0.828 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5731 | -0.7203 | [-0.9869, -0.4513] | 0.1735 | 0.113 | 0.553 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1061 | 0.1027 | [0.0773, 0.1427] | 0.0121 | 0.716 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6973 | 0.3953 | [0.3390, 0.7696] | 0.2479 | 0.274 | 0.868 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4471 | 0.4512 | [0.4367, 0.4725] | 0.0385 | 0.314 | 0.909 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7729 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.6359 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 8.9927 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 31.0441 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.6041 | 0.3503 | [0.1576, 0.6216] | 0.2334 | 0.000 | 0.003 | fail |
| H3K4me3 | acf_100bp | 16 | 23 | 0.4191 | 0.2742 | [0.1172, 0.5551] | 0.1558 | 0.019 | 0.119 | pass |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1854 | 0.1377 | [0.0305, 0.3204] | 0.0550 | 0.269 | 0.857 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0285 | 0.0212 | [0.0120, 0.0448] | 0.0041 | 0.330 | 0.915 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0291 | 0.0187 | [0.0056, 0.0374] | 0.0063 | 0.108 | 0.491 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.4158 | 0.3364 | [0.1073, 0.7617] | 0.0699 | 0.553 | 0.996 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.4370 | 6.7197 | [0.1475, 12.3057] | 2.7324 | 0.093 | 0.440 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.5259 | -0.6131 | [-0.8002, -0.4020] | 0.0789 | 0.081 | 0.392 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1213 | 0.1392 | [0.0956, 0.1789] | 0.0131 | 0.359 | 0.934 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.9381 | 0.6033 | [0.4313, 1.3391] | 0.3324 | 0.016 | 0.103 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3165 | 0.3794 | [0.3015, 0.4519] | 0.0612 | 0.000 | 0.003 | fail |
| H3K4me3 | zero_frac | 16 | 23 | 0.8819 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 1.9611 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 8.6311 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 70.4635 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.5490 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.4477 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.2390 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.1821 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1221 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0934 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 7.9013 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6403 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1191 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.6192 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.6559 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5092 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.3285 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.0627 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 5.4130 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 9.0326 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.9136 | 0.7762 | [0.6581, 0.8658] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.6998 | 0.5994 | [0.5732, 0.7781] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.3765 | 0.4111 | [0.2866, 0.6739] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.2712 | 0.2739 | [0.2083, 0.5179] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1179 | 0.1544 | [0.0824, 0.2044] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.1819 | 0.1719 | [0.0792, 0.2851] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 6.3167 | 5.0446 | [-0.5304, 16.1430] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.5968 | -0.7696 | [-0.9366, -0.6012] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1108 | 0.1666 | [0.1336, 0.1798] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.6495 | 0.7034 | [0.5556, 0.7651] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.5599 | 0.5640 | [0.4526, 0.6155] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.6830 | 0.5923 | [0.3317, 0.6854] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5141] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 2.2012 | 1.7572 | [1.4725, 2.2225] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 8.7458 | 5.8606 | [3.8956, 13.5907] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 19.6341 | 20.7784 | [7.9461, 30.2452] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 16 | 13 | 0.6550 | 0.3677 | [0.2042, 0.6605] | 0.2457 | 0.004 | 0.033 | fail |
| H3K9me3 | acf_100bp | 16 | 13 | 0.4024 | 0.2544 | [0.1236, 0.5431] | 0.1441 | 0.068 | 0.388 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0617 | 0.1151 | [0.0551, 0.2241] | 0.0747 | 0.082 | 0.452 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0333 | 0.0662 | [0.0372, 0.1197] | 0.0273 | 0.124 | 0.582 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0208 | 0.0440 | [0.0205, 0.0685] | 0.0191 | 0.084 | 0.457 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.1159 | 0.0941 | [0.0563, 0.1233] | 0.0259 | 0.009 | 0.065 | fail |
| H3K9me3 | gc_slope | 16 | 13 | -1.1466 | 0.2139 | [-3.2462, 10.0358] | 3.8322 | 0.012 | 0.085 | fail |
| H3K9me3 | map_slope | 16 | 13 | -0.6389 | -0.5230 | [-0.7395, -0.3403] | 0.0892 | 0.117 | 0.564 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.1247 | 0.1362 | [0.1118, 0.1844] | 0.0162 | 0.388 | 0.958 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.3006 | 0.1982 | [0.1624, 0.2946] | 0.2703 | 0.007 | 0.051 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3497 | 0.4771 | [0.3559, 0.5414] | 0.0921 | 0.019 | 0.134 | pass |
| H3K9me3 | zero_frac | 16 | 13 | 0.7212 | 0.6489 | [0.4746, 0.7431] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8636] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 2.6070 | 1.9506 | [1.6092, 2.8286] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 6.4561 | 4.9180 | [3.3000, 6.0878] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 11.0929 | 8.6600 | [4.8225, 13.6297] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 2 | 3 | 0.5963 | 0.5645 | [0.4253, 0.7198] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.2115 | 0.4717 | [0.2411, 0.6058] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.0815 | 0.1659 | [0.1175, 0.4294] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.0576 | 0.1233 | [0.0708, 0.2705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.0420 | 0.0951 | [0.0477, 0.1720] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.1104 | 0.1043 | [0.0769, 0.2339] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 6.2844 | 8.0622 | [5.6743, 8.1841] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.6811 | -0.9030 | [-1.1629, -0.6688] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1112 | 0.1642 | [0.1457, 0.1814] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1633 | 0.5952 | [0.5935, 1.0676] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5828 | 0.6112 | [0.4730, 0.6143] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.7146 | 0.6965 | [0.5314, 0.7645] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 2.3385 | 2.3918 | [1.7604, 2.5926] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 6.5687 | 5.0707 | [4.0948, 9.9209] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 10.5494 | 10.1414 | [7.4720, 26.9021] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 4 | 0.7711 | 0.6450 | [0.6356, 0.7505] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 4 | 0.6124 | 0.4647 | [0.4077, 0.5568] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 4 | 0.2961 | 0.2121 | [0.1580, 0.2452] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 4 | 0.2076 | 0.1565 | [0.1143, 0.1633] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 4 | 0.1653 | 0.1179 | [0.0893, 0.1251] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 4 | 0.1789 | 0.1145 | [0.0725, 0.1568] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 4 | 15.5210 | 18.9173 | [8.9152, 20.3868] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 4 | -0.5188 | -0.6656 | [-0.7427, -0.6037] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0704 | 0.0892 | [0.0592, 0.1757] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 4 | 0.2899 | 0.2339 | [0.1724, 0.3920] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7050 | 0.7712 | [0.7636, 0.7729] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 4 | 0.7065 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 4 | 2.4516 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 4 | 8.3638 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 4 | 20.1882 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 3 | 0.5687 | 0.8084 | [0.6974, 0.9033] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 3 | 0.4311 | 0.5572 | [0.5568, 0.6745] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 3 | 0.1906 | 0.2786 | [0.2607, 0.4876] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 3 | 0.1433 | 0.2051 | [0.1812, 0.3188] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 3 | 0.1061 | 0.1571 | [0.1238, 0.1954] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 3 | 0.0756 | 0.1251 | [0.0820, 0.2510] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 3 | 7.8453 | 9.5658 | [7.9217, 19.9642] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 3 | -0.6015 | -0.7095 | [-1.2321, -0.6758] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1397 | 0.1475 | [0.1240, 0.1725] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 3 | 0.5201 | 0.7452 | [0.5582, 0.8341] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7518 | 0.6256 | [0.5430, 0.6454] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 3 | 0.4683 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 3 | 0.3063 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 3 | 1.9592 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 3 | 4.2651 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 3 | 6.9179 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | report |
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
| ATAC-seq | 0.671 | 0.351 | 0.450 | 0.124 |
| DNase-seq | 0.432 | 0.325 | 0.624 | 0.209 |
| H2AFZ | 0.241 | 0.337 | 0.357 | 0.202 |
| H2AK5ac | 0.324 | 0.243 | 0.718 | 0.303 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.342 | 0.356 | 0.407 | 0.409 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.466 | 0.502 | 0.730 | 0.329 |
| H3K14ac | 0.137 | 0.193 | 0.486 | 0.244 |
| H3K23ac | 0.367 | 0.240 | 0.642 | 0.140 |
| H3K27ac | 0.797 | 0.550 | 0.974 | 0.546 |
| H3K27me3 | 0.564 | 0.450 | 0.759 | 0.433 |
| H3K36me3 | 0.668 | 0.444 | 1.121 | 0.474 |
| H3K4ac | 0.206 | 0.606 | 0.284 | 0.462 |
| H3K4me1 | 0.502 | 0.545 | 0.625 | 0.521 |
| H3K4me2 | 0.577 | 0.431 | 1.315 | 0.485 |
| H3K4me3 | 0.786 | 0.695 | 0.889 | 0.627 |
| H3K79me1 | 0.890 | 0.281 | 1.058 | 0.403 |
| H3K79me2 | 0.514 | 0.615 | 0.876 | 0.611 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.485 | 0.360 | 0.355 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.382 | 0.736 | 0.169 | 0.643 |
| H4K8ac | 0.074 | 0.302 | 0.076 | 0.263 |
| H4K91ac | 0.178 | 0.564 | 0.236 | 0.467 |
| chipseq-control | 0.118 | 0.167 | 0.075 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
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
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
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
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me3, single-ended, 50.0, Bing Ren, UCSD, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 50.0, Peggy Farnham, USC, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Bing Ren, UCSD, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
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

Effects: depth0.50 not run, depth0.25 not run, depth0.125 not run, nodedup not run, mapq0 not run, readlen not run, runtype not run.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components none; untested components none; unwired none.
Nearest settings (D27): 0.443 of tracks gated against real tracks at the nearest settings (64 cells; relaxed axes {'depth': 2, 'read length': 53, 'run type': 61}).

Ungated share: 0.000 (85 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects not run)
Assays passing: 0 of 8 high-weight; 1 of 27 all
Gate: incomplete
