# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r1/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C22/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 25.00 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | fail | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 4 | 4 | 4 | 23.50 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 4 | 4 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | fail | fail | fail | fail |
| H2BK15ac | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.00 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.00 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 6 | 6 | 2 | 22.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | fail | fail | fail | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.75 | pass | fail | fail | fail | fail |
| H3K36me3 | yes | 36 | 36 | 15 | 22.00 | pass | fail | fail | fail | fail |
| H3K4ac | no | 6 | 6 | 5 | 23.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | fail | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | fail | fail | fail | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 25.00 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.50 | pass | fail | fail | fail | fail |
| H3T11ph | no | 6 | 6 | 1 | 24.00 | pass | not run | not run | fail | fail |
| H4K12ac | no | 6 | 6 | 1 | 23.25 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 25.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 22.75 | pass | fail | fail | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.00 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 4 | 0.8285 | 0.6431 | [0.6193, 0.8477] | 0.1275 | 0.486 | 1.000 | pass |
| ATAC-seq | acf_100bp | 4 | 4 | 0.4866 | 0.5303 | [0.4535, 0.5942] | 0.0742 | 1.000 | 1.000 | pass |
| ATAC-seq | acf_1kb | 4 | 4 | 0.1766 | 0.2136 | [0.1629, 0.2739] | 0.0463 | 1.000 | 1.000 | pass |
| ATAC-seq | acf_10kb | 4 | 4 | 0.0910 | 0.1076 | [0.0792, 0.1315] | 0.0190 | 0.771 | 1.000 | pass |
| ATAC-seq | acf_100kb | 4 | 4 | 0.0593 | 0.0760 | [0.0429, 0.0921] | 0.0103 | 1.000 | 1.000 | pass |
| ATAC-seq | top1_share | 4 | 4 | 0.0959 | 0.1143 | [0.0730, 0.1865] | 0.0151 | 0.657 | 1.000 | pass |
| ATAC-seq | gc_slope | 4 | 4 | 3.8744 | 4.4921 | [3.2478, 5.0123] | 1.0425 | 0.543 | 1.000 | pass |
| ATAC-seq | map_slope | 4 | 4 | -0.2850 | 0.0209 | [-0.0498, 0.0650] | 0.2652 | 0.029 | 0.186 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 4 | 0.0758 | 0.0486 | [0.0475, 0.0786] | 0.0420 | 0.157 | 0.600 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 4 | 0.1348 | 0.1555 | [0.1227, 0.1879] | 0.1828 | 0.900 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 4 | 0.6276 | 0.7416 | [0.7064, 0.7647] | 0.1131 | 0.071 | 0.229 | pass |
| ATAC-seq | zero_frac | 4 | 4 | 0.4076 | 0.3224 | [0.2737, 0.3588] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 4 | 0.4373 | 0.4189 | [0.4133, 0.4439] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 4 | 1.7492 | 1.6670 | [1.3110, 1.7756] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 4 | 4.1418 | 4.1200 | [3.4110, 5.5936] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 4 | 10.8571 | 14.5455 | [8.1094, 25.6114] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.6415 | 0.4402 | [0.2919, 0.5827] | 0.2305 | 0.000 | 0.002 | fail |
| DNase-seq | acf_100bp | 20 | 16 | 0.4875 | 0.3747 | [0.2430, 0.4897] | 0.1729 | 0.002 | 0.012 | fail |
| DNase-seq | acf_1kb | 20 | 16 | 0.2378 | 0.1265 | [0.0722, 0.2461] | 0.1268 | 0.001 | 0.005 | fail |
| DNase-seq | acf_10kb | 20 | 16 | 0.1164 | 0.0536 | [0.0321, 0.1421] | 0.0628 | 0.002 | 0.009 | fail |
| DNase-seq | acf_100kb | 20 | 16 | 0.0885 | 0.0335 | [0.0192, 0.0983] | 0.0496 | 0.000 | 0.002 | fail |
| DNase-seq | top1_share | 20 | 16 | 0.2187 | 0.2127 | [0.1156, 0.3275] | 0.0148 | 0.922 | 1.000 | pass |
| DNase-seq | gc_slope | 20 | 16 | 7.7299 | 3.7800 | [1.0346, 5.9019] | 4.8364 | 0.000 | 0.002 | fail |
| DNase-seq | map_slope | 20 | 16 | -0.6777 | -0.7421 | [-0.8851, -0.5524] | 0.0299 | 0.678 | 0.996 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0735 | 0.0581 | [0.0368, 0.1078] | 0.0259 | 0.010 | 0.047 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.3339 | 0.2254 | [0.1642, 0.3224] | 0.3826 | 0.001 | 0.006 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.5191 | 0.6119 | [0.5505, 0.6710] | 0.1100 | 0.000 | 0.002 | fail |
| DNase-seq | zero_frac | 20 | 16 | 0.7198 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 2.5736 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 8.1119 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 27.6685 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.7125 | 0.5117 | [0.4304, 0.7240] | 0.1559 | 0.091 | 0.465 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.5015 | 0.4488 | [0.2825, 0.5278] | 0.1010 | 0.515 | 0.998 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.2381 | 0.2072 | [0.0919, 0.2960] | 0.0575 | 0.680 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.1072 | 0.1075 | [0.0573, 0.1902] | 0.0198 | 0.946 | 1.000 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0633 | 0.0638 | [0.0352, 0.1320] | 0.0205 | 0.703 | 1.000 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.2260 | 0.1402 | [0.0961, 0.1810] | 0.0865 | 0.091 | 0.465 | pass |
| H2AFZ | gc_slope | 6 | 5 | 6.6269 | 3.1351 | [0.6076, 16.6364] | 4.5377 | 0.275 | 0.892 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.6419 | -0.8775 | [-0.9340, -0.6497] | 0.1102 | 0.227 | 0.818 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.1523 | 0.1046 | [0.0836, 0.1566] | 0.0234 | 0.597 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.6388 | 0.2923 | [0.2396, 0.5900] | 0.3202 | 0.160 | 0.706 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.4117 | 0.5715 | [0.3696, 0.5911] | 0.1195 | 0.015 | 0.108 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.7607 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.0688 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 8.7167 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 28.3735 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.9310 | 0.5854 | [0.4441, 0.7108] | 0.3599 | 0.029 | 0.171 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.8366 | 0.4917 | [0.3531, 0.5450] | 0.3627 | 0.029 | 0.171 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.4862 | 0.2726 | [0.2171, 0.3978] | 0.2026 | 0.029 | 0.171 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2762 | 0.2055 | [0.1707, 0.2965] | 0.0721 | 0.229 | 0.729 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.2064 | 0.1524 | [0.1177, 0.1983] | 0.0643 | 0.114 | 0.386 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.3010 | 0.1169 | [0.0785, 0.1947] | 0.1752 | 0.029 | 0.171 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 20.1061 | 11.3601 | [9.2125, 18.5474] | 6.3839 | 0.086 | 0.343 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6349 | -0.8474 | [-1.1233, -0.6483] | 0.2727 | 0.086 | 0.343 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1177 | 0.1029 | [0.0847, 0.1467] | 0.0186 | 0.829 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.9877 | 0.3940 | [0.3621, 0.8457] | 0.4480 | 0.114 | 0.386 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6305 | 0.7733 | [0.6553, 0.7880] | 0.1071 | 0.043 | 0.171 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.7203 | 0.6969 | [0.5541, 0.7637] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 1.7116 | 2.8012 | [2.4100, 2.9088] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 11.1211 | 6.2775 | [4.8808, 9.6696] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 37.2385 | 11.8293 | [6.8706, 20.5758] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.9613 | 0.7601 | [0.7012, 0.8376] | 0.1523 | 0.019 | 0.076 | fail |
| H2BK12ac | acf_100bp | 6 | 4 | 0.8490 | 0.5700 | [0.4435, 0.5945] | 0.2581 | 0.010 | 0.033 | fail |
| H2BK12ac | acf_1kb | 6 | 4 | 0.5296 | 0.2910 | [0.2004, 0.3406] | 0.1975 | 0.019 | 0.076 | fail |
| H2BK12ac | acf_10kb | 6 | 4 | 0.3204 | 0.2014 | [0.1494, 0.2545] | 0.0907 | 0.067 | 0.267 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.2317 | 0.1366 | [0.1097, 0.1798] | 0.0727 | 0.048 | 0.200 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.3203 | 0.1103 | [0.0785, 0.1563] | 0.2023 | 0.019 | 0.076 | fail |
| H2BK12ac | gc_slope | 6 | 4 | 24.5410 | 16.3695 | [9.2977, 21.3048] | 6.4033 | 0.152 | 0.505 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6526 | -0.8031 | [-0.8121, -0.7605] | 0.1336 | 0.081 | 0.295 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1833 | 0.1056 | [0.0891, 0.1365] | 0.0516 | 0.233 | 0.676 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 1.2636 | 0.4913 | [0.4802, 0.5416] | 0.5824 | 0.071 | 0.276 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6472 | 0.7635 | [0.7430, 0.7778] | 0.0965 | 0.010 | 0.033 | fail |
| H2BK12ac | zero_frac | 6 | 4 | 0.7142 | 0.6006 | [0.4843, 0.6705] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5156] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 1.4479 | 1.8240 | [1.7650, 2.3997] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 12.9893 | 5.7607 | [4.4581, 7.9923] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 36.5708 | 11.4449 | [7.1511, 16.2347] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.9208 | 0.7179 | [0.6616, 0.7633] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.7729 | 0.5351 | [0.4821, 0.5769] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3772 | 0.2853 | [0.2266, 0.3859] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2120 | 0.2007 | [0.1546, 0.2832] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1497 | 0.1571 | [0.1214, 0.2043] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.4198 | 0.1328 | [0.1022, 0.1613] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 21.6065 | 15.9838 | [7.8748, 22.1783] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6239 | -0.8745 | [-1.0006, -0.8232] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1414 | 0.0637 | [0.0480, 0.0873] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.8946 | 0.2210 | [0.1932, 0.3270] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6783 | 0.7676 | [0.6050, 0.7974] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.7701 | 0.6642 | [0.5980, 0.6886] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 1.4921 | 1.9672 | [1.8274, 2.1736] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 11.7021 | 6.3047 | [5.6706, 7.4738] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 57.8623 | 13.4567 | [9.6067, 17.2196] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.5788 | 0.3721 | [0.1911, 0.6416] | 0.1922 | 0.003 | 0.017 | fail |
| H3K27ac | acf_100bp | 36 | 17 | 0.3994 | 0.3040 | [0.1646, 0.6021] | 0.1146 | 0.085 | 0.382 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1556 | 0.1391 | [0.0755, 0.4216] | 0.0714 | 0.219 | 0.729 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0759 | 0.0691 | [0.0374, 0.1642] | 0.0327 | 0.155 | 0.589 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0454 | 0.0485 | [0.0195, 0.0833] | 0.0113 | 0.405 | 0.934 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.2082 | 0.1920 | [0.0923, 0.4931] | 0.0576 | 0.205 | 0.704 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.3798 | 5.4064 | [0.1553, 10.3434] | 2.1510 | 0.024 | 0.132 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6179 | -0.6929 | [-0.9479, -0.5193] | 0.0715 | 0.051 | 0.249 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1230 | 0.1264 | [0.0982, 0.1716] | 0.0070 | 0.884 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.4562 | 0.4056 | [0.2948, 1.0774] | 0.3072 | 0.029 | 0.152 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.3736 | 0.4669 | [0.3794, 0.5335] | 0.0849 | 0.001 | 0.004 | fail |
| H3K27ac | zero_frac | 36 | 17 | 0.8048 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0874 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 8.5517 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 25.2931 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.5278 | 0.3181 | [0.2139, 0.6109] | 0.1881 | 0.003 | 0.024 | fail |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3946 | 0.2271 | [0.1296, 0.5399] | 0.1478 | 0.035 | 0.196 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1694 | 0.1242 | [0.0513, 0.3734] | 0.0562 | 0.521 | 0.983 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1142 | 0.0824 | [0.0361, 0.2830] | 0.0320 | 0.718 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0692 | 0.0510 | [0.0194, 0.1774] | 0.0215 | 0.692 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1380 | 0.1137 | [0.0780, 0.1990] | 0.0229 | 0.296 | 0.844 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.2273 | 7.6169 | [1.0550, 12.1197] | 1.0660 | 0.730 | 1.000 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6496 | -0.7334 | [-1.0401, -0.5804] | 0.0996 | 0.031 | 0.174 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0922 | 0.0773 | [0.0594, 0.1852] | 0.0165 | 0.237 | 0.761 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.3275 | 0.1626 | [0.1302, 0.8530] | 0.1829 | 0.143 | 0.565 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.4957 | 0.5589 | [0.4888, 0.6521] | 0.0798 | 0.001 | 0.011 | fail |
| H3K27me3 | zero_frac | 36 | 10 | 0.7372 | 0.7571 | [0.6030, 0.8002] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0143 | 2.2152 | [1.7552, 3.0166] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 7.1447 | 6.4506 | [4.3294, 8.7930] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 14.3782 | 11.7912 | [6.6129, 24.7592] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.3951 | 0.3234 | [0.1384, 0.5028] | 0.1702 | 0.007 | 0.047 | fail |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3175 | 0.2357 | [0.1090, 0.4474] | 0.1528 | 0.019 | 0.107 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1708 | 0.1404 | [0.0518, 0.3638] | 0.0844 | 0.195 | 0.686 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1236 | 0.1077 | [0.0384, 0.2794] | 0.0527 | 0.295 | 0.836 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0658 | 0.0569 | [0.0183, 0.1237] | 0.0242 | 0.249 | 0.788 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1609 | 0.1636 | [0.0963, 0.2287] | 0.0195 | 0.409 | 0.940 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.0353 | 6.8375 | [-0.6105, 10.5749] | 1.4851 | 0.184 | 0.664 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6365 | -0.7460 | [-0.9338, -0.5696] | 0.1063 | 0.005 | 0.033 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0859 | 0.0797 | [0.0590, 0.1726] | 0.0079 | 0.841 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3230 | 0.3363 | [0.2740, 0.7327] | 0.2262 | 0.070 | 0.330 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.4372 | 0.5153 | [0.4063, 0.5652] | 0.0668 | 0.000 | 0.003 | fail |
| H3K36me3 | zero_frac | 36 | 15 | 0.8112 | 0.8333 | [0.7301, 0.8821] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.6828 | 3.2141 | [2.1795, 4.8753] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.4135 | 8.1429 | [4.3590, 12.2247] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 16.8269 | 16.1006 | [8.7181, 22.5947] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.6409 | 0.5196 | [0.3668, 0.6348] | 0.1438 | 0.145 | 0.671 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.4163 | 0.3884 | [0.2825, 0.5132] | 0.0762 | 0.654 | 0.998 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.1558 | 0.1854 | [0.1183, 0.3777] | 0.0551 | 0.636 | 0.998 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.1047 | 0.1397 | [0.0878, 0.2383] | 0.0348 | 0.491 | 0.994 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.0780 | 0.0980 | [0.0687, 0.1457] | 0.0151 | 0.669 | 0.998 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.1552 | 0.1275 | [0.0765, 0.2381] | 0.0441 | 0.247 | 0.868 | pass |
| H3K4ac | gc_slope | 6 | 5 | 8.9423 | 10.7569 | [8.2924, 17.1863] | 3.1868 | 0.156 | 0.699 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.6676 | -0.7443 | [-1.1183, -0.6303] | 0.1794 | 0.214 | 0.835 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.0846 | 0.1411 | [0.1011, 0.1803] | 0.0355 | 0.424 | 0.981 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.3236 | 0.4273 | [0.3760, 0.8730] | 0.1781 | 0.240 | 0.859 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6028 | 0.7374 | [0.5575, 0.7493] | 0.1088 | 0.019 | 0.154 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.7636 | 0.7473 | [0.5745, 0.8121] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 1.8836 | 1.9107 | [1.6686, 1.9933] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 7.6931 | 7.6299 | [4.7866, 11.1659] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 16.8614 | 13.3523 | [6.9587, 27.1212] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.7005 | 0.4807 | [0.1777, 0.6709] | 0.2264 | 0.000 | 0.004 | fail |
| H3K4me1 | acf_100bp | 36 | 13 | 0.5659 | 0.3455 | [0.1470, 0.6242] | 0.1799 | 0.017 | 0.093 | fail |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3635 | 0.1974 | [0.0695, 0.4307] | 0.1285 | 0.065 | 0.314 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.2008 | 0.1009 | [0.0430, 0.2309] | 0.0661 | 0.063 | 0.308 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.1143 | 0.0617 | [0.0183, 0.1558] | 0.0375 | 0.100 | 0.442 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.2221 | 0.1581 | [0.0677, 0.3260] | 0.0485 | 0.130 | 0.525 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 6.1382 | 4.9162 | [-1.0913, 12.5298] | 1.7704 | 0.153 | 0.581 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6664 | -0.7626 | [-0.9797, -0.4951] | 0.1042 | 0.018 | 0.097 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0896 | 0.0926 | [0.0707, 0.2163] | 0.0190 | 0.188 | 0.663 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5359 | 0.4530 | [0.3816, 0.8062] | 0.2941 | 0.043 | 0.217 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.3969 | 0.4499 | [0.4024, 0.5086] | 0.0540 | 0.004 | 0.021 | fail |
| H3K4me1 | zero_frac | 36 | 13 | 0.7869 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.0837 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 9.2093 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 23.1662 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.7318 | 0.7597 | [0.4433, 0.8374] | 0.0429 | 1.000 | 1.000 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.6206 | 0.6612 | [0.3308, 0.7941] | 0.0564 | 0.931 | 1.000 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2144 | 0.3839 | [0.1654, 0.5053] | 0.1200 | 0.199 | 0.774 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.1075 | 0.1225 | [0.0655, 0.1442] | 0.0245 | 0.571 | 0.998 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0818 | 0.0717 | [0.0429, 0.0901] | 0.0148 | 0.623 | 0.999 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2685 | 0.3702 | [0.1913, 0.4937] | 0.0761 | 0.442 | 0.985 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 8.9512 | 7.5937 | [4.7648, 8.0377] | 2.0864 | 0.221 | 0.823 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5459 | -0.7203 | [-0.9869, -0.4513] | 0.1672 | 0.175 | 0.725 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.0981 | 0.1027 | [0.0773, 0.1427] | 0.0129 | 0.491 | 0.989 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6202 | 0.3953 | [0.3390, 0.7696] | 0.1446 | 0.360 | 0.947 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4517 | 0.4512 | [0.4367, 0.4725] | 0.0317 | 0.666 | 1.000 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7143 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.6749 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.1535 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 34.1358 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6238 | 0.3503 | [0.1576, 0.6216] | 0.2069 | 0.001 | 0.007 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4792 | 0.2742 | [0.1172, 0.5551] | 0.1674 | 0.007 | 0.043 | fail |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2498 | 0.1377 | [0.0305, 0.3204] | 0.1083 | 0.018 | 0.104 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0472 | 0.0212 | [0.0120, 0.0448] | 0.0326 | 0.000 | 0.004 | fail |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0331 | 0.0187 | [0.0056, 0.0374] | 0.0156 | 0.003 | 0.023 | fail |
| H3K4me3 | top1_share | 36 | 23 | 0.4400 | 0.3364 | [0.1073, 0.7617] | 0.0529 | 0.531 | 0.989 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.7643 | 6.7197 | [0.1475, 12.3057] | 2.2153 | 0.027 | 0.142 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5447 | -0.6131 | [-0.8002, -0.4020] | 0.0364 | 0.482 | 0.976 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1179 | 0.1392 | [0.0956, 0.1789] | 0.0247 | 0.012 | 0.075 | fail |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.7815 | 0.6033 | [0.4313, 1.3391] | 0.3041 | 0.015 | 0.089 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.2716 | 0.3794 | [0.3015, 0.4519] | 0.0747 | 0.000 | 0.004 | fail |
| H3K4me3 | zero_frac | 36 | 23 | 0.8677 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.1246 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 8.2157 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 74.6848 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.6386 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.3177 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0760 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0549 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0410 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0927 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 4.3216 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6522 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1119 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1930 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5702 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.6382 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.2371 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 5.5928 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 8.9485 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.9377 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.8296 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.5529 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.4040 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2742 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.2335 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 15.5026 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6144 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1383 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.8536 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.6235 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.6294 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 1.9765 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 9.8779 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 27.6605 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.9177 | 0.9184 | [0.8312, 0.9585] | 0.0173 | 0.992 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.7513 | 0.7608 | [0.6867, 0.8578] | 0.0594 | 0.714 | 1.000 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.4495 | 0.5106 | [0.3436, 0.7366] | 0.1096 | 0.651 | 1.000 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.3296 | 0.3416 | [0.2511, 0.5689] | 0.0838 | 0.611 | 1.000 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.1623 | 0.1774 | [0.1054, 0.2322] | 0.0178 | 0.841 | 1.000 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.1831 | 0.1701 | [0.0754, 0.2817] | 0.0365 | 0.984 | 1.000 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 6.3846 | 5.0365 | [-0.5412, 16.1513] | 3.8599 | 0.754 | 1.000 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6760 | -0.7658 | [-0.9559, -0.5931] | 0.1039 | 0.397 | 0.992 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1215 | 0.1645 | [0.1406, 0.1886] | 0.0469 | 0.111 | 0.540 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4694 | 0.7027 | [0.5556, 0.7625] | 0.1903 | 0.238 | 0.841 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6035 | 0.5771 | [0.4603, 0.6247] | 0.0449 | 0.873 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.5042 | 0.5018 | [0.2028, 0.5800] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.1730 | 0.0000 | [0.0000, 0.4814] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8031 | 1.5679 | [1.2700, 2.2038] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 7.2123 | 6.0149 | [3.7313, 13.3294] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 21.3345 | 20.5772 | [7.6470, 29.7435] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.6610 | 0.4632 | [0.2782, 0.8032] | 0.1833 | 0.004 | 0.026 | fail |
| H3K9me3 | acf_100bp | 36 | 13 | 0.4733 | 0.3213 | [0.1680, 0.6578] | 0.1284 | 0.049 | 0.254 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.1758 | 0.1454 | [0.0754, 0.2689] | 0.1102 | 0.040 | 0.214 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.1019 | 0.0879 | [0.0499, 0.1474] | 0.0554 | 0.054 | 0.275 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0570 | 0.0567 | [0.0268, 0.0864] | 0.0288 | 0.073 | 0.355 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1163 | 0.0851 | [0.0486, 0.1167] | 0.0378 | 0.003 | 0.018 | fail |
| H3K9me3 | gc_slope | 36 | 13 | -0.0628 | 0.2026 | [-3.2491, 10.0121] | 2.8952 | 0.003 | 0.018 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5873 | -0.5203 | [-0.7751, -0.3348] | 0.0608 | 0.240 | 0.798 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1399 | 0.1337 | [0.1135, 0.1686] | 0.0087 | 0.904 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.4184 | 0.1944 | [0.1664, 0.2959] | 0.3734 | 0.003 | 0.018 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.3533 | 0.4997 | [0.3676, 0.5609] | 0.1134 | 0.001 | 0.006 | fail |
| H3K9me3 | zero_frac | 36 | 13 | 0.6766 | 0.5568 | [0.3646, 0.6746] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.7212] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.2665 | 2.0921 | [1.6739, 2.8737] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.2773 | 4.6375 | [3.0038, 5.9249] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 11.4010 | 7.7372 | [4.5031, 12.9273] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.9451 | 0.9036 | [0.8052, 0.9330] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.8138 | 0.7563 | [0.4485, 0.7806] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.4630 | 0.2734 | [0.2210, 0.5566] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.2821 | 0.2010 | [0.1359, 0.3669] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1963 | 0.1536 | [0.0934, 0.2382] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.2479 | 0.0841 | [0.0630, 0.2233] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 12.0686 | 8.0563 | [5.6759, 8.2054] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6477 | -0.9197 | [-1.1753, -0.6742] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1988 | 0.1548 | [0.1332, 0.1951] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 1.1131 | 0.6012 | [0.5907, 1.0554] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.5352 | 0.6420 | [0.4958, 0.6430] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6068 | 0.4377 | [0.2950, 0.6056] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.5637 | [0.0564, 0.5940] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 1.8471 | 1.7919 | [1.7013, 1.8418] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 9.6602 | 4.1812 | [3.4623, 9.5626] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 26.7328 | 8.9597 | [6.2233, 25.8355] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.8154 | 0.4937 | [0.4695, 0.6876] | 0.2077 | 0.051 | 0.206 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.6908 | 0.3739 | [0.3039, 0.4307] | 0.2541 | 0.026 | 0.121 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.3404 | 0.1582 | [0.1161, 0.1930] | 0.1575 | 0.013 | 0.076 | fail |
| H4K8ac | acf_10kb | 8 | 5 | 0.1973 | 0.1173 | [0.0831, 0.1329] | 0.0754 | 0.020 | 0.101 | pass |
| H4K8ac | acf_100kb | 8 | 5 | 0.1485 | 0.0892 | [0.0642, 0.1071] | 0.0563 | 0.025 | 0.115 | pass |
| H4K8ac | top1_share | 8 | 5 | 0.3670 | 0.1507 | [0.0850, 0.1713] | 0.1998 | 0.003 | 0.023 | fail |
| H4K8ac | gc_slope | 8 | 5 | 22.0210 | 18.1972 | [8.9428, 20.3322] | 4.6294 | 0.218 | 0.740 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.5755 | -0.6880 | [-0.8082, -0.6020] | 0.0863 | 0.127 | 0.518 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0946 | 0.0604 | [0.0434, 0.1831] | 0.0432 | 0.113 | 0.469 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.8867 | 0.2843 | [0.2678, 0.4742] | 0.4374 | 0.045 | 0.189 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.6576 | 0.7423 | [0.6766, 0.7447] | 0.0732 | 0.004 | 0.026 | fail |
| H4K8ac | zero_frac | 8 | 5 | 0.8284 | 0.7966 | [0.6107, 0.8106] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 1.4978 | 2.3216 | [2.0797, 2.6086] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 12.1803 | 6.9648 | [4.6074, 7.8258] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 45.6564 | 14.2300 | [7.9509, 18.0596] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.8107 | 0.7995 | [0.6465, 0.8672] | 0.0686 | 0.432 | 0.968 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.6175 | 0.5307 | [0.5131, 0.6409] | 0.0783 | 0.442 | 0.972 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.3041 | 0.2493 | [0.1996, 0.4546] | 0.0444 | 0.747 | 1.000 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1823 | 0.1771 | [0.1462, 0.2963] | 0.0248 | 0.947 | 1.000 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1386 | 0.1298 | [0.1099, 0.1815] | 0.0129 | 0.939 | 1.000 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.2063 | 0.1042 | [0.0797, 0.2461] | 0.0648 | 0.115 | 0.574 | pass |
| H4K91ac | gc_slope | 8 | 4 | 12.1141 | 13.1656 | [8.0250, 20.3475] | 2.9996 | 0.364 | 0.937 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.6118 | -0.7287 | [-1.1734, -0.6748] | 0.2052 | 0.099 | 0.517 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0899 | 0.1388 | [0.0944, 0.1589] | 0.0385 | 0.117 | 0.578 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.4290 | 0.4400 | [0.2795, 0.7950] | 0.0501 | 0.984 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.6480 | 0.7352 | [0.5436, 0.7501] | 0.0716 | 0.113 | 0.566 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.6586 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.2839 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 8.1934 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 24.5988 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.4074 | 0.2736 | [0.1141, 0.5880] | 0.1175 | 0.002 | 0.017 | fail |
| chipseq-control | acf_100bp | 36 | 35 | 0.2526 | 0.1574 | [0.0885, 0.3485] | 0.0623 | 0.016 | 0.115 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0343 | 0.0420 | [0.0309, 0.1150] | 0.0171 | 0.000 | 0.004 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0298 | 0.0330 | [0.0247, 0.0881] | 0.0126 | 0.002 | 0.020 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0167 | 0.0211 | [0.0127, 0.0666] | 0.0108 | 0.001 | 0.008 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0921 | 0.0675 | [0.0554, 0.0900] | 0.0214 | 0.000 | 0.004 | fail |
| chipseq-control | gc_slope | 36 | 35 | 0.6778 | 0.2732 | [-2.9160, 8.0296] | 1.7336 | 0.004 | 0.034 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6811 | -0.7326 | [-1.0045, -0.4741] | 0.0766 | 0.018 | 0.127 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1168 | 0.1320 | [0.1056, 0.1814] | 0.0152 | 0.086 | 0.455 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1363 | 0.1525 | [0.1129, 0.2546] | 0.0195 | 0.472 | 0.985 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4908 | 0.6562 | [0.5377, 0.7101] | 0.1492 | 0.000 | 0.004 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6931 | 0.6133 | [0.4960, 0.7224] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.2055] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.3817 | 2.0548 | [1.6111, 2.6966] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 5.3137 | 4.0819 | [2.9664, 5.7849] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 8.0168 | 5.7500 | [4.4191, 8.2298] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.341 | 0.351 | 0.323 | 0.123 |
| DNase-seq | 0.371 | 0.325 | 0.571 | 0.209 |
| H2AFZ | 0.482 | 0.337 | 0.518 | 0.202 |
| H2AK5ac | 0.064 | 0.375 | 0.264 | 0.436 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.273 | 0.356 | 0.769 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.137 | 0.193 | 0.316 | 0.244 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.580 | 0.550 | 0.640 | 0.544 |
| H3K27me3 | 0.466 | 0.450 | 0.485 | 0.433 |
| H3K36me3 | 0.569 | 0.446 | 0.637 | 0.471 |
| H3K4ac | 0.153 | 0.523 | 0.148 | 0.396 |
| H3K4me1 | 0.493 | 0.546 | 0.870 | 0.523 |
| H3K4me2 | 0.392 | 0.431 | 0.716 | 0.485 |
| H3K4me3 | 0.635 | 0.695 | 0.639 | 0.627 |
| H3K56ac | 0.103 | 0.510 | 0.096 | 0.262 |
| H3K79me1 | 0.253 | 0.281 | 0.803 | 0.403 |
| H3K79me2 | 0.325 | 0.615 | 0.519 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.447 | 0.362 | 0.322 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.377 | 0.734 | 0.596 | 0.643 |
| H4K8ac | 0.269 | 0.288 | 0.629 | 0.301 |
| H4K91ac | 0.302 | 0.548 | 0.422 | 0.405 |
| chipseq-control | 0.061 | 0.167 | 0.045 | 0.117 |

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
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (37 cells; relaxed axes {'depth': 2, 'read length': 172, 'run type': 171}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 1 of 30 all
Gate: fail
