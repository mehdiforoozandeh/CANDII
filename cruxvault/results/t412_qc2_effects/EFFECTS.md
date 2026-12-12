# QC v2: covariate-effect reproduction, real reference

Real table `eic_v1_3_2_c3`, layer uniform, fold of 15 experiments excluded, chromosomes chr21; git 392e71498d; Slurm jobs 513290.

Each value is the change from parent to view of one real knob pair. `d_<stat>` = view minus parent of a `realism.track_stats` statistic. `lr_map_<s>` / `lr_sig_<s>` = mean log((view CPM + 0.1) / (parent CPM + 0.1)) per mappability stratum / parent signal stratum, minus that of the depth-matched null (parent thinned to the view's count total). Real range = 5th to 95th percentile of training pairs; median interval = 95 % bootstrap. Held-out = median of the val pairs, scored as if synthetic.

Calibration: the val pairs scored as a synthetic set pass 0.917 of 12 testable (key, class) cells (191 val pairs); band [0.8, 0.97]. Single held-out pair values fall inside the real range at rate 0.887 (nominal 0.90).

| key | class | train pairs | val pairs | held-out status | failing stats |
|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | 4 | 0 | not testable | - |
| depth0.50 | accessibility_dnase | 16 | 1 | not testable | - |
| depth0.50 | broad_histone | 66 | 14 | pass | - |
| depth0.50 | control | 35 | 1 | not testable | - |
| depth0.50 | narrow_histone | 119 | 20 | pass | - |
| depth0.25 | accessibility_atac | 4 | 0 | not testable | - |
| depth0.25 | accessibility_dnase | 16 | 1 | not testable | - |
| depth0.25 | broad_histone | 66 | 14 | pass | - |
| depth0.25 | control | 35 | 1 | not testable | - |
| depth0.25 | narrow_histone | 119 | 20 | pass | - |
| depth0.125 | accessibility_atac | 4 | 0 | not testable | - |
| depth0.125 | accessibility_dnase | 16 | 1 | not testable | - |
| depth0.125 | broad_histone | 66 | 14 | pass | - |
| depth0.125 | control | 35 | 1 | not testable | - |
| depth0.125 | narrow_histone | 119 | 20 | pass | - |
| nodedup | accessibility_atac | 4 | 0 | not testable | - |
| nodedup | accessibility_dnase | 16 | 1 | not testable | - |
| nodedup | broad_histone | 66 | 14 | pass | - |
| nodedup | control | 35 | 1 | not testable | - |
| nodedup | narrow_histone | 119 | 20 | pass | - |
| mapq0 | accessibility_dnase | 16 | 1 | not testable | - |
| mapq0 | broad_histone | 66 | 14 | pass | - |
| mapq0 | control | 35 | 1 | not testable | - |
| mapq0 | narrow_histone | 119 | 20 | pass | - |
| readlen | accessibility_atac | 6 | 0 | not testable | - |
| readlen | broad_histone | 15 | 6 | pass | - |
| readlen | narrow_histone | 10 | 5 | fail | lr_sig_0, lr_sig_1, lr_sig_8 |
| runtype | accessibility_atac | 4 | 0 | not testable | - |
| runtype | accessibility_dnase | 3 | 0 | not testable | - |

## depth0.50

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 4) | d_zero_frac | [0.113, 0.207] | 0.143 [0.112, 0.215] | - | not testable |
| accessibility_atac (n 4) | d_top1_share | [0.00139, 0.00751] | 0.00392 [0.00133, 0.00777] | - | not testable |
| accessibility_atac (n 4) | d_gc_slope | [-0.00685, 0.0154] | 0.00799 [-0.00833, 0.0156] | - | not testable |
| accessibility_atac (n 4) | d_map_slope | [-0.000919, 0.00115] | 0.000797 [-0.0012, 0.00118] | - | not testable |
| accessibility_atac (n 4) | d_q50_cpm | [-0.374, -0.000159] | -0.0972 [-0.406, -7.41e-05] | - | not testable |
| accessibility_atac (n 4) | d_q90_cpm | [-0.00304, 0.241] | 0.0535 [-0.00431, 0.266] | - | not testable |
| accessibility_atac (n 4) | d_q99_cpm | [0.102, 0.757] | 0.254 [0.0961, 0.825] | - | not testable |
| accessibility_atac (n 4) | d_q999_cpm | [0.265, 0.541] | 0.359 [0.264, 0.557] | - | not testable |
| accessibility_atac (n 4) | d_acf_25bp | [-0.0175, -0.0155] | -0.0163 [-0.0176, -0.0155] | - | not testable |
| accessibility_atac (n 4) | d_acf_100bp | [-0.0701, -0.0593] | -0.066 [-0.0704, -0.0586] | - | not testable |
| accessibility_atac (n 4) | d_acf_1kb | [-0.0871, -0.0678] | -0.0761 [-0.0882, -0.0672] | - | not testable |
| accessibility_atac (n 4) | d_acf_10kb | [-0.0465, -0.0344] | -0.0384 [-0.0472, -0.0344] | - | not testable |
| accessibility_atac (n 4) | d_acf_100kb | [-0.033, -0.0211] | -0.0236 [-0.0346, -0.0206] | - | not testable |
| accessibility_atac (n 4) | lr_map_0 | [-0.0659, -0.0256] | -0.0335 [-0.0706, -0.0253] | - | not testable |
| accessibility_atac (n 4) | lr_map_1 | [-0.05, -0.0249] | -0.0361 [-0.0517, -0.0237] | - | not testable |
| accessibility_atac (n 4) | lr_map_2 | [-0.0513, -0.0221] | -0.0297 [-0.0542, -0.0218] | - | not testable |
| accessibility_atac (n 4) | lr_map_3 | [-0.0252, -0.00777] | -0.00992 [-0.0278, -0.00755] | - | not testable |
| accessibility_atac (n 4) | lr_map_4 | [-0.0133, -0.00613] | -0.0106 [-0.0133, -0.00578] | - | not testable |
| accessibility_atac (n 4) | lr_map_5 | [-0.0343, -0.00253] | -0.025 [-0.0349, 0.000356] | - | not testable |
| accessibility_atac (n 4) | lr_map_6 | [-0.0266, -0.00807] | -0.0174 [-0.0268, -0.00792] | - | not testable |
| accessibility_atac (n 4) | lr_map_7 | [-0.0632, 0.013] | -0.0127 [-0.0709, 0.0163] | - | not testable |
| accessibility_atac (n 4) | lr_map_8 | [-0.0472, -0.0131] | -0.0341 [-0.0491, -0.00979] | - | not testable |
| accessibility_atac (n 4) | lr_sig_0 | [-9.36e-05, 0.00217] | 0 [-0.00011, 0.00255] | - | not testable |
| accessibility_atac (n 4) | lr_sig_1 | [-0.015, -0.000497] | -0.00669 [-0.0158, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_2 | [-0.0291, -0.00308] | -0.0235 [-0.0296, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_3 | [-0.0397, -0.00612] | -0.0311 [-0.0406, -0.00227] | - | not testable |
| accessibility_atac (n 4) | lr_sig_4 | [-0.0544, -0.0206] | -0.0393 [-0.0565, -0.0179] | - | not testable |
| accessibility_atac (n 4) | lr_sig_5 | [-0.0541, -0.0335] | -0.0397 [-0.0561, -0.0329] | - | not testable |
| accessibility_atac (n 4) | lr_sig_6 | [-0.131, -0.0299] | -0.0446 [-0.144, -0.0297] | - | not testable |
| accessibility_atac (n 4) | lr_sig_7 | [-0.125, -0.0278] | -0.0424 [-0.138, -0.0271] | - | not testable |
| accessibility_atac (n 4) | lr_sig_8 | [-0.121, -0.0245] | -0.0378 [-0.134, -0.024] | - | not testable |
| accessibility_atac (n 4) | lr_sig_9 | [-0.0904, -0.0121] | -0.0248 [-0.1, -0.0118] | - | not testable |
| accessibility_atac (n 4) | lr_sig_10 | [-0.0208, -0.00372] | -0.013 [-0.0216, -0.00263] | - | not testable |
| accessibility_atac (n 4) | lr_sig_11 | [-0.00944, 0.0101] | 0.00258 [-0.0114, 0.0113] | - | not testable |
| accessibility_dnase (n 16) | d_zero_frac | [0.0496, 0.208] | 0.176 [0.166, 0.196] | - | not testable |
| accessibility_dnase (n 16) | d_top1_share | [0.000422, 0.00566] | 0.00201 [0.00098, 0.00237] | - | not testable |
| accessibility_dnase (n 16) | d_gc_slope | [-0.0178, 0.0122] | -0.00207 [-0.0139, 0.00329] | - | not testable |
| accessibility_dnase (n 16) | d_map_slope | [-0.0312, 0.0349] | 0.00838 [-0.0121, 0.0205] | - | not testable |
| accessibility_dnase (n 16) | d_q50_cpm | [-0.473, 0.3] | -3.62e-05 [-0.000393, 0.0371] | - | not testable |
| accessibility_dnase (n 16) | d_q90_cpm | [-0.135, 0.474] | 0.0382 [4.62e-05, 0.229] | - | not testable |
| accessibility_dnase (n 16) | d_q99_cpm | [-0.00104, 0.681] | 0.218 [0.00421, 0.292] | - | not testable |
| accessibility_dnase (n 16) | d_q999_cpm | [-0.0725, 0.699] | 0.149 [0.00288, 0.243] | - | not testable |
| accessibility_dnase (n 16) | d_acf_25bp | [-0.0284, -0.0182] | -0.0242 [-0.0266, -0.0221] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100bp | [-0.105, -0.0647] | -0.0843 [-0.0974, -0.0767] | - | not testable |
| accessibility_dnase (n 16) | d_acf_1kb | [-0.089, -0.0457] | -0.0599 [-0.0703, -0.0523] | - | not testable |
| accessibility_dnase (n 16) | d_acf_10kb | [-0.0524, -0.02] | -0.0329 [-0.0408, -0.0275] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100kb | [-0.0373, -0.0117] | -0.0209 [-0.03, -0.0175] | - | not testable |
| accessibility_dnase (n 16) | lr_map_0 | [-0.00312, 0.00222] | 0.000201 [-0.00148, 0.000751] | - | not testable |
| accessibility_dnase (n 16) | lr_map_1 | [-0.00206, 0.00368] | 0.00116 [-0.000616, 0.00202] | - | not testable |
| accessibility_dnase (n 16) | lr_map_2 | [-0.00458, 0.00414] | 0.000766 [-0.00224, 0.00272] | - | not testable |
| accessibility_dnase (n 16) | lr_map_3 | [-0.00519, 0.00858] | 2.59e-06 [-0.00133, 0.00281] | - | not testable |
| accessibility_dnase (n 16) | lr_map_4 | [-0.00377, 0.00659] | -0.00102 [-0.00299, 0.00281] | - | not testable |
| accessibility_dnase (n 16) | lr_map_5 | [-0.00236, 0.00217] | 0.000876 [0.000117, 0.00167] | - | not testable |
| accessibility_dnase (n 16) | lr_map_6 | [-0.00295, 0.00303] | 0.000573 [-0.00094, 0.00158] | - | not testable |
| accessibility_dnase (n 16) | lr_map_7 | [-0.00336, 0.00422] | 0.000145 [-0.00135, 0.00179] | - | not testable |
| accessibility_dnase (n 16) | lr_map_8 | [-0.0137, 0.0224] | 0.00363 [-0.00533, 0.0106] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_0 | [0, 0.00109] | 0 [0, 0] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_1 | [-0.00285, 0.00138] | 0 [-0.000651, 0] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_2 | [-0.00501, 0.00133] | 0 [-0.000307, 0.000856] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_3 | [-0.00647, 0.0081] | 0.000883 [-0.00121, 0.00461] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_4 | [-0.00794, 0.00684] | 0.000769 [-0.0035, 0.00358] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_5 | [-0.0054, 0.00629] | 0.000241 [-0.00237, 0.00201] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_6 | [-0.00477, 0.00938] | 0.000989 [-0.00203, 0.00426] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_7 | [-0.00689, 0.00414] | -0.000509 [-0.00333, 0.00143] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_8 | [-0.00385, 0.0071] | 5.53e-06 [-0.00112, 0.00248] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_9 | [-0.00415, 0.00412] | 0.000517 [-0.000813, 0.00226] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_10 | [-0.006, 0.00539] | -0.000828 [-0.00252, 0.00128] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_11 | [-0.00632, 0.00713] | 0.000337 [-0.00175, 0.00332] | - | not testable |
| broad_histone (n 66) | d_zero_frac | [0.0527, 0.195] | 0.152 [0.134, 0.163] | 0.146 | pass |
| broad_histone (n 66) | d_top1_share | [0.00176, 0.0165] | 0.00619 [0.0051, 0.0082] | 0.00464 | pass |
| broad_histone (n 66) | d_gc_slope | [-0.0341, 0.0394] | 0.000632 [-0.00473, 0.00811] | -0.00328 | pass |
| broad_histone (n 66) | d_map_slope | [-0.0442, 0.0415] | 0.00152 [-0.00805, 0.00509] | -0.000888 | pass |
| broad_histone (n 66) | d_q50_cpm | [-0.596, 0.25] | -0.000225 [-0.101, 0] | -6.88e-05 | pass |
| broad_histone (n 66) | d_q90_cpm | [-0.00326, 0.678] | 0.102 [0.00273, 0.197] | 0.041 | pass |
| broad_histone (n 66) | d_q99_cpm | [0.00236, 1.03] | 0.33 [0.28, 0.475] | 0.311 | pass |
| broad_histone (n 66) | d_q999_cpm | [0.00414, 1.81] | 0.513 [0.389, 0.663] | 0.401 | pass |
| broad_histone (n 66) | d_acf_25bp | [-0.0338, -0.0136] | -0.0215 [-0.0234, -0.0192] | -0.0213 | pass |
| broad_histone (n 66) | d_acf_100bp | [-0.108, -0.0508] | -0.0738 [-0.08, -0.0695] | -0.0731 | pass |
| broad_histone (n 66) | d_acf_1kb | [-0.126, -0.0537] | -0.0864 [-0.0937, -0.0804] | -0.0929 | pass |
| broad_histone (n 66) | d_acf_10kb | [-0.1, -0.0337] | -0.0624 [-0.0728, -0.0522] | -0.0692 | pass |
| broad_histone (n 66) | d_acf_100kb | [-0.0582, -0.0192] | -0.0359 [-0.0398, -0.0314] | -0.0373 | pass |
| broad_histone (n 66) | lr_map_0 | [-0.00307, 0.0023] | -4.97e-05 [-0.000456, 0.000783] | -0.000829 | pass |
| broad_histone (n 66) | lr_map_1 | [-0.0041, 0.00404] | 0.00024 [-0.000432, 0.000898] | 4.35e-05 | pass |
| broad_histone (n 66) | lr_map_2 | [-0.00608, 0.00556] | 0.000514 [-0.000317, 0.00139] | -0.000178 | pass |
| broad_histone (n 66) | lr_map_3 | [-0.00857, 0.00684] | -0.000203 [-0.00209, 0.00151] | 0.00198 | pass |
| broad_histone (n 66) | lr_map_4 | [-0.00653, 0.00592] | -0.000689 [-0.00181, 0.000911] | -0.00199 | pass |
| broad_histone (n 66) | lr_map_5 | [-0.00562, 0.00512] | 3.11e-05 [-0.00087, 0.00102] | 0.000649 | pass |
| broad_histone (n 66) | lr_map_6 | [-0.00507, 0.00377] | -0.000686 [-0.00119, -0.000191] | 0.00177 | pass |
| broad_histone (n 66) | lr_map_7 | [-0.00857, 0.00703] | 0.00058 [-0.00115, 0.00184] | 0.000958 | pass |
| broad_histone (n 66) | lr_map_8 | [-0.0176, 0.0159] | 0 [-0.000414, 0.00364] | -0.00138 | pass |
| broad_histone (n 66) | lr_sig_0 | [-0.00226, 0.000727] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_1 | [-0.0026, 0.00266] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_2 | [-0.00409, 0.00286] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_3 | [-0.00733, 0.00554] | 0 [0, 0] | 0.000399 | pass |
| broad_histone (n 66) | lr_sig_4 | [-0.00971, 0.00763] | 0 [-3.29e-05, 4.46e-06] | 0.000184 | pass |
| broad_histone (n 66) | lr_sig_5 | [-0.00909, 0.00728] | -4.67e-05 [-0.00111, 0.000674] | 0.000979 | pass |
| broad_histone (n 66) | lr_sig_6 | [-0.0112, 0.00993] | 0.00036 [-0.00124, 0.00193] | 2.93e-05 | pass |
| broad_histone (n 66) | lr_sig_7 | [-0.00671, 0.00996] | 0.000389 [-0.000892, 0.00108] | -9.66e-05 | pass |
| broad_histone (n 66) | lr_sig_8 | [-0.0051, 0.00979] | 0.000812 [6.7e-05, 0.00178] | -0.000557 | pass |
| broad_histone (n 66) | lr_sig_9 | [-0.00343, 0.00466] | 3.59e-05 [-0.000612, 0.000684] | 0.000213 | pass |
| broad_histone (n 66) | lr_sig_10 | [-0.00955, 0.00789] | -0.000701 [-0.00249, 0.000251] | -0.0017 | pass |
| broad_histone (n 66) | lr_sig_11 | [-0.0182, 0.0137] | -0.000998 [-0.00246, 0.00189] | 0.00475 | pass |
| control (n 35) | d_zero_frac | [0.0153, 0.213] | 0.162 [0.141, 0.191] | - | not testable |
| control (n 35) | d_top1_share | [0.00382, 0.0259] | 0.0108 [0.00773, 0.0125] | - | not testable |
| control (n 35) | d_gc_slope | [-0.0333, 0.0343] | -0.00334 [-0.00936, 0.00256] | - | not testable |
| control (n 35) | d_map_slope | [-0.104, 0.0564] | 0.000556 [-0.00547, 0.00667] | - | not testable |
| control (n 35) | d_q50_cpm | [-0.713, 0.422] | 0 [-0.000808, 0.000802] | - | not testable |
| control (n 35) | d_q90_cpm | [-0.00339, 0.751] | 0.198 [0.0856, 0.336] | - | not testable |
| control (n 35) | d_q99_cpm | [0.214, 1.49] | 0.63 [0.394, 0.745] | - | not testable |
| control (n 35) | d_q999_cpm | [0.266, 2.85] | 0.79 [0.681, 1.19] | - | not testable |
| control (n 35) | d_acf_25bp | [-0.031, -0.01] | -0.02 [-0.0218, -0.018] | - | not testable |
| control (n 35) | d_acf_100bp | [-0.0929, -0.0375] | -0.0661 [-0.0732, -0.0632] | - | not testable |
| control (n 35) | d_acf_1kb | [-0.122, -0.0322] | -0.07 [-0.0876, -0.0636] | - | not testable |
| control (n 35) | d_acf_10kb | [-0.106, -0.0231] | -0.0563 [-0.0661, -0.0473] | - | not testable |
| control (n 35) | d_acf_100kb | [-0.0556, -0.0147] | -0.0358 [-0.0421, -0.0301] | - | not testable |
| control (n 35) | lr_map_0 | [-0.00912, 0.00367] | 0.000683 [-0.000671, 0.00142] | - | not testable |
| control (n 35) | lr_map_1 | [-0.0108, 0.00456] | -0.00018 [-0.00134, 9.97e-05] | - | not testable |
| control (n 35) | lr_map_2 | [-0.0127, 0.00521] | 0.000364 [-0.00263, 0.00165] | - | not testable |
| control (n 35) | lr_map_3 | [-0.00989, 0.0076] | -0.00152 [-0.00365, 0.00108] | - | not testable |
| control (n 35) | lr_map_4 | [-0.00969, 0.00683] | -0.00186 [-0.00449, 0.00098] | - | not testable |
| control (n 35) | lr_map_5 | [-0.00765, 0.00359] | -0.000436 [-0.00171, 0.000495] | - | not testable |
| control (n 35) | lr_map_6 | [-0.00618, 0.00464] | -0.000427 [-0.000819, 0.000935] | - | not testable |
| control (n 35) | lr_map_7 | [-0.00666, 0.00488] | -0.000426 [-0.00215, 0.000896] | - | not testable |
| control (n 35) | lr_map_8 | [-0.0167, 0.0113] | 0 [-0.00226, 0.00327] | - | not testable |
| control (n 35) | lr_sig_0 | [-0.00867, 0.0018] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_1 | [-0.0139, 0.00336] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_2 | [-0.0105, 0.0047] | 0 [-0.000775, 0] | - | not testable |
| control (n 35) | lr_sig_3 | [-0.0171, 0.0049] | 0 [-0.00117, 0] | - | not testable |
| control (n 35) | lr_sig_4 | [-0.015, 0.00545] | 0 [-0.000652, 0.000911] | - | not testable |
| control (n 35) | lr_sig_5 | [-0.014, 0.0132] | 0.00106 [0, 0.00245] | - | not testable |
| control (n 35) | lr_sig_6 | [-0.0191, 0.00497] | -0.0004 [-0.00177, 0.00127] | - | not testable |
| control (n 35) | lr_sig_7 | [-0.0139, 0.00507] | -0.000452 [-0.00194, 0.000986] | - | not testable |
| control (n 35) | lr_sig_8 | [-0.012, 0.00844] | 0.000264 [-0.00187, 0.00116] | - | not testable |
| control (n 35) | lr_sig_9 | [-0.0087, 0.00546] | 0.000424 [-0.000809, 0.00203] | - | not testable |
| control (n 35) | lr_sig_10 | [-0.0194, 0.00976] | -0.000371 [-0.00305, 0.00256] | - | not testable |
| control (n 35) | lr_sig_11 | [-0.0412, 0.0249] | 0.00373 [-0.00726, 0.00816] | - | not testable |
| narrow_histone (n 119) | d_zero_frac | [0.0794, 0.196] | 0.136 [0.125, 0.144] | 0.126 | pass |
| narrow_histone (n 119) | d_top1_share | [0.000879, 0.0186] | 0.00551 [0.0051, 0.0064] | 0.00668 | pass |
| narrow_histone (n 119) | d_gc_slope | [-0.0539, 0.06] | -0.00135 [-0.00486, 0.00574] | -0.00429 | pass |
| narrow_histone (n 119) | d_map_slope | [-0.0868, 0.0429] | -0.00262 [-0.00897, 0.00299] | -0.0157 | pass |
| narrow_histone (n 119) | d_q50_cpm | [-0.493, 0.0148] | -1.58e-05 [-0.0866, 0] | -0.000139 | pass |
| narrow_histone (n 119) | d_q90_cpm | [-0.411, 0.778] | 0.00368 [0.00176, 0.147] | 0.00236 | pass |
| narrow_histone (n 119) | d_q99_cpm | [-0.0132, 1.67] | 0.385 [0.326, 0.499] | 0.369 | pass |
| narrow_histone (n 119) | d_q999_cpm | [-0.146, 1.91] | 0.507 [0.38, 0.585] | 0.703 | pass |
| narrow_histone (n 119) | d_acf_25bp | [-0.0371, -0.0137] | -0.0222 [-0.0241, -0.0212] | -0.0255 | pass |
| narrow_histone (n 119) | d_acf_100bp | [-0.115, -0.0493] | -0.0737 [-0.0782, -0.0712] | -0.0868 | pass |
| narrow_histone (n 119) | d_acf_1kb | [-0.0991, -0.0482] | -0.0724 [-0.0753, -0.0698] | -0.0755 | pass |
| narrow_histone (n 119) | d_acf_10kb | [-0.0673, -0.0143] | -0.0479 [-0.0503, -0.0438] | -0.0503 | pass |
| narrow_histone (n 119) | d_acf_100kb | [-0.0482, -0.00908] | -0.0327 [-0.0352, -0.0306] | -0.034 | pass |
| narrow_histone (n 119) | lr_map_0 | [-0.0024, 0.00265] | 0.000242 [2.83e-05, 0.000621] | -0.000254 | pass |
| narrow_histone (n 119) | lr_map_1 | [-0.00466, 0.00342] | -6.97e-06 [-0.000311, 0.000375] | -0.000404 | pass |
| narrow_histone (n 119) | lr_map_2 | [-0.00638, 0.0051] | -0.000778 [-0.00142, 0.000157] | 0.000439 | pass |
| narrow_histone (n 119) | lr_map_3 | [-0.0089, 0.0096] | 0.000246 [-0.00118, 0.00111] | -0.00134 | pass |
| narrow_histone (n 119) | lr_map_4 | [-0.00799, 0.0065] | -9.08e-05 [-0.000958, 0.000505] | 0.000873 | pass |
| narrow_histone (n 119) | lr_map_5 | [-0.00361, 0.00415] | 0.000243 [-0.000392, 0.000579] | -0.000306 | pass |
| narrow_histone (n 119) | lr_map_6 | [-0.0055, 0.00425] | -7.17e-07 [-0.000482, 0.000483] | 6.06e-05 | pass |
| narrow_histone (n 119) | lr_map_7 | [-0.0061, 0.00495] | -0.000128 [-0.00053, 0.000291] | 0.000238 | pass |
| narrow_histone (n 119) | lr_map_8 | [-0.0196, 0.0182] | -1.93e-07 [-0.00174, 0] | -0.00257 | pass |
| narrow_histone (n 119) | lr_sig_0 | [-9.28e-05, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_1 | [-0.00312, 0.000829] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_2 | [-0.00368, 0.00484] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_3 | [-0.00442, 0.00589] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_4 | [-0.0067, 0.00647] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_5 | [-0.00761, 0.00687] | 0 [-0.000589, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_6 | [-0.00852, 0.00645] | 0 [0, 0.000738] | 0 | pass |
| narrow_histone (n 119) | lr_sig_7 | [-0.00788, 0.00823] | -0.000334 [-0.000899, 0.000604] | -0.00021 | pass |
| narrow_histone (n 119) | lr_sig_8 | [-0.00773, 0.00934] | -2.31e-05 [-0.000825, 0.000334] | -0.000505 | pass |
| narrow_histone (n 119) | lr_sig_9 | [-0.00652, 0.00546] | 0.000302 [-0.000603, 0.00112] | -0.000774 | pass |
| narrow_histone (n 119) | lr_sig_10 | [-0.0092, 0.00856] | -0.000353 [-0.000943, 0.000634] | -0.000526 | pass |
| narrow_histone (n 119) | lr_sig_11 | [-0.0158, 0.0209] | -0.000339 [-0.00155, 0.00104] | 0.00105 | pass |

## depth0.25

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 4) | d_zero_frac | [0.309, 0.391] | 0.353 [0.306, 0.392] | - | not testable |
| accessibility_atac (n 4) | d_top1_share | [0.00367, 0.0247] | 0.0119 [0.00314, 0.0261] | - | not testable |
| accessibility_atac (n 4) | d_gc_slope | [-0.0133, 0.0847] | 0.0171 [-0.0135, 0.0914] | - | not testable |
| accessibility_atac (n 4) | d_map_slope | [-0.0021, 0.0043] | 0.000394 [-0.00251, 0.00497] | - | not testable |
| accessibility_atac (n 4) | d_q50_cpm | [-0.345, 0.159] | -0.00031 [-0.406, 0.186] | - | not testable |
| accessibility_atac (n 4) | d_q90_cpm | [0.305, 1.5] | 0.635 [0.267, 1.64] | - | not testable |
| accessibility_atac (n 4) | d_q99_cpm | [0.314, 2.26] | 0.764 [0.298, 2.46] | - | not testable |
| accessibility_atac (n 4) | d_q999_cpm | [0.246, 1.23] | 0.59 [0.24, 1.28] | - | not testable |
| accessibility_atac (n 4) | d_acf_25bp | [-0.035, -0.0273] | -0.032 [-0.0352, -0.0268] | - | not testable |
| accessibility_atac (n 4) | d_acf_100bp | [-0.138, -0.1] | -0.128 [-0.139, -0.0967] | - | not testable |
| accessibility_atac (n 4) | d_acf_1kb | [-0.171, -0.115] | -0.147 [-0.175, -0.11] | - | not testable |
| accessibility_atac (n 4) | d_acf_10kb | [-0.095, -0.0602] | -0.0727 [-0.0989, -0.058] | - | not testable |
| accessibility_atac (n 4) | d_acf_100kb | [-0.0664, -0.0356] | -0.0456 [-0.0691, -0.0348] | - | not testable |
| accessibility_atac (n 4) | lr_map_0 | [-0.105, -0.0653] | -0.0803 [-0.107, -0.0646] | - | not testable |
| accessibility_atac (n 4) | lr_map_1 | [-0.0765, -0.0519] | -0.066 [-0.0772, -0.0506] | - | not testable |
| accessibility_atac (n 4) | lr_map_2 | [-0.0635, -0.0446] | -0.0572 [-0.0645, -0.0425] | - | not testable |
| accessibility_atac (n 4) | lr_map_3 | [-0.0346, -0.0104] | -0.0189 [-0.037, -0.00917] | - | not testable |
| accessibility_atac (n 4) | lr_map_4 | [-0.0256, 0.00143] | -0.0179 [-0.0269, 0.0048] | - | not testable |
| accessibility_atac (n 4) | lr_map_5 | [-0.0476, -0.00716] | -0.0313 [-0.0486, -0.00473] | - | not testable |
| accessibility_atac (n 4) | lr_map_6 | [-0.0439, 0.000667] | -0.0313 [-0.0444, 0.0046] | - | not testable |
| accessibility_atac (n 4) | lr_map_7 | [-0.0669, -0.00306] | -0.0211 [-0.0746, -0.000283] | - | not testable |
| accessibility_atac (n 4) | lr_map_8 | [-0.037, 0.0082] | -0.0302 [-0.0373, 0.014] | - | not testable |
| accessibility_atac (n 4) | lr_sig_0 | [-0.000907, 0.00309] | 0 [-0.00107, 0.00363] | - | not testable |
| accessibility_atac (n 4) | lr_sig_1 | [-0.0136, 0.00473] | -0.00629 [-0.0137, 0.00557] | - | not testable |
| accessibility_atac (n 4) | lr_sig_2 | [-0.0354, -0.00308] | -0.0254 [-0.0363, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_3 | [-0.0557, -0.00395] | -0.0477 [-0.0562, 0.00283] | - | not testable |
| accessibility_atac (n 4) | lr_sig_4 | [-0.0755, -0.0175] | -0.0674 [-0.0761, -0.00956] | - | not testable |
| accessibility_atac (n 4) | lr_sig_5 | [-0.0983, -0.0454] | -0.075 [-0.102, -0.041] | - | not testable |
| accessibility_atac (n 4) | lr_sig_6 | [-0.148, -0.084] | -0.103 [-0.153, -0.0839] | - | not testable |
| accessibility_atac (n 4) | lr_sig_7 | [-0.165, -0.0916] | -0.111 [-0.172, -0.0914] | - | not testable |
| accessibility_atac (n 4) | lr_sig_8 | [-0.202, -0.0841] | -0.119 [-0.213, -0.0816] | - | not testable |
| accessibility_atac (n 4) | lr_sig_9 | [-0.232, -0.0456] | -0.0971 [-0.25, -0.0424] | - | not testable |
| accessibility_atac (n 4) | lr_sig_10 | [-0.0713, -0.000788] | -0.0341 [-0.0721, -0.000665] | - | not testable |
| accessibility_atac (n 4) | lr_sig_11 | [-0.0131, 0.0198] | -0.00296 [-0.0148, 0.0238] | - | not testable |
| accessibility_dnase (n 16) | d_zero_frac | [0.181, 0.395] | 0.372 [0.353, 0.382] | - | not testable |
| accessibility_dnase (n 16) | d_top1_share | [0.00254, 0.0161] | 0.00582 [0.00401, 0.00776] | - | not testable |
| accessibility_dnase (n 16) | d_gc_slope | [-0.0288, 0.0393] | -0.00089 [-0.00999, 0.0093] | - | not testable |
| accessibility_dnase (n 16) | d_map_slope | [-0.0908, 0.0784] | -0.00758 [-0.0422, 0.0138] | - | not testable |
| accessibility_dnase (n 16) | d_q50_cpm | [-0.496, 0.0184] | -0.389 [-0.446, -0.272] | - | not testable |
| accessibility_dnase (n 16) | d_q90_cpm | [-0.001, 0.665] | 0.45 [0.275, 0.49] | - | not testable |
| accessibility_dnase (n 16) | d_q99_cpm | [-0.224, 1.44] | 0.268 [0.146, 0.567] | - | not testable |
| accessibility_dnase (n 16) | d_q999_cpm | [-0.212, 1.61] | 0.422 [-0.0159, 0.91] | - | not testable |
| accessibility_dnase (n 16) | d_acf_25bp | [-0.056, -0.0419] | -0.0468 [-0.0524, -0.043] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100bp | [-0.21, -0.145] | -0.168 [-0.178, -0.156] | - | not testable |
| accessibility_dnase (n 16) | d_acf_1kb | [-0.169, -0.0904] | -0.122 [-0.144, -0.102] | - | not testable |
| accessibility_dnase (n 16) | d_acf_10kb | [-0.107, -0.0431] | -0.0702 [-0.0862, -0.053] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100kb | [-0.0752, -0.0239] | -0.0422 [-0.0589, -0.0355] | - | not testable |
| accessibility_dnase (n 16) | lr_map_0 | [-0.00322, 0.0019] | -0.000144 [-0.00105, 0.000526] | - | not testable |
| accessibility_dnase (n 16) | lr_map_1 | [-0.00541, 0.00591] | 0.000582 [-0.00135, 0.00175] | - | not testable |
| accessibility_dnase (n 16) | lr_map_2 | [-0.00594, 0.00726] | 0.00128 [-0.000947, 0.00316] | - | not testable |
| accessibility_dnase (n 16) | lr_map_3 | [-0.00983, 0.0119] | -0.000152 [-0.00173, 0.00471] | - | not testable |
| accessibility_dnase (n 16) | lr_map_4 | [-0.00851, 0.00526] | 0.000773 [-0.0025, 0.00241] | - | not testable |
| accessibility_dnase (n 16) | lr_map_5 | [-0.00171, 0.00386] | 0.000918 [-0.00123, 0.00153] | - | not testable |
| accessibility_dnase (n 16) | lr_map_6 | [-0.00435, 0.00397] | 0.000687 [-0.000621, 0.00154] | - | not testable |
| accessibility_dnase (n 16) | lr_map_7 | [-0.00623, 0.00423] | -0.000505 [-0.00268, 0.000381] | - | not testable |
| accessibility_dnase (n 16) | lr_map_8 | [-0.0203, 0.0288] | 0.00241 [-0.00672, 0.0114] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_0 | [0, 0.00176] | 0 [0, 0] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_1 | [-0.00444, 0.00224] | 0 [0, 0.000151] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_2 | [-0.00308, 0.00607] | 0.000811 [0, 0.00261] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_3 | [-0.00714, 0.00717] | -0.000215 [-0.00453, 0.00304] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_4 | [-0.00817, 0.0087] | 0.00032 [-0.00246, 0.00605] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_5 | [-0.0128, 0.00805] | -0.00195 [-0.00425, 0.00271] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_6 | [-0.00659, 0.0109] | 0.000163 [-0.00177, 0.0048] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_7 | [-0.00925, 0.00422] | 0.00065 [-0.00297, 0.00148] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_8 | [-0.00724, 0.00619] | -0.000457 [-0.00232, 0.00172] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_9 | [-0.00747, 0.00967] | 0.0016 [-0.00298, 0.0061] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_10 | [-0.0102, 0.0102] | -0.00285 [-0.00638, 0.00324] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_11 | [-0.0122, 0.0195] | 0.000326 [-0.0019, 0.00409] | - | not testable |
| broad_histone (n 66) | d_zero_frac | [0.194, 0.375] | 0.282 [0.271, 0.314] | 0.294 | pass |
| broad_histone (n 66) | d_top1_share | [0.00709, 0.0446] | 0.0187 [0.0144, 0.0229] | 0.0126 | pass |
| broad_histone (n 66) | d_gc_slope | [-0.082, 0.074] | -0.00395 [-0.0101, 0.00645] | -0.0153 | pass |
| broad_histone (n 66) | d_map_slope | [-0.152, 0.0699] | -0.0167 [-0.0234, -0.000346] | -0.016 | pass |
| broad_histone (n 66) | d_q50_cpm | [-0.637, 0.000448] | -0.236 [-0.341, -0.0832] | -0.267 | pass |
| broad_histone (n 66) | d_q90_cpm | [-0.394, 1.65] | 0.45 [0.302, 0.565] | 0.403 | pass |
| broad_histone (n 66) | d_q99_cpm | [0.245, 2.71] | 0.976 [0.813, 1.23] | 0.764 | pass |
| broad_histone (n 66) | d_q999_cpm | [0.525, 4.15] | 1.76 [1.32, 1.97] | 1.38 | pass |
| broad_histone (n 66) | d_acf_25bp | [-0.0628, -0.0303] | -0.0414 [-0.046, -0.0378] | -0.0438 | pass |
| broad_histone (n 66) | d_acf_100bp | [-0.204, -0.105] | -0.147 [-0.156, -0.138] | -0.157 | pass |
| broad_histone (n 66) | d_acf_1kb | [-0.239, -0.113] | -0.167 [-0.188, -0.151] | -0.184 | pass |
| broad_histone (n 66) | d_acf_10kb | [-0.199, -0.0693] | -0.118 [-0.14, -0.104] | -0.147 | pass |
| broad_histone (n 66) | d_acf_100kb | [-0.126, -0.0403] | -0.0697 [-0.0797, -0.0644] | -0.0862 | pass |
| broad_histone (n 66) | lr_map_0 | [-0.00375, 0.00341] | 0.000486 [0.000107, 0.000796] | -0.000719 | pass |
| broad_histone (n 66) | lr_map_1 | [-0.00413, 0.00556] | 0.000276 [-0.000856, 0.00109] | -0.000874 | pass |
| broad_histone (n 66) | lr_map_2 | [-0.00542, 0.0087] | 0.000735 [-0.000772, 0.00241] | -7.19e-05 | pass |
| broad_histone (n 66) | lr_map_3 | [-0.00974, 0.0105] | -0.00157 [-0.00256, 0.000935] | 0.00376 | pass |
| broad_histone (n 66) | lr_map_4 | [-0.00956, 0.00986] | 0.000552 [-0.00149, 0.00187] | 0.000295 | pass |
| broad_histone (n 66) | lr_map_5 | [-0.00765, 0.00552] | -7.53e-05 [-0.00132, 0.000524] | -0.000735 | pass |
| broad_histone (n 66) | lr_map_6 | [-0.00838, 0.00532] | -0.00078 [-0.00151, 0.000651] | 0.00112 | pass |
| broad_histone (n 66) | lr_map_7 | [-0.00697, 0.00792] | 9.51e-05 [-0.00118, 0.00167] | -9.77e-05 | pass |
| broad_histone (n 66) | lr_map_8 | [-0.0263, 0.0197] | -2.49e-06 [-0.00285, 0.000791] | -0.00731 | pass |
| broad_histone (n 66) | lr_sig_0 | [-0.000915, 0.00225] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_1 | [-0.00269, 0.00207] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_2 | [-0.00342, 0.00337] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_3 | [-0.0071, 0.00793] | 0 [0, 0] | 0.00178 | pass |
| broad_histone (n 66) | lr_sig_4 | [-0.00684, 0.00923] | 0 [-0.000324, 0] | 0.0012 | pass |
| broad_histone (n 66) | lr_sig_5 | [-0.0114, 0.0135] | -0.000934 [-0.0024, 0.000492] | -0.00124 | pass |
| broad_histone (n 66) | lr_sig_6 | [-0.0133, 0.0109] | 0.000789 [-0.000545, 0.00445] | -7.05e-05 | pass |
| broad_histone (n 66) | lr_sig_7 | [-0.00843, 0.0157] | 0.00147 [-0.000896, 0.00349] | -0.00013 | pass |
| broad_histone (n 66) | lr_sig_8 | [-0.0123, 0.0136] | 0.00129 [-0.000487, 0.00366] | -0.000971 | pass |
| broad_histone (n 66) | lr_sig_9 | [-0.0124, 0.00852] | -0.000771 [-0.00221, 0.00115] | 0.000296 | pass |
| broad_histone (n 66) | lr_sig_10 | [-0.0111, 0.0326] | 0.000694 [-0.00253, 0.00268] | 0.000623 | pass |
| broad_histone (n 66) | lr_sig_11 | [-0.0404, 0.0372] | 0.0021 [-0.00651, 0.00625] | 0.00685 | pass |
| control (n 35) | d_zero_frac | [0.0965, 0.411] | 0.346 [0.29, 0.373] | - | not testable |
| control (n 35) | d_top1_share | [0.0102, 0.0659] | 0.0265 [0.0218, 0.037] | - | not testable |
| control (n 35) | d_gc_slope | [-0.0636, 0.065] | 0.00235 [-0.0134, 0.00986] | - | not testable |
| control (n 35) | d_map_slope | [-0.151, 0.077] | 0.00369 [-0.0197, 0.0246] | - | not testable |
| control (n 35) | d_q50_cpm | [-0.727, 0.0664] | -0.387 [-0.495, -0.0771] | - | not testable |
| control (n 35) | d_q90_cpm | [-0.000184, 2.24] | 0.456 [0.36, 0.697] | - | not testable |
| control (n 35) | d_q99_cpm | [0.625, 3.16] | 1.44 [1.17, 1.89] | - | not testable |
| control (n 35) | d_q999_cpm | [0.83, 5.76] | 2.33 [1.95, 3.56] | - | not testable |
| control (n 35) | d_acf_25bp | [-0.0592, -0.0138] | -0.0335 [-0.0407, -0.0311] | - | not testable |
| control (n 35) | d_acf_100bp | [-0.18, -0.0547] | -0.113 [-0.133, -0.104] | - | not testable |
| control (n 35) | d_acf_1kb | [-0.226, -0.0479] | -0.124 [-0.134, -0.105] | - | not testable |
| control (n 35) | d_acf_10kb | [-0.19, -0.0357] | -0.0998 [-0.113, -0.077] | - | not testable |
| control (n 35) | d_acf_100kb | [-0.101, -0.0224] | -0.064 [-0.0715, -0.052] | - | not testable |
| control (n 35) | lr_map_0 | [-0.0203, 0.00521] | 0.000439 [-0.000937, 0.00135] | - | not testable |
| control (n 35) | lr_map_1 | [-0.0266, 0.00403] | -0.000554 [-0.0033, 0.00168] | - | not testable |
| control (n 35) | lr_map_2 | [-0.0306, 0.00486] | -0.00137 [-0.00383, -0.000173] | - | not testable |
| control (n 35) | lr_map_3 | [-0.026, 0.0128] | -0.00133 [-0.00432, 0.00226] | - | not testable |
| control (n 35) | lr_map_4 | [-0.0214, 0.0113] | 0.000197 [-0.00197, 0.00154] | - | not testable |
| control (n 35) | lr_map_5 | [-0.0177, 0.00461] | -0.00022 [-0.00129, 0.00109] | - | not testable |
| control (n 35) | lr_map_6 | [-0.0117, 0.00482] | -0.000704 [-0.00186, 0.000321] | - | not testable |
| control (n 35) | lr_map_7 | [-0.00721, 0.00782] | -0.00152 [-0.0026, 0.000292] | - | not testable |
| control (n 35) | lr_map_8 | [-0.0206, 0.0268] | -0.0019 [-0.00334, 0.00331] | - | not testable |
| control (n 35) | lr_sig_0 | [-0.0171, 0.00363] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_1 | [-0.0297, 0.0034] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_2 | [-0.0319, 0.00817] | 0 [-0.00142, 0] | - | not testable |
| control (n 35) | lr_sig_3 | [-0.0312, 0.00773] | 0 [-0.000433, 0.000638] | - | not testable |
| control (n 35) | lr_sig_4 | [-0.0259, 0.00789] | 0 [-0.0029, 0.000824] | - | not testable |
| control (n 35) | lr_sig_5 | [-0.0295, 0.00987] | -0.00132 [-0.00258, 0.00152] | - | not testable |
| control (n 35) | lr_sig_6 | [-0.0294, 0.0132] | -0.00224 [-0.00397, 0.00202] | - | not testable |
| control (n 35) | lr_sig_7 | [-0.0308, 0.00827] | -0.00199 [-0.00276, 0.00111] | - | not testable |
| control (n 35) | lr_sig_8 | [-0.02, 0.00952] | -0.00195 [-0.00279, 0.00123] | - | not testable |
| control (n 35) | lr_sig_9 | [-0.0218, 0.0122] | 0.000723 [-0.00132, 0.00182] | - | not testable |
| control (n 35) | lr_sig_10 | [-0.0384, 0.0176] | -0.00356 [-0.00904, 0.00767] | - | not testable |
| control (n 35) | lr_sig_11 | [-0.0782, 0.0858] | 0.00318 [-0.0127, 0.0195] | - | not testable |
| narrow_histone (n 119) | d_zero_frac | [0.152, 0.376] | 0.269 [0.248, 0.297] | 0.27 | pass |
| narrow_histone (n 119) | d_top1_share | [0.00354, 0.0535] | 0.0164 [0.0146, 0.0194] | 0.0213 | pass |
| narrow_histone (n 119) | d_gc_slope | [-0.0976, 0.164] | 0.00962 [-0.000849, 0.0197] | -0.00709 | pass |
| narrow_histone (n 119) | d_map_slope | [-0.148, 0.064] | -0.00821 [-0.0202, -0.00194] | -0.00107 | pass |
| narrow_histone (n 119) | d_q50_cpm | [-0.591, 0.159] | 0 [-0.254, 0] | -0.0607 | pass |
| narrow_histone (n 119) | d_q90_cpm | [-0.9, 1.61] | 0.298 [0.148, 0.495] | 0.465 | pass |
| narrow_histone (n 119) | d_q99_cpm | [0.00525, 2.7] | 1.05 [0.894, 1.37] | 1.41 | pass |
| narrow_histone (n 119) | d_q999_cpm | [-0.0422, 4.53] | 1.39 [1.11, 1.48] | 1.74 | pass |
| narrow_histone (n 119) | d_acf_25bp | [-0.0699, -0.0266] | -0.0451 [-0.0514, -0.0404] | -0.0532 | pass |
| narrow_histone (n 119) | d_acf_100bp | [-0.219, -0.097] | -0.154 [-0.169, -0.142] | -0.176 | pass |
| narrow_histone (n 119) | d_acf_1kb | [-0.209, -0.0885] | -0.14 [-0.152, -0.136] | -0.151 | pass |
| narrow_histone (n 119) | d_acf_10kb | [-0.145, -0.0268] | -0.0937 [-0.102, -0.0837] | -0.0956 | pass |
| narrow_histone (n 119) | d_acf_100kb | [-0.104, -0.0178] | -0.066 [-0.0735, -0.0586] | -0.0694 | pass |
| narrow_histone (n 119) | lr_map_0 | [-0.00392, 0.004] | 0.000192 [-0.0004, 0.000714] | 0.000697 | pass |
| narrow_histone (n 119) | lr_map_1 | [-0.0053, 0.00514] | -0.000405 [-0.000832, -2.61e-05] | -0.000669 | pass |
| narrow_histone (n 119) | lr_map_2 | [-0.00774, 0.00689] | -0.000309 [-0.00117, 0.000361] | 0.000258 | pass |
| narrow_histone (n 119) | lr_map_3 | [-0.00828, 0.0106] | 0.000625 [-0.000847, 0.00152] | -0.00194 | pass |
| narrow_histone (n 119) | lr_map_4 | [-0.00808, 0.00828] | -0.000124 [-0.00134, 0.000399] | -0.000905 | pass |
| narrow_histone (n 119) | lr_map_5 | [-0.00457, 0.00507] | -0.000453 [-0.000824, 0.00044] | -0.0019 | pass |
| narrow_histone (n 119) | lr_map_6 | [-0.00535, 0.00577] | -0.000444 [-0.000875, -8.43e-07] | 0.000178 | pass |
| narrow_histone (n 119) | lr_map_7 | [-0.00557, 0.0107] | -0.000724 [-0.00141, 0.000258] | -0.000355 | pass |
| narrow_histone (n 119) | lr_map_8 | [-0.0156, 0.0226] | 0 [-0.00233, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_0 | [0, 9.2e-05] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_1 | [-0.00181, 0.00035] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_2 | [-0.00378, 0.00278] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_3 | [-0.00577, 0.00662] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_4 | [-0.00823, 0.00769] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_5 | [-0.00717, 0.00918] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_6 | [-0.0121, 0.0087] | 0 [-0.00097, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_7 | [-0.00948, 0.0136] | 0 [-0.00116, 0.00193] | 0.00285 | pass |
| narrow_histone (n 119) | lr_sig_8 | [-0.0118, 0.0123] | -0.000265 [-0.0018, 0.00169] | -0.00211 | pass |
| narrow_histone (n 119) | lr_sig_9 | [-0.0121, 0.0109] | 0.000337 [-0.000963, 0.00183] | 0.000113 | pass |
| narrow_histone (n 119) | lr_sig_10 | [-0.0248, 0.019] | -0.000694 [-0.00246, 0.00252] | 0.000916 | pass |
| narrow_histone (n 119) | lr_sig_11 | [-0.0433, 0.0311] | -0.000465 [-0.00426, 0.00271] | 0.000773 | pass |

## depth0.125

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 4) | d_zero_frac | [0.511, 0.571] | 0.523 [0.51, 0.578] | - | not testable |
| accessibility_atac (n 4) | d_top1_share | [0.00722, 0.0599] | 0.0275 [0.00583, 0.0635] | - | not testable |
| accessibility_atac (n 4) | d_gc_slope | [-0.0371, 0.106] | 0.00693 [-0.0394, 0.118] | - | not testable |
| accessibility_atac (n 4) | d_map_slope | [-0.00272, 0.00471] | -0.000991 [-0.00278, 0.00548] | - | not testable |
| accessibility_atac (n 4) | d_q50_cpm | [-0.571, -0.408] | -0.475 [-0.578, -0.406] | - | not testable |
| accessibility_atac (n 4) | d_q90_cpm | [0.561, 1.61] | 1.16 [0.519, 1.63] | - | not testable |
| accessibility_atac (n 4) | d_q99_cpm | [0.472, 5.35] | 2.45 [0.297, 5.69] | - | not testable |
| accessibility_atac (n 4) | d_q999_cpm | [0.317, 4.17] | 1.63 [0.231, 4.47] | - | not testable |
| accessibility_atac (n 4) | d_acf_25bp | [-0.0511, -0.0351] | -0.0441 [-0.0514, -0.0345] | - | not testable |
| accessibility_atac (n 4) | d_acf_100bp | [-0.2, -0.121] | -0.169 [-0.201, -0.116] | - | not testable |
| accessibility_atac (n 4) | d_acf_1kb | [-0.244, -0.148] | -0.205 [-0.247, -0.142] | - | not testable |
| accessibility_atac (n 4) | d_acf_10kb | [-0.134, -0.0729] | -0.101 [-0.138, -0.0697] | - | not testable |
| accessibility_atac (n 4) | d_acf_100kb | [-0.0936, -0.0464] | -0.0641 [-0.0971, -0.045] | - | not testable |
| accessibility_atac (n 4) | lr_map_0 | [-0.116, -0.0914] | -0.103 [-0.117, -0.0902] | - | not testable |
| accessibility_atac (n 4) | lr_map_1 | [-0.0764, -0.0635] | -0.0656 [-0.078, -0.0634] | - | not testable |
| accessibility_atac (n 4) | lr_map_2 | [-0.0659, -0.0531] | -0.0576 [-0.0669, -0.0527] | - | not testable |
| accessibility_atac (n 4) | lr_map_3 | [-0.0332, -0.00947] | -0.0273 [-0.0334, -0.00723] | - | not testable |
| accessibility_atac (n 4) | lr_map_4 | [-0.0245, 0.00654] | -0.0124 [-0.0252, 0.00843] | - | not testable |
| accessibility_atac (n 4) | lr_map_5 | [-0.0316, -0.0171] | -0.0282 [-0.0321, -0.0152] | - | not testable |
| accessibility_atac (n 4) | lr_map_6 | [-0.0572, -0.0221] | -0.0298 [-0.0616, -0.0211] | - | not testable |
| accessibility_atac (n 4) | lr_map_7 | [-0.0392, -0.0275] | -0.0315 [-0.0402, -0.0271] | - | not testable |
| accessibility_atac (n 4) | lr_map_8 | [-0.115, -0.0614] | -0.082 [-0.117, -0.061] | - | not testable |
| accessibility_atac (n 4) | lr_sig_0 | [-0.00103, 0] | -0.000189 [-0.00114, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_1 | [-0.011, 0.00748] | -0.00416 [-0.0114, 0.0088] | - | not testable |
| accessibility_atac (n 4) | lr_sig_2 | [-0.0301, -0.00313] | -0.0231 [-0.0309, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_3 | [-0.0594, -0.00326] | -0.0442 [-0.0615, 0.00347] | - | not testable |
| accessibility_atac (n 4) | lr_sig_4 | [-0.0781, -0.0169] | -0.069 [-0.0792, -0.00819] | - | not testable |
| accessibility_atac (n 4) | lr_sig_5 | [-0.087, -0.0327] | -0.0816 [-0.0878, -0.0242] | - | not testable |
| accessibility_atac (n 4) | lr_sig_6 | [-0.116, -0.102] | -0.112 [-0.117, -0.101] | - | not testable |
| accessibility_atac (n 4) | lr_sig_7 | [-0.15, -0.117] | -0.136 [-0.15, -0.116] | - | not testable |
| accessibility_atac (n 4) | lr_sig_8 | [-0.204, -0.138] | -0.172 [-0.205, -0.137] | - | not testable |
| accessibility_atac (n 4) | lr_sig_9 | [-0.272, -0.113] | -0.183 [-0.28, -0.108] | - | not testable |
| accessibility_atac (n 4) | lr_sig_10 | [-0.161, -0.0282] | -0.101 [-0.164, -0.023] | - | not testable |
| accessibility_atac (n 4) | lr_sig_11 | [-0.0336, 0.0308] | -0.00686 [-0.0371, 0.0362] | - | not testable |
| accessibility_dnase (n 16) | d_zero_frac | [0.352, 0.556] | 0.524 [0.467, 0.535] | - | not testable |
| accessibility_dnase (n 16) | d_top1_share | [0.00673, 0.0364] | 0.0139 [0.00949, 0.0185] | - | not testable |
| accessibility_dnase (n 16) | d_gc_slope | [-0.0625, 0.0671] | -0.00492 [-0.0254, 0.00437] | - | not testable |
| accessibility_dnase (n 16) | d_map_slope | [-0.133, 0.0619] | -0.0232 [-0.0455, 0.0192] | - | not testable |
| accessibility_dnase (n 16) | d_q50_cpm | [-0.496, 0.101] | -0.389 [-0.446, -0.294] | - | not testable |
| accessibility_dnase (n 16) | d_q90_cpm | [0.253, 2.6] | 0.651 [0.454, 1.2] | - | not testable |
| accessibility_dnase (n 16) | d_q99_cpm | [0.0323, 3.14] | 0.865 [0.46, 1.35] | - | not testable |
| accessibility_dnase (n 16) | d_q999_cpm | [0.461, 3.06] | 1.62 [1.54, 1.87] | - | not testable |
| accessibility_dnase (n 16) | d_acf_25bp | [-0.0782, -0.057] | -0.067 [-0.0725, -0.0627] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100bp | [-0.29, -0.2] | -0.233 [-0.248, -0.224] | - | not testable |
| accessibility_dnase (n 16) | d_acf_1kb | [-0.231, -0.127] | -0.183 [-0.199, -0.15] | - | not testable |
| accessibility_dnase (n 16) | d_acf_10kb | [-0.154, -0.0587] | -0.1 [-0.12, -0.0751] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100kb | [-0.107, -0.034] | -0.0608 [-0.0854, -0.0476] | - | not testable |
| accessibility_dnase (n 16) | lr_map_0 | [-0.00292, 0.00352] | -0.00203 [-0.0026, 0.00117] | - | not testable |
| accessibility_dnase (n 16) | lr_map_1 | [-0.00374, 0.00614] | -0.000762 [-0.00313, 0.00426] | - | not testable |
| accessibility_dnase (n 16) | lr_map_2 | [-0.00519, 0.00901] | 0.00282 [-0.0031, 0.00475] | - | not testable |
| accessibility_dnase (n 16) | lr_map_3 | [-0.00803, 0.0085] | 0.000883 [-0.00329, 0.00504] | - | not testable |
| accessibility_dnase (n 16) | lr_map_4 | [-0.00542, 0.00816] | 0.00251 [-0.00249, 0.00502] | - | not testable |
| accessibility_dnase (n 16) | lr_map_5 | [-0.00385, 0.00362] | -0.000966 [-0.00212, 0.00106] | - | not testable |
| accessibility_dnase (n 16) | lr_map_6 | [-0.00566, 0.00403] | 0.000868 [-0.00249, 0.00203] | - | not testable |
| accessibility_dnase (n 16) | lr_map_7 | [-0.00331, 0.00372] | -0.000423 [-0.00125, 0.000736] | - | not testable |
| accessibility_dnase (n 16) | lr_map_8 | [-0.0123, 0.0278] | 1.06e-05 [-0.00302, 0.015] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_0 | [0, 0.000643] | 0 [0, 0] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_1 | [-0.000291, 0.00674] | 0 [0, 0] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_2 | [-0.00686, 0.00631] | 0.000688 [-0.000141, 0.00304] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_3 | [-0.00913, 0.00698] | -0.00105 [-0.00656, 0.00346] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_4 | [-0.0063, 0.00602] | 0.0012 [-0.000835, 0.00301] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_5 | [-0.00995, 0.00773] | 0.00192 [-0.00299, 0.00407] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_6 | [-0.0119, 0.00863] | 0.00115 [-0.0053, 0.0044] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_7 | [-0.0134, 0.00772] | -0.0011 [-0.00462, 0.00227] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_8 | [-0.0105, 0.0134] | -0.00115 [-0.00435, 0.00279] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_9 | [-0.0102, 0.017] | 0.00062 [-0.00337, 0.0046] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_10 | [-0.0254, 0.0221] | -0.00201 [-0.00909, 0.0068] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_11 | [-0.0245, 0.0115] | -0.000474 [-0.0117, 0.00568] | - | not testable |
| broad_histone (n 66) | d_zero_frac | [0.299, 0.549] | 0.413 [0.393, 0.44] | 0.443 | pass |
| broad_histone (n 66) | d_top1_share | [0.0152, 0.101] | 0.0399 [0.0309, 0.0509] | 0.0285 | pass |
| broad_histone (n 66) | d_gc_slope | [-0.102, 0.103] | 3.66e-05 [-0.0124, 0.0158] | -0.0251 | pass |
| broad_histone (n 66) | d_map_slope | [-0.181, 0.0906] | -0.0129 [-0.0386, 0.00252] | -0.0206 | pass |
| broad_histone (n 66) | d_q50_cpm | [-0.674, 0.0783] | -0.345 [-0.435, -0.24] | -0.358 | pass |
| broad_histone (n 66) | d_q90_cpm | [-1.27, 3.46] | 0.989 [0.654, 1.23] | 0.684 | pass |
| broad_histone (n 66) | d_q99_cpm | [0.29, 5.67] | 2.2 [1.69, 2.6] | 1.45 | pass |
| broad_histone (n 66) | d_q999_cpm | [1.08, 8.3] | 3.77 [2.99, 4.53] | 2.48 | pass |
| broad_histone (n 66) | d_acf_25bp | [-0.0918, -0.0408] | -0.0569 [-0.0646, -0.0537] | -0.0637 | pass |
| broad_histone (n 66) | d_acf_100bp | [-0.296, -0.148] | -0.207 [-0.229, -0.192] | -0.236 | pass |
| broad_histone (n 66) | d_acf_1kb | [-0.343, -0.152] | -0.234 [-0.264, -0.219] | -0.27 | pass |
| broad_histone (n 66) | d_acf_10kb | [-0.282, -0.0966] | -0.167 [-0.193, -0.145] | -0.227 | pass |
| broad_histone (n 66) | d_acf_100kb | [-0.187, -0.0564] | -0.103 [-0.114, -0.09] | -0.123 | pass |
| broad_histone (n 66) | lr_map_0 | [-0.00474, 0.00466] | -9.89e-06 [-0.00109, 0.000913] | -0.00124 | pass |
| broad_histone (n 66) | lr_map_1 | [-0.00563, 0.00539] | -0.000127 [-0.00104, 0.000847] | 0.000156 | pass |
| broad_histone (n 66) | lr_map_2 | [-0.008, 0.00944] | 0.00115 [-0.000582, 0.00292] | -0.000324 | pass |
| broad_histone (n 66) | lr_map_3 | [-0.0107, 0.0185] | 0.00072 [-0.00187, 0.00278] | 0.000222 | pass |
| broad_histone (n 66) | lr_map_4 | [-0.00968, 0.0114] | 0.000323 [-0.000913, 0.00252] | 0.000296 | pass |
| broad_histone (n 66) | lr_map_5 | [-0.00567, 0.00447] | 0.000584 [-0.000242, 0.00109] | -0.000656 | pass |
| broad_histone (n 66) | lr_map_6 | [-0.00641, 0.00735] | -0.000655 [-0.00138, 0.000559] | 0.000482 | pass |
| broad_histone (n 66) | lr_map_7 | [-0.0116, 0.0115] | -1.25e-06 [-0.00108, 0.00102] | 0.00143 | pass |
| broad_histone (n 66) | lr_map_8 | [-0.0168, 0.0179] | -0.003 [-0.0041, 0] | -0.00896 | pass |
| broad_histone (n 66) | lr_sig_0 | [0, 0.00252] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_1 | [-0.00295, 0.00294] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_2 | [-0.00514, 0.0032] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_3 | [-0.00621, 0.00936] | 0 [0, 0] | 0.000948 | pass |
| broad_histone (n 66) | lr_sig_4 | [-0.00773, 0.00881] | 0 [0, 0.000105] | -0.0016 | pass |
| broad_histone (n 66) | lr_sig_5 | [-0.00975, 0.00922] | 0 [-0.00111, 0.0013] | 0.00285 | pass |
| broad_histone (n 66) | lr_sig_6 | [-0.0103, 0.0101] | 0.000766 [-0.000709, 0.00305] | -0.00187 | pass |
| broad_histone (n 66) | lr_sig_7 | [-0.0121, 0.0145] | 0.00114 [-0.00253, 0.00307] | -0.00181 | pass |
| broad_histone (n 66) | lr_sig_8 | [-0.0127, 0.0127] | 0.00241 [-0.00163, 0.00402] | -0.000559 | pass |
| broad_histone (n 66) | lr_sig_9 | [-0.0164, 0.0125] | -0.00251 [-0.00634, -0.000205] | -0.00381 | pass |
| broad_histone (n 66) | lr_sig_10 | [-0.0298, 0.0442] | 0.00236 [-0.000156, 0.00625] | 0.00698 | pass |
| broad_histone (n 66) | lr_sig_11 | [-0.11, 0.0842] | 0.000108 [-0.0132, 0.0118] | 0.00382 | pass |
| control (n 35) | d_zero_frac | [0.288, 0.579] | 0.481 [0.417, 0.536] | - | not testable |
| control (n 35) | d_top1_share | [0.0207, 0.113] | 0.0522 [0.0443, 0.0601] | - | not testable |
| control (n 35) | d_gc_slope | [-0.0732, 0.0745] | -0.00402 [-0.0173, 0.0185] | - | not testable |
| control (n 35) | d_map_slope | [-0.222, 0.0999] | -0.00718 [-0.065, 0.0209] | - | not testable |
| control (n 35) | d_q50_cpm | [-0.742, 0] | -0.495 [-0.656, -0.384] | - | not testable |
| control (n 35) | d_q90_cpm | [-1.63, 3.57] | 0.95 [0.683, 1.55] | - | not testable |
| control (n 35) | d_q99_cpm | [1.21, 7.02] | 2.88 [2.2, 3.21] | - | not testable |
| control (n 35) | d_q999_cpm | [1.76, 12.7] | 4.76 [3.92, 6.11] | - | not testable |
| control (n 35) | d_acf_25bp | [-0.0737, -0.0172] | -0.0401 [-0.0551, -0.0335] | - | not testable |
| control (n 35) | d_acf_100bp | [-0.231, -0.0712] | -0.136 [-0.172, -0.128] | - | not testable |
| control (n 35) | d_acf_1kb | [-0.293, -0.0567] | -0.155 [-0.182, -0.132] | - | not testable |
| control (n 35) | d_acf_10kb | [-0.246, -0.0405] | -0.124 [-0.147, -0.0959] | - | not testable |
| control (n 35) | d_acf_100kb | [-0.129, -0.025] | -0.0803 [-0.0971, -0.0616] | - | not testable |
| control (n 35) | lr_map_0 | [-0.0494, 0.00514] | -0.000575 [-0.00227, 0.00102] | - | not testable |
| control (n 35) | lr_map_1 | [-0.0494, 0.00606] | -0.000217 [-0.00176, 0.0022] | - | not testable |
| control (n 35) | lr_map_2 | [-0.0491, 0.00601] | -0.00204 [-0.00412, -0.000163] | - | not testable |
| control (n 35) | lr_map_3 | [-0.0526, 0.0115] | 0.00123 [-0.00327, 0.00263] | - | not testable |
| control (n 35) | lr_map_4 | [-0.0354, 0.00849] | 0.0012 [-0.00322, 0.00248] | - | not testable |
| control (n 35) | lr_map_5 | [-0.0117, 0.00948] | 0.000264 [-0.00128, 0.0013] | - | not testable |
| control (n 35) | lr_map_6 | [-0.00966, 0.00856] | 0.000693 [-0.00151, 0.00204] | - | not testable |
| control (n 35) | lr_map_7 | [-0.01, 0.0109] | -0.000793 [-0.00315, 1.98e-06] | - | not testable |
| control (n 35) | lr_map_8 | [-0.023, 0.0224] | 0 [0, 0.00564] | - | not testable |
| control (n 35) | lr_sig_0 | [-0.0163, 0.00408] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_1 | [-0.0431, 0.00482] | 0 [0, 0] | - | not testable |
| control (n 35) | lr_sig_2 | [-0.0522, 0.00751] | 0 [-0.0027, 0] | - | not testable |
| control (n 35) | lr_sig_3 | [-0.0566, 0.00501] | -0.000976 [-0.00384, 0] | - | not testable |
| control (n 35) | lr_sig_4 | [-0.0586, 0.0108] | -0.000417 [-0.00334, 0] | - | not testable |
| control (n 35) | lr_sig_5 | [-0.062, 0.0107] | 0 [-0.00404, 0.00392] | - | not testable |
| control (n 35) | lr_sig_6 | [-0.0539, 0.00783] | -0.00153 [-0.00562, 0.000438] | - | not testable |
| control (n 35) | lr_sig_7 | [-0.0545, 0.00563] | -0.000671 [-0.00385, 0.00164] | - | not testable |
| control (n 35) | lr_sig_8 | [-0.0495, 0.0107] | -0.00131 [-0.00357, 0.00226] | - | not testable |
| control (n 35) | lr_sig_9 | [-0.0447, 0.0125] | 0.00325 [0.000155, 0.00667] | - | not testable |
| control (n 35) | lr_sig_10 | [-0.0738, 0.0415] | -0.00248 [-0.0169, 0.00725] | - | not testable |
| control (n 35) | lr_sig_11 | [-0.159, 0.0966] | 0.00613 [-0.0631, 0.0497] | - | not testable |
| narrow_histone (n 119) | d_zero_frac | [0.194, 0.547] | 0.389 [0.357, 0.416] | 0.383 | pass |
| narrow_histone (n 119) | d_top1_share | [0.00836, 0.109] | 0.0365 [0.0333, 0.0431] | 0.0464 | pass |
| narrow_histone (n 119) | d_gc_slope | [-0.192, 0.213] | 0.0129 [0.00264, 0.0233] | -0.00284 | pass |
| narrow_histone (n 119) | d_map_slope | [-0.188, 0.116] | -0.0179 [-0.0345, 0.000943] | 0.01 | pass |
| narrow_histone (n 119) | d_q50_cpm | [-0.637, 0] | -0.288 [-0.358, 0] | -0.335 | pass |
| narrow_histone (n 119) | d_q90_cpm | [-2.33, 3.21] | 0.672 [0.441, 1.02] | 0.994 | pass |
| narrow_histone (n 119) | d_q99_cpm | [0.145, 7.95] | 2.56 [1.99, 2.91] | 2.36 | pass |
| narrow_histone (n 119) | d_q999_cpm | [-0.182, 9.7] | 2.94 [2.48, 3.51] | 3.82 | pass |
| narrow_histone (n 119) | d_acf_25bp | [-0.0977, -0.033] | -0.0636 [-0.0727, -0.0569] | -0.0728 | pass |
| narrow_histone (n 119) | d_acf_100bp | [-0.316, -0.125] | -0.215 [-0.238, -0.196] | -0.242 | pass |
| narrow_histone (n 119) | d_acf_1kb | [-0.304, -0.113] | -0.206 [-0.22, -0.193] | -0.214 | pass |
| narrow_histone (n 119) | d_acf_10kb | [-0.214, -0.0358] | -0.133 [-0.143, -0.115] | -0.137 | pass |
| narrow_histone (n 119) | d_acf_100kb | [-0.155, -0.0249] | -0.0879 [-0.103, -0.0803] | -0.101 | pass |
| narrow_histone (n 119) | lr_map_0 | [-0.00436, 0.0051] | 0.000413 [-0.000588, 0.000753] | -0.000168 | pass |
| narrow_histone (n 119) | lr_map_1 | [-0.00604, 0.00552] | -0.000124 [-0.000811, 0.000445] | -6.38e-05 | pass |
| narrow_histone (n 119) | lr_map_2 | [-0.00828, 0.00777] | -0.000565 [-0.00161, 0.000517] | 0.000367 | pass |
| narrow_histone (n 119) | lr_map_3 | [-0.00964, 0.0119] | 0.000566 [-0.000982, 0.00136] | 0.000695 | pass |
| narrow_histone (n 119) | lr_map_4 | [-0.0109, 0.0106] | -0.000534 [-0.00153, 0.00018] | 0.000428 | pass |
| narrow_histone (n 119) | lr_map_5 | [-0.00498, 0.006] | 0.000517 [-0.000119, 0.00092] | -0.00148 | pass |
| narrow_histone (n 119) | lr_map_6 | [-0.00615, 0.00587] | -0.000302 [-0.000782, 0.000539] | -0.000638 | pass |
| narrow_histone (n 119) | lr_map_7 | [-0.00703, 0.00839] | -0.00083 [-0.00139, 0] | -0.000358 | pass |
| narrow_histone (n 119) | lr_map_8 | [-0.0185, 0.0178] | 0 [-0.00282, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_0 | [-1.01e-05, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_1 | [-0.00159, 0.0012] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_2 | [-0.00432, 0.00284] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_3 | [-0.00405, 0.00674] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_4 | [-0.00775, 0.00701] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_5 | [-0.01, 0.00888] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_6 | [-0.0114, 0.00885] | 0 [-0.000579, 0.00156] | -0.000891 | pass |
| narrow_histone (n 119) | lr_sig_7 | [-0.0122, 0.0144] | -0.000859 [-0.00199, 0.00119] | -0.00197 | pass |
| narrow_histone (n 119) | lr_sig_8 | [-0.0117, 0.0165] | -0.000166 [-0.00238, 0.000922] | -0.00435 | pass |
| narrow_histone (n 119) | lr_sig_9 | [-0.0132, 0.0146] | -0.000357 [-0.00207, 0.00225] | 0.0013 | pass |
| narrow_histone (n 119) | lr_sig_10 | [-0.0378, 0.0345] | -4.55e-05 [-0.0043, 0.00277] | 0.0039 | pass |
| narrow_histone (n 119) | lr_sig_11 | [-0.061, 0.0696] | 0.000522 [-0.00361, 0.00715] | 0.00343 | pass |

## nodedup

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 4) | d_zero_frac | [0, 0] | 0 [0, 0] | - | not testable |
| accessibility_atac (n 4) | d_top1_share | [0.000838, 0.00818] | 0.00184 [0.000753, 0.00921] | - | not testable |
| accessibility_atac (n 4) | d_gc_slope | [-0.0795, 0.0677] | -0.0385 [-0.0802, 0.0799] | - | not testable |
| accessibility_atac (n 4) | d_map_slope | [-0.0112, -0.000123] | -0.00565 [-0.0115, 0.000152] | - | not testable |
| accessibility_atac (n 4) | d_q50_cpm | [-0.0541, 0.0835] | 0.0185 [-0.0602, 0.0884] | - | not testable |
| accessibility_atac (n 4) | d_q90_cpm | [-0.0334, 0.101] | 0.0734 [-0.0509, 0.105] | - | not testable |
| accessibility_atac (n 4) | d_q99_cpm | [-0.0575, 0.096] | 0.0567 [-0.0719, 0.0972] | - | not testable |
| accessibility_atac (n 4) | d_q999_cpm | [0.13, 1.2] | 0.162 [0.13, 1.38] | - | not testable |
| accessibility_atac (n 4) | d_acf_25bp | [-0.00358, 5.08e-05] | -0.00131 [-0.00382, 0.00013] | - | not testable |
| accessibility_atac (n 4) | d_acf_100bp | [-0.00932, -5.5e-05] | -0.00458 [-0.00971, 0.000293] | - | not testable |
| accessibility_atac (n 4) | d_acf_1kb | [-0.0125, -0.00249] | -0.00564 [-0.0133, -0.00236] | - | not testable |
| accessibility_atac (n 4) | d_acf_10kb | [-0.0077, -0.00104] | -0.00436 [-0.00796, -0.000778] | - | not testable |
| accessibility_atac (n 4) | d_acf_100kb | [-0.00769, -0.00077] | -0.00334 [-0.00819, -0.000584] | - | not testable |
| accessibility_atac (n 4) | lr_map_0 | [-0.00757, -0.000772] | -0.00191 [-0.00851, -0.000629] | - | not testable |
| accessibility_atac (n 4) | lr_map_1 | [-0.0071, 0.00355] | 0.000603 [-0.00822, 0.00383] | - | not testable |
| accessibility_atac (n 4) | lr_map_2 | [-0.00724, -0.00107] | -0.00226 [-0.00803, -0.000954] | - | not testable |
| accessibility_atac (n 4) | lr_map_3 | [-0.00638, 0.00057] | -0.00324 [-0.00657, 0.000869] | - | not testable |
| accessibility_atac (n 4) | lr_map_4 | [-0.0104, -0.00393] | -0.00665 [-0.0109, -0.00358] | - | not testable |
| accessibility_atac (n 4) | lr_map_5 | [-0.0219, -0.00751] | -0.0146 [-0.0222, -0.00726] | - | not testable |
| accessibility_atac (n 4) | lr_map_6 | [-0.0246, -0.00753] | -0.0169 [-0.0249, -0.00699] | - | not testable |
| accessibility_atac (n 4) | lr_map_7 | [-0.0236, -0.0058] | -0.0141 [-0.0241, -0.00542] | - | not testable |
| accessibility_atac (n 4) | lr_map_8 | [-0.0358, -0.00463] | -0.0195 [-0.0368, -0.00395] | - | not testable |
| accessibility_atac (n 4) | lr_sig_0 | [-0.00137, 0] | -0.00068 [-0.00137, 0] | - | not testable |
| accessibility_atac (n 4) | lr_sig_1 | [-0.00543, 0.000829] | -0.000451 [-0.00622, 0.000976] | - | not testable |
| accessibility_atac (n 4) | lr_sig_2 | [-0.00673, 0.00137] | -0.000798 [-0.00763, 0.00162] | - | not testable |
| accessibility_atac (n 4) | lr_sig_3 | [-0.0082, 0.00868] | 0.00065 [-0.00927, 0.0096] | - | not testable |
| accessibility_atac (n 4) | lr_sig_4 | [-0.00834, 0.0104] | -0.000791 [-0.0096, 0.0123] | - | not testable |
| accessibility_atac (n 4) | lr_sig_5 | [-0.00865, 0.00431] | -0.00158 [-0.0099, 0.00535] | - | not testable |
| accessibility_atac (n 4) | lr_sig_6 | [-0.00949, -0.00113] | -0.00441 [-0.00986, -0.00108] | - | not testable |
| accessibility_atac (n 4) | lr_sig_7 | [-0.01, -0.00172] | -0.00631 [-0.0104, -0.00116] | - | not testable |
| accessibility_atac (n 4) | lr_sig_8 | [-0.0121, -0.00163] | -0.00726 [-0.0124, -0.00121] | - | not testable |
| accessibility_atac (n 4) | lr_sig_9 | [-0.0146, -0.00151] | -0.00885 [-0.0154, -0.000408] | - | not testable |
| accessibility_atac (n 4) | lr_sig_10 | [-0.000958, 0.0105] | 0.00111 [-0.00102, 0.0118] | - | not testable |
| accessibility_atac (n 4) | lr_sig_11 | [0.0131, 0.0767] | 0.0218 [0.0127, 0.0852] | - | not testable |
| accessibility_dnase (n 16) | d_zero_frac | [-0.000132, -1.11e-05] | -5.01e-05 [-8.28e-05, -3.01e-05] | - | not testable |
| accessibility_dnase (n 16) | d_top1_share | [0.00573, 0.252] | 0.0882 [0.0424, 0.141] | - | not testable |
| accessibility_dnase (n 16) | d_gc_slope | [0.0466, 1.89] | 0.794 [0.474, 1.07] | - | not testable |
| accessibility_dnase (n 16) | d_map_slope | [-0.0105, 0.0334] | 0.00249 [-0.00246, 0.0223] | - | not testable |
| accessibility_dnase (n 16) | d_q50_cpm | [-0.148, 0.00149] | -0.043 [-0.0672, -0.0308] | - | not testable |
| accessibility_dnase (n 16) | d_q90_cpm | [-0.401, 0.101] | -0.129 [-0.244, -0.0806] | - | not testable |
| accessibility_dnase (n 16) | d_q99_cpm | [-1.14, 0.86] | 0.0699 [-0.128, 0.123] | - | not testable |
| accessibility_dnase (n 16) | d_q999_cpm | [1.01, 41.1] | 16.2 [7.18, 24.1] | - | not testable |
| accessibility_dnase (n 16) | d_acf_25bp | [0.000133, 0.0109] | 0.00605 [0.00429, 0.00788] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100bp | [5.32e-05, 0.0389] | 0.0192 [0.0139, 0.028] | - | not testable |
| accessibility_dnase (n 16) | d_acf_1kb | [-0.0415, 0.00117] | -0.0102 [-0.0176, -0.0011] | - | not testable |
| accessibility_dnase (n 16) | d_acf_10kb | [-0.0538, -0.00189] | -0.0118 [-0.0177, -0.00507] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100kb | [-0.0375, -0.001] | -0.00832 [-0.0124, -0.00387] | - | not testable |
| accessibility_dnase (n 16) | lr_map_0 | [-0.28, -0.00536] | -0.085 [-0.114, -0.0337] | - | not testable |
| accessibility_dnase (n 16) | lr_map_1 | [-0.257, -0.00539] | -0.0794 [-0.092, -0.0302] | - | not testable |
| accessibility_dnase (n 16) | lr_map_2 | [-0.233, -0.00666] | -0.0716 [-0.0972, -0.0267] | - | not testable |
| accessibility_dnase (n 16) | lr_map_3 | [-0.137, -0.00448] | -0.0404 [-0.0574, -0.0155] | - | not testable |
| accessibility_dnase (n 16) | lr_map_4 | [-0.0402, -0.00154] | -0.011 [-0.0171, -0.00358] | - | not testable |
| accessibility_dnase (n 16) | lr_map_5 | [-0.00474, 0.000114] | -0.00112 [-0.00265, -0.000506] | - | not testable |
| accessibility_dnase (n 16) | lr_map_6 | [-0.00343, 0.000255] | -0.000506 [-0.00174, -3.89e-05] | - | not testable |
| accessibility_dnase (n 16) | lr_map_7 | [-0.00385, 3.82e-05] | -0.000788 [-0.0017, -0.000391] | - | not testable |
| accessibility_dnase (n 16) | lr_map_8 | [-0.00416, 0.00722] | 5.53e-07 [-0.00138, 0.00149] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_0 | [-0.0285, 0.000654] | 0.000224 [0.00012, 0.000358] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_1 | [-0.116, 0.000448] | 3.89e-05 [-0.00611, 0.000307] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_2 | [-0.2, 0.000261] | -0.0228 [-0.0726, 5.05e-05] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_3 | [-0.249, 0.00032] | -0.0511 [-0.0986, -0.0147] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_4 | [-0.288, -0.00285] | -0.066 [-0.116, -0.0343] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_5 | [-0.31, -0.00799] | -0.0964 [-0.141, -0.0423] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_6 | [-0.333, -0.00732] | -0.104 [-0.179, -0.0416] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_7 | [-0.348, -0.0077] | -0.107 [-0.189, -0.0439] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_8 | [-0.362, -0.00822] | -0.108 [-0.198, -0.0451] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_9 | [-0.301, -0.00522] | -0.0948 [-0.18, -0.0367] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_10 | [-0.0335, 0.385] | 0.0973 [0.0539, 0.156] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_11 | [0.0513, 1.32] | 0.577 [0.42, 0.714] | - | not testable |
| broad_histone (n 66) | d_zero_frac | [0, 0] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | d_top1_share | [0.000628, 0.0516] | 0.0038 [0.0021, 0.00533] | 0.00288 | pass |
| broad_histone (n 66) | d_gc_slope | [-0.237, 0.711] | 0.0281 [0.00675, 0.0488] | 0.0315 | pass |
| broad_histone (n 66) | d_map_slope | [-0.0214, 0.0107] | -0.00198 [-0.00392, -0.000304] | -0.00226 | pass |
| broad_histone (n 66) | d_q50_cpm | [-0.104, 0.061] | -0.0191 [-0.0276, -0.0101] | -0.0165 | pass |
| broad_histone (n 66) | d_q90_cpm | [-0.165, 0.24] | -0.0378 [-0.0601, 0.00266] | -0.0272 | pass |
| broad_histone (n 66) | d_q99_cpm | [-0.182, 1.35] | 0.121 [0.0829, 0.18] | 0.111 | pass |
| broad_histone (n 66) | d_q999_cpm | [0.0106, 8.01] | 0.476 [0.34, 0.748] | 0.475 | pass |
| broad_histone (n 66) | d_acf_25bp | [-0.00814, 0.000598] | -0.000893 [-0.00106, -0.000439] | -0.000273 | pass |
| broad_histone (n 66) | d_acf_100bp | [-0.0322, 0.00262] | -0.00334 [-0.00431, -0.00176] | -0.00118 | pass |
| broad_histone (n 66) | d_acf_1kb | [-0.0428, 0.00262] | -0.00438 [-0.00569, -0.00204] | -0.00183 | pass |
| broad_histone (n 66) | d_acf_10kb | [-0.028, 0.000471] | -0.00372 [-0.00478, -0.00291] | -0.0031 | pass |
| broad_histone (n 66) | d_acf_100kb | [-0.0148, 0.000132] | -0.00279 [-0.0034, -0.0021] | -0.00149 | pass |
| broad_histone (n 66) | lr_map_0 | [-0.0537, 0.00107] | -0.00294 [-0.00511, -0.00111] | -0.00297 | pass |
| broad_histone (n 66) | lr_map_1 | [-0.0396, 8.13e-05] | -0.00379 [-0.0046, -0.00247] | -0.00551 | pass |
| broad_histone (n 66) | lr_map_2 | [-0.0429, -0.00107] | -0.0056 [-0.0082, -0.00389] | -0.0061 | pass |
| broad_histone (n 66) | lr_map_3 | [-0.042, -0.000575] | -0.0053 [-0.00752, -0.0035] | -0.00512 | pass |
| broad_histone (n 66) | lr_map_4 | [-0.0253, 0.000303] | -0.00225 [-0.00272, -0.00118] | -0.00181 | pass |
| broad_histone (n 66) | lr_map_5 | [-0.00793, 0.000319] | -0.000346 [-0.000653, -0.0002] | -0.000482 | pass |
| broad_histone (n 66) | lr_map_6 | [-0.00445, 0.000969] | -0.000132 [-0.000278, -3.79e-05] | -0.000261 | pass |
| broad_histone (n 66) | lr_map_7 | [-0.00326, 0.0012] | -0.000165 [-0.000388, -9.46e-08] | -0.000343 | pass |
| broad_histone (n 66) | lr_map_8 | [-0.00472, 0.00231] | -4.03e-07 [-0.000458, 3.6e-08] | -0.000609 | pass |
| broad_histone (n 66) | lr_sig_0 | [-0.00379, 0] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_1 | [-0.0156, 0] | 0 [0, 0] | 0 | pass |
| broad_histone (n 66) | lr_sig_2 | [-0.0236, 0] | 0 [0, 0] | -0.00309 | pass |
| broad_histone (n 66) | lr_sig_3 | [-0.0334, 0] | -0.000585 [-0.00266, 0] | -0.00699 | pass |
| broad_histone (n 66) | lr_sig_4 | [-0.0395, 0] | -0.00289 [-0.00551, -0.00141] | -0.00673 | pass |
| broad_histone (n 66) | lr_sig_5 | [-0.0581, 0] | -0.00602 [-0.00932, -0.00353] | -0.00671 | pass |
| broad_histone (n 66) | lr_sig_6 | [-0.103, -3.25e-05] | -0.00659 [-0.0107, -0.00443] | -0.0056 | pass |
| broad_histone (n 66) | lr_sig_7 | [-0.103, 7.28e-07] | -0.00628 [-0.0093, -0.00359] | -0.00485 | pass |
| broad_histone (n 66) | lr_sig_8 | [-0.0889, 0.00258] | -0.00357 [-0.00771, -0.00183] | -0.00295 | pass |
| broad_histone (n 66) | lr_sig_9 | [-0.079, 0.0113] | 0.000169 [-0.000939, 0.000888] | 0.00188 | pass |
| broad_histone (n 66) | lr_sig_10 | [-0.0406, 0.0449] | 0.0135 [0.00976, 0.0186] | 0.0239 | pass |
| broad_histone (n 66) | lr_sig_11 | [-0.0266, 0.144] | 0.0342 [0.0239, 0.0495] | 0.0505 | pass |
| control (n 35) | d_zero_frac | [0, 0] | 0 [0, 0] | - | not testable |
| control (n 35) | d_top1_share | [0.000193, 0.00541] | 0.000485 [0.000337, 0.000708] | - | not testable |
| control (n 35) | d_gc_slope | [-0.0369, 0.123] | -0.000302 [-0.00666, 0.00505] | - | not testable |
| control (n 35) | d_map_slope | [-0.00557, 0.00329] | -0.00112 [-0.00137, -0.000785] | - | not testable |
| control (n 35) | d_q50_cpm | [-0.0508, 0.0557] | -0.00884 [-0.0137, -0.0034] | - | not testable |
| control (n 35) | d_q90_cpm | [-0.111, 0.167] | -0.0174 [-0.0265, -0.0101] | - | not testable |
| control (n 35) | d_q99_cpm | [-0.095, 0.432] | -0.0256 [-0.0315, 0.0213] | - | not testable |
| control (n 35) | d_q999_cpm | [-0.0893, 0.456] | 0.0199 [-0.0325, 0.0621] | - | not testable |
| control (n 35) | d_acf_25bp | [-0.00176, -1.39e-05] | -0.000214 [-0.000467, -0.000106] | - | not testable |
| control (n 35) | d_acf_100bp | [-0.00819, -7.55e-05] | -0.00083 [-0.00187, -0.00039] | - | not testable |
| control (n 35) | d_acf_1kb | [-0.0177, 1.27e-05] | -0.00141 [-0.0035, -0.000579] | - | not testable |
| control (n 35) | d_acf_10kb | [-0.0144, -4.9e-05] | -0.000834 [-0.00358, -0.000406] | - | not testable |
| control (n 35) | d_acf_100kb | [-0.00794, -4.1e-06] | -0.000596 [-0.00138, -0.000316] | - | not testable |
| control (n 35) | lr_map_0 | [-0.00351, 0.000448] | 8.35e-06 [-9.19e-05, 0.000124] | - | not testable |
| control (n 35) | lr_map_1 | [-0.0232, 0.000932] | -0.000453 [-0.000786, -0.000105] | - | not testable |
| control (n 35) | lr_map_2 | [-0.00929, -5.13e-05] | -0.000953 [-0.00152, -0.000732] | - | not testable |
| control (n 35) | lr_map_3 | [-0.00864, 5.26e-05] | -0.000698 [-0.00127, -0.000474] | - | not testable |
| control (n 35) | lr_map_4 | [-0.00704, 0.000477] | -0.000364 [-0.000629, 9.1e-05] | - | not testable |
| control (n 35) | lr_map_5 | [-0.00292, 0.000372] | -3.79e-05 [-0.000177, 9.86e-05] | - | not testable |
| control (n 35) | lr_map_6 | [-0.00177, 0.000555] | -5.35e-05 [-0.000119, 3.29e-07] | - | not testable |
| control (n 35) | lr_map_7 | [-0.00184, 0.000955] | -1.96e-07 [-0.000121, 3.38e-08] | - | not testable |
| control (n 35) | lr_map_8 | [-0.00436, 0.000139] | -9.36e-07 [-0.000479, -6.35e-09] | - | not testable |
| control (n 35) | lr_sig_0 | [-0.00742, 0] | 0 [-5.83e-06, 0] | - | not testable |
| control (n 35) | lr_sig_1 | [-0.0222, 0] | 0 [-0.000341, 0] | - | not testable |
| control (n 35) | lr_sig_2 | [-0.02, 0.000171] | -0.0002 [-0.00114, 0] | - | not testable |
| control (n 35) | lr_sig_3 | [-0.0207, 0] | -0.000702 [-0.00158, -1.4e-05] | - | not testable |
| control (n 35) | lr_sig_4 | [-0.0168, 0.000124] | -0.000601 [-0.00132, -0.00028] | - | not testable |
| control (n 35) | lr_sig_5 | [-0.0139, 1.69e-05] | -0.000442 [-0.000915, -0.000315] | - | not testable |
| control (n 35) | lr_sig_6 | [-0.0156, 0.000339] | -0.000457 [-0.000818, -0.000224] | - | not testable |
| control (n 35) | lr_sig_7 | [-0.00844, 0.00055] | -0.000191 [-0.000334, -1.07e-05] | - | not testable |
| control (n 35) | lr_sig_8 | [-0.003, 0.00263] | 0.000179 [-3.5e-05, 0.000415] | - | not testable |
| control (n 35) | lr_sig_9 | [1.04e-05, 0.00509] | 0.000739 [0.000371, 0.00098] | - | not testable |
| control (n 35) | lr_sig_10 | [-0.001, 0.0171] | 0.0021 [0.00152, 0.00348] | - | not testable |
| control (n 35) | lr_sig_11 | [-0.000667, 0.0372] | 0.00603 [0.00264, 0.00704] | - | not testable |
| narrow_histone (n 119) | d_zero_frac | [0, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | d_top1_share | [0.00141, 0.102] | 0.0139 [0.00845, 0.0164] | 0.0112 | pass |
| narrow_histone (n 119) | d_gc_slope | [-0.152, 1.58] | 0.148 [0.102, 0.272] | 0.195 | pass |
| narrow_histone (n 119) | d_map_slope | [-0.0536, 0.0424] | -0.00327 [-0.00587, -0.00103] | -0.00655 | pass |
| narrow_histone (n 119) | d_q50_cpm | [-0.128, 0] | -0.0147 [-0.0223, 0] | -0.00868 | pass |
| narrow_histone (n 119) | d_q90_cpm | [-0.42, 0.233] | -0.0549 [-0.0807, -0.0265] | -0.0495 | pass |
| narrow_histone (n 119) | d_q99_cpm | [-0.862, 2.62] | 0.17 [0.0872, 0.251] | 0.108 | pass |
| narrow_histone (n 119) | d_q999_cpm | [0.0124, 23.4] | 2.11 [1.26, 3.31] | 2.11 | pass |
| narrow_histone (n 119) | d_acf_25bp | [-0.014, 0.00481] | -0.000606 [-0.00152, -0.000267] | -0.00092 | pass |
| narrow_histone (n 119) | d_acf_100bp | [-0.0539, 0.0186] | -0.00326 [-0.00601, -0.00127] | -0.00344 | pass |
| narrow_histone (n 119) | d_acf_1kb | [-0.0425, 0.0149] | -0.00424 [-0.00705, -0.00268] | -0.00509 | pass |
| narrow_histone (n 119) | d_acf_10kb | [-0.031, -0.00103] | -0.00563 [-0.00706, -0.00438] | -0.00472 | pass |
| narrow_histone (n 119) | d_acf_100kb | [-0.0205, -0.00012] | -0.00363 [-0.00474, -0.00321] | -0.00334 | pass |
| narrow_histone (n 119) | lr_map_0 | [-0.107, -0.000305] | -0.0114 [-0.0172, -0.00666] | -0.00971 | pass |
| narrow_histone (n 119) | lr_map_1 | [-0.0721, -5.23e-05] | -0.0101 [-0.0124, -0.00713] | -0.00602 | pass |
| narrow_histone (n 119) | lr_map_2 | [-0.103, -0.00193] | -0.0127 [-0.0196, -0.00974] | -0.00892 | pass |
| narrow_histone (n 119) | lr_map_3 | [-0.0756, -0.00135] | -0.00996 [-0.0141, -0.00753] | -0.00698 | pass |
| narrow_histone (n 119) | lr_map_4 | [-0.03, -0.00012] | -0.00383 [-0.00496, -0.0031] | -0.00198 | pass |
| narrow_histone (n 119) | lr_map_5 | [-0.00598, 0.000255] | -0.000738 [-0.000951, -0.000412] | -0.00037 | pass |
| narrow_histone (n 119) | lr_map_6 | [-0.0033, 0.000408] | -0.000292 [-0.00053, -0.000199] | -0.000233 | pass |
| narrow_histone (n 119) | lr_map_7 | [-0.00355, 0.00076] | -0.000216 [-0.000499, -0.000119] | -0.00059 | pass |
| narrow_histone (n 119) | lr_map_8 | [-0.0058, 0.00242] | -0.000435 [-0.000865, -2.85e-07] | -0.0005 | pass |
| narrow_histone (n 119) | lr_sig_0 | [-0.00138, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_1 | [-0.009, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_2 | [-0.031, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_3 | [-0.0725, 0] | 0 [0, 0] | 0 | pass |
| narrow_histone (n 119) | lr_sig_4 | [-0.0941, 0] | -0.0023 [-0.00449, 0] | -0.00126 | pass |
| narrow_histone (n 119) | lr_sig_5 | [-0.135, 0] | -0.00753 [-0.0134, -0.00466] | -0.00535 | pass |
| narrow_histone (n 119) | lr_sig_6 | [-0.161, 0] | -0.0149 [-0.0192, -0.00932] | -0.00985 | pass |
| narrow_histone (n 119) | lr_sig_7 | [-0.187, -0.00101] | -0.018 [-0.0245, -0.0131] | -0.0144 | pass |
| narrow_histone (n 119) | lr_sig_8 | [-0.18, -0.00109] | -0.0199 [-0.0254, -0.0122] | -0.0179 | pass |
| narrow_histone (n 119) | lr_sig_9 | [-0.204, 0.00866] | -0.012 [-0.0178, -0.00627] | -0.0112 | pass |
| narrow_histone (n 119) | lr_sig_10 | [-0.107, 0.0696] | 0.0163 [0.0114, 0.0188] | 0.0128 | pass |
| narrow_histone (n 119) | lr_sig_11 | [-0.0123, 0.283] | 0.0805 [0.0704, 0.102] | 0.0726 | pass |

## mapq0

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_dnase (n 16) | d_zero_frac | [-0.102, -0.0517] | -0.0862 [-0.0911, -0.0717] | - | not testable |
| accessibility_dnase (n 16) | d_top1_share | [-0.0448, -0.00574] | -0.0164 [-0.025, -0.0111] | - | not testable |
| accessibility_dnase (n 16) | d_gc_slope | [0.302, 0.991] | 0.509 [0.443, 0.566] | - | not testable |
| accessibility_dnase (n 16) | d_map_slope | [0.801, 0.992] | 0.871 [0.842, 0.901] | - | not testable |
| accessibility_dnase (n 16) | d_q50_cpm | [-0.0589, 0.274] | 0.0658 [-0.0388, 0.133] | - | not testable |
| accessibility_dnase (n 16) | d_q90_cpm | [-0.206, 0.225] | -0.094 [-0.145, 0.0659] | - | not testable |
| accessibility_dnase (n 16) | d_q99_cpm | [-1, -0.189] | -0.469 [-0.594, -0.342] | - | not testable |
| accessibility_dnase (n 16) | d_q999_cpm | [-7.09, -0.688] | -2.88 [-4.05, -1.42] | - | not testable |
| accessibility_dnase (n 16) | d_acf_25bp | [-0.0121, 0.00376] | -0.00427 [-0.00698, -0.00344] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100bp | [-0.0422, 0.0117] | -0.0167 [-0.0281, -0.0122] | - | not testable |
| accessibility_dnase (n 16) | d_acf_1kb | [-0.0621, -0.0128] | -0.0295 [-0.0492, -0.0244] | - | not testable |
| accessibility_dnase (n 16) | d_acf_10kb | [-0.0537, -0.00853] | -0.0277 [-0.0478, -0.0163] | - | not testable |
| accessibility_dnase (n 16) | d_acf_100kb | [-0.0249, 0.0139] | -0.0113 [-0.0177, -0.000516] | - | not testable |
| accessibility_dnase (n 16) | lr_map_0 | [-0.143, -0.0483] | -0.0852 [-0.107, -0.0782] | - | not testable |
| accessibility_dnase (n 16) | lr_map_1 | [-0.0938, -0.0325] | -0.047 [-0.0615, -0.0435] | - | not testable |
| accessibility_dnase (n 16) | lr_map_2 | [0.107, 0.471] | 0.325 [0.29, 0.344] | - | not testable |
| accessibility_dnase (n 16) | lr_map_3 | [0.481, 1.2] | 0.961 [0.909, 1.01] | - | not testable |
| accessibility_dnase (n 16) | lr_map_4 | [0.868, 1.5] | 1.22 [1.19, 1.37] | - | not testable |
| accessibility_dnase (n 16) | lr_map_5 | [1.1, 1.76] | 1.41 [1.36, 1.62] | - | not testable |
| accessibility_dnase (n 16) | lr_map_6 | [1.27, 2.01] | 1.64 [1.55, 1.85] | - | not testable |
| accessibility_dnase (n 16) | lr_map_7 | [1.52, 2.38] | 2.03 [1.85, 2.15] | - | not testable |
| accessibility_dnase (n 16) | lr_map_8 | [2.24, 3.62] | 2.88 [2.77, 3.17] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_0 | [0.455, 1.33] | 0.656 [0.61, 0.806] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_1 | [0.188, 0.751] | 0.367 [0.284, 0.588] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_2 | [0.035, 0.557] | 0.232 [0.0799, 0.466] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_3 | [-0.00692, 0.477] | 0.0521 [0.0111, 0.128] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_4 | [-0.0417, 0.119] | -0.00602 [-0.0195, 0.0252] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_5 | [-0.0687, 0.111] | -0.0158 [-0.0356, -0.00751] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_6 | [-0.0924, -0.0205] | -0.0628 [-0.0646, -0.0415] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_7 | [-0.11, -0.0261] | -0.0701 [-0.0943, -0.0616] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_8 | [-0.131, -0.051] | -0.0938 [-0.109, -0.0833] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_9 | [-0.186, -0.0594] | -0.111 [-0.124, -0.097] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_10 | [-0.238, -0.0657] | -0.132 [-0.141, -0.112] | - | not testable |
| accessibility_dnase (n 16) | lr_sig_11 | [-0.253, -0.0654] | -0.139 [-0.151, -0.12] | - | not testable |
| broad_histone (n 66) | d_zero_frac | [-0.107, -0.0336] | -0.084 [-0.0898, -0.077] | -0.083 | pass |
| broad_histone (n 66) | d_top1_share | [-0.0342, 0.0149] | -0.0109 [-0.0141, -0.00849] | -0.0105 | pass |
| broad_histone (n 66) | d_gc_slope | [0.163, 0.835] | 0.529 [0.464, 0.613] | 0.455 | pass |
| broad_histone (n 66) | d_map_slope | [0.619, 1.08] | 0.84 [0.802, 0.875] | 0.755 | pass |
| broad_histone (n 66) | d_q50_cpm | [-0.141, 0.557] | 0.0155 [-0.0369, 0.089] | 0.021 | pass |
| broad_histone (n 66) | d_q90_cpm | [-0.409, 0.206] | -0.0613 [-0.106, -0.0073] | -0.0994 | pass |
| broad_histone (n 66) | d_q99_cpm | [-1.47, 0.254] | -0.649 [-0.744, -0.486] | -0.562 | pass |
| broad_histone (n 66) | d_q999_cpm | [-4.53, 1.37] | -1.1 [-1.53, -0.73] | -0.72 | pass |
| broad_histone (n 66) | d_acf_25bp | [-0.00919, 0.00895] | -0.0018 [-0.00246, -0.00103] | -0.00364 | pass |
| broad_histone (n 66) | d_acf_100bp | [-0.0396, 0.0359] | -0.0118 [-0.0138, -0.00876] | -0.0186 | pass |
| broad_histone (n 66) | d_acf_1kb | [-0.059, 0.0398] | -0.0233 [-0.0333, -0.0178] | -0.0315 | pass |
| broad_histone (n 66) | d_acf_10kb | [-0.056, 0.0213] | -0.0218 [-0.0246, -0.0175] | -0.025 | pass |
| broad_histone (n 66) | d_acf_100kb | [-0.0342, 0.0264] | 0.000238 [-0.00356, 0.00576] | 0.00223 | pass |
| broad_histone (n 66) | lr_map_0 | [-0.183, -0.0586] | -0.0999 [-0.111, -0.0812] | -0.101 | pass |
| broad_histone (n 66) | lr_map_1 | [-0.0725, 0.0301] | -0.0144 [-0.0346, -0.0102] | -0.0308 | pass |
| broad_histone (n 66) | lr_map_2 | [0.0692, 0.525] | 0.356 [0.331, 0.391] | 0.362 | pass |
| broad_histone (n 66) | lr_map_3 | [0.322, 1.14] | 0.926 [0.848, 0.955] | 0.92 | pass |
| broad_histone (n 66) | lr_map_4 | [0.89, 1.52] | 1.18 [1.11, 1.24] | 1.21 | pass |
| broad_histone (n 66) | lr_map_5 | [1.09, 1.94] | 1.48 [1.43, 1.58] | 1.63 | pass |
| broad_histone (n 66) | lr_map_6 | [1.34, 2.17] | 1.73 [1.63, 1.82] | 1.83 | pass |
| broad_histone (n 66) | lr_map_7 | [1.48, 2.61] | 1.94 [1.83, 2.02] | 1.99 | pass |
| broad_histone (n 66) | lr_map_8 | [1.72, 3.09] | 2.42 [2.26, 2.52] | 2.36 | pass |
| broad_histone (n 66) | lr_sig_0 | [0.371, 0.861] | 0.647 [0.568, 0.681] | 0.699 | pass |
| broad_histone (n 66) | lr_sig_1 | [0.081, 0.559] | 0.217 [0.186, 0.249] | 0.255 | pass |
| broad_histone (n 66) | lr_sig_2 | [0.00849, 0.539] | 0.212 [0.181, 0.264] | 0.333 | pass |
| broad_histone (n 66) | lr_sig_3 | [-0.0162, 0.52] | 0.255 [0.17, 0.34] | 0.0828 | pass |
| broad_histone (n 66) | lr_sig_4 | [-0.0394, 0.533] | 0.0786 [0.0248, 0.238] | 0.0456 | pass |
| broad_histone (n 66) | lr_sig_5 | [-0.0575, 0.433] | -0.00693 [-0.0351, 0.039] | 0.0185 | pass |
| broad_histone (n 66) | lr_sig_6 | [-0.0953, 0.0539] | -0.0453 [-0.0517, -0.0322] | -0.0538 | pass |
| broad_histone (n 66) | lr_sig_7 | [-0.129, 0.00289] | -0.0657 [-0.0785, -0.0526] | -0.0658 | pass |
| broad_histone (n 66) | lr_sig_8 | [-0.18, -0.0507] | -0.103 [-0.121, -0.0882] | -0.1 | pass |
| broad_histone (n 66) | lr_sig_9 | [-0.23, -0.0629] | -0.144 [-0.16, -0.13] | -0.126 | pass |
| broad_histone (n 66) | lr_sig_10 | [-0.237, -0.0583] | -0.175 [-0.184, -0.161] | -0.154 | pass |
| broad_histone (n 66) | lr_sig_11 | [-0.26, -0.0315] | -0.179 [-0.194, -0.168] | -0.169 | pass |
| control (n 35) | d_zero_frac | [-0.0955, -0.0309] | -0.0743 [-0.0789, -0.0415] | - | not testable |
| control (n 35) | d_top1_share | [-0.007, 0.00502] | -0.00332 [-0.00454, -0.000558] | - | not testable |
| control (n 35) | d_gc_slope | [0.281, 0.793] | 0.532 [0.362, 0.63] | - | not testable |
| control (n 35) | d_map_slope | [0.527, 0.976] | 0.823 [0.687, 0.873] | - | not testable |
| control (n 35) | d_q50_cpm | [-0.141, 0.409] | -0.0223 [-0.0879, 0.0159] | - | not testable |
| control (n 35) | d_q90_cpm | [-0.432, 0.274] | -0.121 [-0.267, -0.0497] | - | not testable |
| control (n 35) | d_q99_cpm | [-0.817, 0.13] | -0.177 [-0.352, -0.0611] | - | not testable |
| control (n 35) | d_q999_cpm | [-0.634, 0.641] | -0.08 [-0.309, 0.152] | - | not testable |
| control (n 35) | d_acf_25bp | [-0.0216, -0.00229] | -0.0139 [-0.0154, -0.00945] | - | not testable |
| control (n 35) | d_acf_100bp | [-0.0835, -0.0163] | -0.0538 [-0.063, -0.0383] | - | not testable |
| control (n 35) | d_acf_1kb | [-0.135, -0.0209] | -0.0698 [-0.0821, -0.0479] | - | not testable |
| control (n 35) | d_acf_10kb | [-0.128, -0.0181] | -0.057 [-0.0704, -0.036] | - | not testable |
| control (n 35) | d_acf_100kb | [-0.0699, -0.0077] | -0.029 [-0.0344, -0.0239] | - | not testable |
| control (n 35) | lr_map_0 | [-0.139, -0.0515] | -0.0826 [-0.0943, -0.0696] | - | not testable |
| control (n 35) | lr_map_1 | [-0.0714, 0.00785] | -0.0413 [-0.0501, -0.0244] | - | not testable |
| control (n 35) | lr_map_2 | [0.0603, 0.397] | 0.308 [0.281, 0.347] | - | not testable |
| control (n 35) | lr_map_3 | [0.302, 1.03] | 0.813 [0.718, 0.87] | - | not testable |
| control (n 35) | lr_map_4 | [0.898, 1.42] | 1.15 [1.04, 1.28] | - | not testable |
| control (n 35) | lr_map_5 | [1.13, 1.77] | 1.48 [1.42, 1.54] | - | not testable |
| control (n 35) | lr_map_6 | [1.23, 2.04] | 1.6 [1.57, 1.68] | - | not testable |
| control (n 35) | lr_map_7 | [1.3, 2.28] | 1.84 [1.72, 1.88] | - | not testable |
| control (n 35) | lr_map_8 | [1.49, 2.85] | 2.2 [2.1, 2.27] | - | not testable |
| control (n 35) | lr_sig_0 | [0.575, 0.974] | 0.753 [0.7, 0.797] | - | not testable |
| control (n 35) | lr_sig_1 | [0.0465, 0.696] | 0.193 [0.099, 0.365] | - | not testable |
| control (n 35) | lr_sig_2 | [-0.00748, 0.572] | 0.158 [0.0568, 0.267] | - | not testable |
| control (n 35) | lr_sig_3 | [-0.0284, 0.495] | 0.0238 [8.52e-05, 0.105] | - | not testable |
| control (n 35) | lr_sig_4 | [-0.0499, 0.381] | -0.00253 [-0.0256, 0.048] | - | not testable |
| control (n 35) | lr_sig_5 | [-0.0685, 0.231] | -0.0406 [-0.0469, -0.0307] | - | not testable |
| control (n 35) | lr_sig_6 | [-0.0859, -0.0058] | -0.055 [-0.0569, -0.0496] | - | not testable |
| control (n 35) | lr_sig_7 | [-0.113, -0.0536] | -0.0821 [-0.0909, -0.0635] | - | not testable |
| control (n 35) | lr_sig_8 | [-0.134, -0.0616] | -0.101 [-0.118, -0.0876] | - | not testable |
| control (n 35) | lr_sig_9 | [-0.17, -0.0638] | -0.129 [-0.141, -0.101] | - | not testable |
| control (n 35) | lr_sig_10 | [-0.188, -0.0408] | -0.142 [-0.158, -0.111] | - | not testable |
| control (n 35) | lr_sig_11 | [-0.194, 0.0604] | -0.132 [-0.15, -0.11] | - | not testable |
| narrow_histone (n 119) | d_zero_frac | [-0.111, -0.0425] | -0.0797 [-0.0833, -0.0775] | -0.0755 | pass |
| narrow_histone (n 119) | d_top1_share | [-0.047, -0.00188] | -0.0175 [-0.0214, -0.0129] | -0.0188 | pass |
| narrow_histone (n 119) | d_gc_slope | [-0.36, 0.756] | 0.35 [0.29, 0.412] | 0.335 | pass |
| narrow_histone (n 119) | d_map_slope | [0.615, 1.19] | 0.909 [0.864, 0.945] | 0.915 | pass |
| narrow_histone (n 119) | d_q50_cpm | [-0.104, 0.553] | 0 [0, 0.012] | 0 | pass |
| narrow_histone (n 119) | d_q90_cpm | [-0.431, 0.323] | -0.101 [-0.116, -0.0595] | -0.154 | pass |
| narrow_histone (n 119) | d_q99_cpm | [-1.28, 0.304] | -0.499 [-0.621, -0.408] | -0.702 | pass |
| narrow_histone (n 119) | d_q999_cpm | [-12.5, -0.31] | -2.09 [-2.66, -1.45] | -2.85 | pass |
| narrow_histone (n 119) | d_acf_25bp | [-0.00886, 0.00641] | -0.00129 [-0.00174, -0.000545] | -0.00171 | pass |
| narrow_histone (n 119) | d_acf_100bp | [-0.0415, 0.0103] | -0.00901 [-0.0137, -0.00659] | -0.0117 | pass |
| narrow_histone (n 119) | d_acf_1kb | [-0.0581, -0.00306] | -0.0265 [-0.0299, -0.0236] | -0.0257 | pass |
| narrow_histone (n 119) | d_acf_10kb | [-0.0535, -0.00213] | -0.0201 [-0.023, -0.0174] | -0.0207 | pass |
| narrow_histone (n 119) | d_acf_100kb | [-0.0296, 0.0121] | -0.004 [-0.00556, -0.00206] | -0.00361 | pass |
| narrow_histone (n 119) | lr_map_0 | [-0.185, -0.0205] | -0.0935 [-0.107, -0.075] | -0.0911 | pass |
| narrow_histone (n 119) | lr_map_1 | [-0.0521, 0.0427] | -0.00853 [-0.0124, -0.00446] | -0.0122 | pass |
| narrow_histone (n 119) | lr_map_2 | [0.0791, 0.572] | 0.376 [0.347, 0.406] | 0.377 | pass |
| narrow_histone (n 119) | lr_map_3 | [0.325, 1.2] | 0.905 [0.874, 0.95] | 0.895 | pass |
| narrow_histone (n 119) | lr_map_4 | [0.669, 1.44] | 1.11 [1.06, 1.18] | 1.15 | pass |
| narrow_histone (n 119) | lr_map_5 | [0.666, 1.91] | 1.43 [1.35, 1.51] | 1.53 | pass |
| narrow_histone (n 119) | lr_map_6 | [0.955, 2.28] | 1.7 [1.56, 1.87] | 1.8 | pass |
| narrow_histone (n 119) | lr_map_7 | [1.22, 2.71] | 1.99 [1.91, 2.13] | 2.16 | pass |
| narrow_histone (n 119) | lr_map_8 | [1.93, 3.67] | 2.92 [2.82, 3.01] | 2.9 | pass |
| narrow_histone (n 119) | lr_sig_0 | [0.26, 0.849] | 0.514 [0.468, 0.554] | 0.515 | pass |
| narrow_histone (n 119) | lr_sig_1 | [0.0811, 0.605] | 0.183 [0.165, 0.207] | 0.164 | pass |
| narrow_histone (n 119) | lr_sig_2 | [0.0263, 0.634] | 0.175 [0.151, 0.212] | 0.14 | pass |
| narrow_histone (n 119) | lr_sig_3 | [-0.00352, 0.612] | 0.206 [0.179, 0.234] | 0.191 | pass |
| narrow_histone (n 119) | lr_sig_4 | [-0.0259, 0.506] | 0.168 [0.107, 0.248] | 0.173 | pass |
| narrow_histone (n 119) | lr_sig_5 | [-0.0453, 0.515] | 0.0513 [0.0309, 0.09] | 0.0601 | pass |
| narrow_histone (n 119) | lr_sig_6 | [-0.0718, 0.303] | -0.0104 [-0.0254, 0.00455] | -0.0247 | pass |
| narrow_histone (n 119) | lr_sig_7 | [-0.121, 0.176] | -0.0512 [-0.0567, -0.0428] | -0.0513 | pass |
| narrow_histone (n 119) | lr_sig_8 | [-0.185, -0.0298] | -0.108 [-0.113, -0.0942] | -0.108 | pass |
| narrow_histone (n 119) | lr_sig_9 | [-0.254, -0.0557] | -0.145 [-0.166, -0.135] | -0.153 | pass |
| narrow_histone (n 119) | lr_sig_10 | [-0.296, -0.0574] | -0.166 [-0.19, -0.148] | -0.178 | pass |
| narrow_histone (n 119) | lr_sig_11 | [-0.326, -0.0671] | -0.172 [-0.191, -0.16] | -0.177 | pass |

## readlen

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 6) | d_zero_frac | [-0.00646, 0.000419] | -0.00364 [-0.006, -0.000818] | - | not testable |
| accessibility_atac (n 6) | d_top1_share | [-0.000346, 0.000823] | 2.26e-05 [-0.000334, 0.000617] | - | not testable |
| accessibility_atac (n 6) | d_gc_slope | [-0.064, -0.0108] | -0.0362 [-0.0611, -0.0135] | - | not testable |
| accessibility_atac (n 6) | d_map_slope | [-0.000878, 0.0086] | 0.00078 [-0.000786, 0.00676] | - | not testable |
| accessibility_atac (n 6) | d_q50_cpm | [-0.0054, 0.00494] | 0.000128 [-0.00421, 0.00364] | - | not testable |
| accessibility_atac (n 6) | d_q90_cpm | [-0.0142, 0.0194] | 0.000317 [-0.0119, 0.0139] | - | not testable |
| accessibility_atac (n 6) | d_q99_cpm | [-0.0803, 0.0473] | -0.00943 [-0.0694, 0.0323] | - | not testable |
| accessibility_atac (n 6) | d_q999_cpm | [-0.153, 0.165] | 0.0954 [-0.125, 0.157] | - | not testable |
| accessibility_atac (n 6) | d_acf_25bp | [-0.00109, -0.000407] | -0.000559 [-0.00104, -0.000418] | - | not testable |
| accessibility_atac (n 6) | d_acf_100bp | [-0.00191, -0.000411] | -0.00102 [-0.0019, -0.000484] | - | not testable |
| accessibility_atac (n 6) | d_acf_1kb | [-0.00716, -0.00202] | -0.00453 [-0.00696, -0.00243] | - | not testable |
| accessibility_atac (n 6) | d_acf_10kb | [-0.00759, -0.00287] | -0.00521 [-0.00722, -0.00318] | - | not testable |
| accessibility_atac (n 6) | d_acf_100kb | [-0.00562, -0.00115] | -0.00268 [-0.00506, -0.00146] | - | not testable |
| accessibility_atac (n 6) | lr_map_0 | [-0.0101, -0.000902] | -0.00525 [-0.01, -0.00114] | - | not testable |
| accessibility_atac (n 6) | lr_map_1 | [0.0011, 0.00526] | 0.00406 [0.00203, 0.00509] | - | not testable |
| accessibility_atac (n 6) | lr_map_2 | [0.00586, 0.0378] | 0.0205 [0.00775, 0.0355] | - | not testable |
| accessibility_atac (n 6) | lr_map_3 | [0.0094, 0.0593] | 0.0283 [0.0119, 0.0555] | - | not testable |
| accessibility_atac (n 6) | lr_map_4 | [0.0257, 0.0629] | 0.0432 [0.0283, 0.0581] | - | not testable |
| accessibility_atac (n 6) | lr_map_5 | [0.0104, 0.0281] | 0.0163 [0.0119, 0.026] | - | not testable |
| accessibility_atac (n 6) | lr_map_6 | [0.00228, 0.0205] | 0.0104 [0.00379, 0.0181] | - | not testable |
| accessibility_atac (n 6) | lr_map_7 | [-0.00288, 0.0609] | 0.00938 [-0.00117, 0.0525] | - | not testable |
| accessibility_atac (n 6) | lr_map_8 | [-0.0299, 0.129] | 0.0146 [-0.0174, 0.1] | - | not testable |
| accessibility_atac (n 6) | lr_sig_0 | [0.0823, 0.155] | 0.116 [0.0826, 0.145] | - | not testable |
| accessibility_atac (n 6) | lr_sig_1 | [0.0121, 0.0573] | 0.0206 [0.0127, 0.0526] | - | not testable |
| accessibility_atac (n 6) | lr_sig_2 | [-0.000254, 0.0739] | 0.00512 [0.0002, 0.0693] | - | not testable |
| accessibility_atac (n 6) | lr_sig_3 | [-0.00861, 0.028] | -0.0029 [-0.00805, 0.0273] | - | not testable |
| accessibility_atac (n 6) | lr_sig_4 | [-0.027, -0.00644] | -0.00872 [-0.0218, -0.00692] | - | not testable |
| accessibility_atac (n 6) | lr_sig_5 | [-0.0528, -0.00919] | -0.0137 [-0.0464, -0.00979] | - | not testable |
| accessibility_atac (n 6) | lr_sig_6 | [-0.0413, -0.0112] | -0.0167 [-0.0391, -0.0119] | - | not testable |
| accessibility_atac (n 6) | lr_sig_7 | [-0.0443, -0.012] | -0.0191 [-0.0442, -0.0124] | - | not testable |
| accessibility_atac (n 6) | lr_sig_8 | [-0.0339, -0.0154] | -0.0181 [-0.0334, -0.016] | - | not testable |
| accessibility_atac (n 6) | lr_sig_9 | [-0.0335, -0.0111] | -0.0187 [-0.0324, -0.0122] | - | not testable |
| accessibility_atac (n 6) | lr_sig_10 | [-0.0125, -0.00406] | -0.00552 [-0.0103, -0.00409] | - | not testable |
| accessibility_atac (n 6) | lr_sig_11 | [-0.00205, 0.0113] | 0.00205 [-0.00152, 0.00852] | - | not testable |
| broad_histone (n 15) | d_zero_frac | [0.00344, 0.0193] | 0.00716 [0.00531, 0.0154] | 0.00872 | pass |
| broad_histone (n 15) | d_top1_share | [-0.000504, 0.00324] | 0.000629 [0.000148, 0.00208] | 0.000828 | pass |
| broad_histone (n 15) | d_gc_slope | [-0.275, -0.0582] | -0.106 [-0.217, -0.0667] | -0.14 | pass |
| broad_histone (n 15) | d_map_slope | [-0.15, -0.041] | -0.0841 [-0.126, -0.0684] | -0.107 | pass |
| broad_histone (n 15) | d_q50_cpm | [-0.116, 0.0505] | 0.0169 [0.0144, 0.0227] | 0.0179 | pass |
| broad_histone (n 15) | d_q90_cpm | [-0.0857, 0.0923] | 0.0342 [-0.0655, 0.0527] | 0.00881 | pass |
| broad_histone (n 15) | d_q99_cpm | [-0.0347, 0.194] | 0.0513 [0.0475, 0.0988] | 0.0763 | pass |
| broad_histone (n 15) | d_q999_cpm | [-0.169, 0.448] | 0.0751 [-0.0648, 0.197] | 0.125 | pass |
| broad_histone (n 15) | d_acf_25bp | [-0.000862, 0.0048] | 0.0013 [0.000213, 0.00192] | 0.000724 | pass |
| broad_histone (n 15) | d_acf_100bp | [-0.00203, 0.0196] | 0.006 [0.00139, 0.00978] | 0.00379 | pass |
| broad_histone (n 15) | d_acf_1kb | [-0.0095, 0.0121] | 0.00209 [-0.0046, 0.00641] | -0.00373 | pass |
| broad_histone (n 15) | d_acf_10kb | [-0.00566, 0.00603] | -0.00115 [-0.00332, 0.00231] | -0.0051 | pass |
| broad_histone (n 15) | d_acf_100kb | [-0.00281, 0.0166] | 0.00695 [0.00374, 0.00939] | 0.00063 | pass |
| broad_histone (n 15) | lr_map_0 | [0.041, 0.0846] | 0.0543 [0.0452, 0.0634] | 0.0502 | pass |
| broad_histone (n 15) | lr_map_1 | [0.0265, 0.0542] | 0.0333 [0.0308, 0.0392] | 0.0292 | pass |
| broad_histone (n 15) | lr_map_2 | [-0.2, -0.0738] | -0.107 [-0.156, -0.0885] | -0.111 | pass |
| broad_histone (n 15) | lr_map_3 | [-0.422, -0.292] | -0.356 [-0.362, -0.329] | -0.324 | pass |
| broad_histone (n 15) | lr_map_4 | [-0.431, -0.227] | -0.349 [-0.381, -0.301] | -0.322 | pass |
| broad_histone (n 15) | lr_map_5 | [-0.274, -0.0422] | -0.168 [-0.203, -0.145] | -0.146 | pass |
| broad_histone (n 15) | lr_map_6 | [-0.161, -0.0235] | -0.0957 [-0.103, -0.0649] | -0.0776 | pass |
| broad_histone (n 15) | lr_map_7 | [-0.171, -0.0309] | -0.0867 [-0.115, -0.0647] | -0.0887 | pass |
| broad_histone (n 15) | lr_map_8 | [-0.1, -0.0078] | -0.0548 [-0.0747, -0.03] | -0.0796 | pass |
| broad_histone (n 15) | lr_sig_0 | [-0.0326, 0.0234] | 0.00428 [-0.017, 0.013] | -0.0217 | pass |
| broad_histone (n 15) | lr_sig_1 | [-0.0559, 0.0173] | -0.0261 [-0.0437, -0.0155] | -0.0261 | pass |
| broad_histone (n 15) | lr_sig_2 | [-0.0475, 0.0171] | -0.0183 [-0.0213, -0.0101] | -0.0297 | pass |
| broad_histone (n 15) | lr_sig_3 | [-0.0491, 0.0223] | -0.0155 [-0.0235, -0.0103] | -0.0106 | pass |
| broad_histone (n 15) | lr_sig_4 | [-0.0239, 0.00838] | -0.00678 [-0.0129, -0.00451] | -0.0169 | pass |
| broad_histone (n 15) | lr_sig_5 | [-0.0281, -0.00348] | -0.0101 [-0.0117, -0.00491] | -0.0112 | pass |
| broad_histone (n 15) | lr_sig_6 | [-0.0292, -0.00181] | -0.00746 [-0.0232, -0.00283] | -0.00331 | pass |
| broad_histone (n 15) | lr_sig_7 | [-0.0296, 0.0025] | -0.0025 [-0.00836, 0.000377] | -0.0011 | pass |
| broad_histone (n 15) | lr_sig_8 | [-0.0331, 0.00887] | -0.00323 [-0.00881, 0.00485] | 0.000497 | pass |
| broad_histone (n 15) | lr_sig_9 | [-0.0307, 0.007] | -0.000427 [-0.00379, 0.00246] | -0.00224 | pass |
| broad_histone (n 15) | lr_sig_10 | [-0.0893, 0.0186] | 0.00265 [-0.0286, 0.00673] | 0.00364 | pass |
| broad_histone (n 15) | lr_sig_11 | [-0.164, 0.0491] | 0.0102 [-0.0676, 0.0183] | 0.0111 | pass |
| narrow_histone (n 10) | d_zero_frac | [-0.00241, 0.028] | 0.0101 [0.00973, 0.0255] | 0.0141 | pass |
| narrow_histone (n 10) | d_top1_share | [-0.000591, 0.00832] | 0.00394 [0.00269, 0.00568] | 0.00472 | pass |
| narrow_histone (n 10) | d_gc_slope | [-0.265, 0.0132] | -0.09 [-0.187, -0.0233] | -0.145 | pass |
| narrow_histone (n 10) | d_map_slope | [-0.176, 0.0269] | -0.0701 [-0.122, -0.0421] | -0.115 | pass |
| narrow_histone (n 10) | d_q50_cpm | [-0.224, 0.0159] | 0.00292 [-0.105, 0.013] | 0.0131 | pass |
| narrow_histone (n 10) | d_q90_cpm | [-0.107, 0.091] | 0.0378 [-0.0114, 0.0716] | 0.0603 | pass |
| narrow_histone (n 10) | d_q99_cpm | [-0.14, 0.336] | 0.104 [-0.0755, 0.303] | 0.0576 | pass |
| narrow_histone (n 10) | d_q999_cpm | [-0.121, 1.46] | 0.734 [0.491, 0.955] | 0.623 | pass |
| narrow_histone (n 10) | d_acf_25bp | [-0.000842, 0.0017] | 0.000236 [-0.000316, 0.000778] | 0.00103 | pass |
| narrow_histone (n 10) | d_acf_100bp | [-0.00169, 0.0095] | 0.00181 [0.000716, 0.00512] | 0.00537 | pass |
| narrow_histone (n 10) | d_acf_1kb | [-0.00674, 0.0109] | 0.000149 [-0.00416, 0.0053] | 0.0027 | pass |
| narrow_histone (n 10) | d_acf_10kb | [-0.00648, 0.00454] | -0.000879 [-0.00374, 0.00279] | 0.00435 | pass |
| narrow_histone (n 10) | d_acf_100kb | [-0.00439, 0.00935] | 0.000177 [-0.00225, 0.00567] | 0.00653 | pass |
| narrow_histone (n 10) | lr_map_0 | [-0.146, 0.0728] | 0.0387 [0.0315, 0.072] | 0.0464 | pass |
| narrow_histone (n 10) | lr_map_1 | [0.0103, 0.158] | 0.0192 [0.0134, 0.0421] | 0.0308 | pass |
| narrow_histone (n 10) | lr_map_2 | [-0.165, 1.1] | -0.121 [-0.158, -0.0893] | -0.15 | pass |
| narrow_histone (n 10) | lr_map_3 | [-0.407, 1.15] | -0.327 [-0.39, -0.26] | -0.4 | pass |
| narrow_histone (n 10) | lr_map_4 | [-0.42, 0.638] | -0.221 [-0.372, -0.18] | -0.332 | pass |
| narrow_histone (n 10) | lr_map_5 | [-0.2, 0.175] | -0.0725 [-0.155, -0.0367] | -0.143 | pass |
| narrow_histone (n 10) | lr_map_6 | [-0.139, 0.0766] | -0.0354 [-0.0844, -0.0214] | -0.0741 | pass |
| narrow_histone (n 10) | lr_map_7 | [-0.169, 0.0736] | -0.0415 [-0.0905, -0.0272] | -0.123 | pass |
| narrow_histone (n 10) | lr_map_8 | [-0.165, 0.151] | -0.0245 [-0.0784, 0.00186] | -0.0713 | pass |
| narrow_histone (n 10) | lr_sig_0 | [0.0142, 0.0991] | 0.0374 [0.0184, 0.0445] | -0.00762 | fail |
| narrow_histone (n 10) | lr_sig_1 | [-0.0201, 0.0554] | 0.0157 [-0.016, 0.0279] | -0.0333 | fail |
| narrow_histone (n 10) | lr_sig_2 | [-0.0281, 0.0345] | 0.0149 [-0.00853, 0.0295] | -0.0257 | pass |
| narrow_histone (n 10) | lr_sig_3 | [-0.0856, 0.0169] | -0.0386 [-0.0656, 0.00896] | -0.0163 | pass |
| narrow_histone (n 10) | lr_sig_4 | [-0.0571, 0.013] | -0.0239 [-0.0394, 0.00634] | -0.0156 | pass |
| narrow_histone (n 10) | lr_sig_5 | [-0.0684, 0.0141] | -0.016 [-0.039, -0.000506] | -0.015 | pass |
| narrow_histone (n 10) | lr_sig_6 | [-0.0578, 0.0131] | -0.0194 [-0.0424, -0.00664] | -0.0141 | pass |
| narrow_histone (n 10) | lr_sig_7 | [-0.0546, -0.00477] | -0.0238 [-0.0518, -0.0108] | -0.0143 | pass |
| narrow_histone (n 10) | lr_sig_8 | [-0.0543, -0.0104] | -0.0244 [-0.0376, -0.0141] | -0.00709 | fail |
| narrow_histone (n 10) | lr_sig_9 | [-0.0512, -0.00402] | -0.00992 [-0.0248, -0.00426] | -0.00744 | pass |
| narrow_histone (n 10) | lr_sig_10 | [-0.0129, 0.0279] | 0.0132 [-0.00121, 0.0271] | 0.0221 | pass |
| narrow_histone (n 10) | lr_sig_11 | [-0.00853, 0.0623] | 0.0353 [0.0236, 0.0396] | 0.038 | pass |

## runtype

| class | stat | real range | median [95 % CI] | held-out median | held-out |
|---|---|---|---|---|---|
| accessibility_atac (n 4) | d_zero_frac | [0.102, 0.158] | 0.119 [0.101, 0.163] | - | not testable |
| accessibility_atac (n 4) | d_top1_share | [-0.052, -0.0014] | -0.0115 [-0.058, -0.000718] | - | not testable |
| accessibility_atac (n 4) | d_gc_slope | [-0.711, -0.212] | -0.293 [-0.772, -0.211] | - | not testable |
| accessibility_atac (n 4) | d_map_slope | [-0.00568, 0.0104] | 0.000839 [-0.00657, 0.0118] | - | not testable |
| accessibility_atac (n 4) | d_q50_cpm | [-0.372, 0.052] | -0.0744 [-0.406, 0.0554] | - | not testable |
| accessibility_atac (n 4) | d_q90_cpm | [0.0421, 0.242] | 0.0634 [0.0415, 0.271] | - | not testable |
| accessibility_atac (n 4) | d_q99_cpm | [-0.269, 0.42] | 0.0995 [-0.334, 0.476] | - | not testable |
| accessibility_atac (n 4) | d_q999_cpm | [-9.18, -0.592] | -2.39 [-10.3, -0.397] | - | not testable |
| accessibility_atac (n 4) | d_acf_25bp | [-0.0417, -0.0276] | -0.0334 [-0.0426, -0.0271] | - | not testable |
| accessibility_atac (n 4) | d_acf_100bp | [-0.115, -0.0963] | -0.111 [-0.115, -0.0941] | - | not testable |
| accessibility_atac (n 4) | d_acf_1kb | [-0.0652, -0.0437] | -0.0561 [-0.0661, -0.0422] | - | not testable |
| accessibility_atac (n 4) | d_acf_10kb | [-0.0337, -0.0207] | -0.0252 [-0.0346, -0.0205] | - | not testable |
| accessibility_atac (n 4) | d_acf_100kb | [-0.0243, -0.0136] | -0.0147 [-0.026, -0.0135] | - | not testable |
| accessibility_atac (n 4) | lr_map_0 | [0.079, 0.125] | 0.0904 [0.0787, 0.13] | - | not testable |
| accessibility_atac (n 4) | lr_map_1 | [0.0725, 0.121] | 0.0819 [0.0713, 0.128] | - | not testable |
| accessibility_atac (n 4) | lr_map_2 | [-0.0623, -0.0203] | -0.0426 [-0.0629, -0.0193] | - | not testable |
| accessibility_atac (n 4) | lr_map_3 | [-0.255, -0.183] | -0.243 [-0.256, -0.173] | - | not testable |
| accessibility_atac (n 4) | lr_map_4 | [-0.142, -0.0869] | -0.137 [-0.143, -0.0783] | - | not testable |
| accessibility_atac (n 4) | lr_map_5 | [0.00236, 0.0292] | 0.0208 [-0.000185, 0.0299] | - | not testable |
| accessibility_atac (n 4) | lr_map_6 | [-0.0185, 0.0324] | 0.000786 [-0.0202, 0.0361] | - | not testable |
| accessibility_atac (n 4) | lr_map_7 | [-0.0168, 0.0298] | -0.00199 [-0.0172, 0.0332] | - | not testable |
| accessibility_atac (n 4) | lr_map_8 | [-0.0571, 0.107] | -0.02 [-0.0624, 0.128] | - | not testable |
| accessibility_atac (n 4) | lr_sig_0 | [0.0509, 0.0675] | 0.0526 [0.0507, 0.0701] | - | not testable |
| accessibility_atac (n 4) | lr_sig_1 | [0.00902, 0.0397] | 0.022 [0.00804, 0.0415] | - | not testable |
| accessibility_atac (n 4) | lr_sig_2 | [0.00278, 0.0553] | 0.0286 [-3.16e-06, 0.0583] | - | not testable |
| accessibility_atac (n 4) | lr_sig_3 | [0.0106, 0.0666] | 0.0279 [0.00907, 0.0719] | - | not testable |
| accessibility_atac (n 4) | lr_sig_4 | [-0.0234, 0.0788] | 0.0302 [-0.0317, 0.0862] | - | not testable |
| accessibility_atac (n 4) | lr_sig_5 | [0.00516, 0.0841] | 0.033 [0.00121, 0.0921] | - | not testable |
| accessibility_atac (n 4) | lr_sig_6 | [0.0386, 0.116] | 0.0664 [0.0385, 0.12] | - | not testable |
| accessibility_atac (n 4) | lr_sig_7 | [0.0392, 0.114] | 0.0707 [0.0388, 0.117] | - | not testable |
| accessibility_atac (n 4) | lr_sig_8 | [0.0354, 0.116] | 0.0692 [0.0343, 0.12] | - | not testable |
| accessibility_atac (n 4) | lr_sig_9 | [0.0276, 0.0806] | 0.0512 [0.0272, 0.082] | - | not testable |
| accessibility_atac (n 4) | lr_sig_10 | [-0.169, -0.0112] | -0.0596 [-0.179, -0.0111] | - | not testable |
| accessibility_atac (n 4) | lr_sig_11 | [-0.631, -0.165] | -0.276 [-0.675, -0.164] | - | not testable |
| accessibility_dnase (n 3) | d_zero_frac | [0.063, 0.273] | 0.156 [0.0527, 0.286] | - | not testable |
| accessibility_dnase (n 3) | d_top1_share | [-0.0229, 0.00691] | -0.0141 [-0.0238, 0.00924] | - | not testable |
| accessibility_dnase (n 3) | d_gc_slope | [-0.724, 0.401] | -0.418 [-0.757, 0.492] | - | not testable |
| accessibility_dnase (n 3) | d_map_slope | [-0.147, 0.0271] | 0.00583 [-0.164, 0.0294] | - | not testable |
| accessibility_dnase (n 3) | d_q50_cpm | [0.0219, 0.178] | 0.107 [0.0124, 0.186] | - | not testable |
| accessibility_dnase (n 3) | d_q90_cpm | [0.0222, 0.505] | 0.0372 [0.0205, 0.557] | - | not testable |
| accessibility_dnase (n 3) | d_q99_cpm | [-0.0686, 0.48] | 0.405 [-0.121, 0.488] | - | not testable |
| accessibility_dnase (n 3) | d_q999_cpm | [-3.63, 0.419] | -2.34 [-3.77, 0.725] | - | not testable |
| accessibility_dnase (n 3) | d_acf_25bp | [-0.0423, -0.0207] | -0.0399 [-0.0426, -0.0186] | - | not testable |
| accessibility_dnase (n 3) | d_acf_100bp | [-0.181, -0.0692] | -0.151 [-0.184, -0.0601] | - | not testable |
| accessibility_dnase (n 3) | d_acf_1kb | [-0.0982, -0.0153] | -0.049 [-0.104, -0.0115] | - | not testable |
| accessibility_dnase (n 3) | d_acf_10kb | [-0.0438, -0.00411] | -0.0209 [-0.0463, -0.00225] | - | not testable |
| accessibility_dnase (n 3) | d_acf_100kb | [-0.0311, -0.00314] | -0.013 [-0.0332, -0.00205] | - | not testable |
| accessibility_dnase (n 3) | lr_map_0 | [0.0301, 0.0984] | 0.0877 [0.0237, 0.0996] | - | not testable |
| accessibility_dnase (n 3) | lr_map_1 | [0.00891, 0.12] | 0.0848 [0.00048, 0.124] | - | not testable |
| accessibility_dnase (n 3) | lr_map_2 | [-0.087, 0.0046] | -0.0309 [-0.0932, 0.00854] | - | not testable |
| accessibility_dnase (n 3) | lr_map_3 | [-0.24, -0.067] | -0.163 [-0.248, -0.0563] | - | not testable |
| accessibility_dnase (n 3) | lr_map_4 | [-0.132, -0.043] | -0.114 [-0.134, -0.0352] | - | not testable |
| accessibility_dnase (n 3) | lr_map_5 | [-0.0283, -0.00746] | -0.0219 [-0.029, -0.00585] | - | not testable |
| accessibility_dnase (n 3) | lr_map_6 | [-0.0108, -0.00343] | -0.00832 [-0.011, -0.00289] | - | not testable |
| accessibility_dnase (n 3) | lr_map_7 | [-0.00638, -0.00109] | -0.00446 [-0.00659, -0.00071] | - | not testable |
| accessibility_dnase (n 3) | lr_map_8 | [-0.00474, 0.0171] | 0.00936 [-0.00631, 0.018] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_0 | [0.038, 0.0975] | 0.0733 [0.0341, 0.1] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_1 | [0.0412, 0.0732] | 0.0506 [0.0402, 0.0757] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_2 | [-0.01, 0.0303] | 0.0227 [-0.0137, 0.0311] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_3 | [0.0033, 0.112] | 0.021 [0.00133, 0.122] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_4 | [-0.0432, 0.129] | 0.0509 [-0.0536, 0.137] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_5 | [0.00656, 0.101] | 0.0315 [0.00378, 0.109] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_6 | [-0.0419, 0.0669] | 0.0654 [-0.0539, 0.067] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_7 | [-0.0237, 0.0536] | 0.051 [-0.032, 0.0539] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_8 | [-0.0388, 0.045] | 0.0221 [-0.0456, 0.0476] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_9 | [-0.0215, 0.0253] | -0.00447 [-0.0234, 0.0286] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_10 | [-0.0517, 0.04] | -0.00601 [-0.0568, 0.0451] | - | not testable |
| accessibility_dnase (n 3) | lr_sig_11 | [-0.245, -0.0529] | -0.174 [-0.253, -0.0395] | - | not testable |

Effects calibration: calibrated (0.917)
