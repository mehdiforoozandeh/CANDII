# Evalkit reference table: the plain pilot model on the validation ruler (2026-12-25)

Every number here is a pilot number: 1-million-parameter models trained on 64,000 windows of chr1, scored on 200 fixed regions of chr21 (409,600 bins of 25 bp; 406,400 kept after the masks), 45 validation targets, dataset version `eic_v1_7_acc34of34`. No blind file was read. It is not a board number.
Score files: `/project/compbio-lab/mfa76/explore/evalkit/out/` (plain seeds and the twice-the-windows pair) and `refs/` (references). This file is rebuilt by `make_reference.sh`.

## 1. Entries

- Plain model: `t434_iter/runs/c1_base/seed{0,1}` (files `plain_s0`, `plain_s1`) and `gaze3/arms/runs/plain/seed{2,3,4}` (files `plain_s2` to `plain_s4`; trained by the sister line with the same recipe). Seed 5 was not finished when this table was made.
- Known effect, as a yardstick: the plain model with twice the training windows, `t434_iter/runs/c1_base2x/seed{0,1}`.
- Reference "average of training (signal)": per assay, the per-bin mean of the challenge's training bigWigs (the round-1 Average baseline of the challenge). It has no count measures.
- "Observed counts through the transform" is not ranked: it reads the target. It shows the cost of the transform and of the processing gap between our counts and the 2019 truth.
- Not on Solar, so not in any table: Avocado or any other entrant's validation prediction, and the paper's round-1 validation leaderboard (Additional file 6).

How to read section 2: "paired se" is the standard error over the 45 targets of the per-target difference between two plain seeds, averaged over the seed pairs. "Resolution, 1 vs 1" is twice that: one checkpoint against one checkpoint cannot show a smaller difference. With k seeds on each side the resolution is that figure divided by the square root of k. The six mse measures are read as ln(value) per target, so 0.01 is 1%.

## 2. Resolution of each measure

Plain seeds: 5 (plain_s0, plain_s1, plain_s2, plain_s3, plain_s4).

### Inputs: full

| measure | targets | mean | seed sd | paired se (range) | resolution, 1 vs 1 | seeds per side to resolve 1% | twice the training windows: effect; seeds per side to resolve it |
|---|---|---|---|---|---|---|---|
| ln mse | 45 | 0.2685 | 0.0422 | 0.0630 (0.0504 to 0.0872) | 0.1259 | 159 | -0.1357; 1 |
| gwcorr | 45 | 0.5716 | 0.0053 | 0.0057 (0.0040 to 0.0068) | 0.0115 | 5 | +0.0140; 1 |
| gwspear | 45 | 0.3429 | 0.0099 | 0.0119 (0.0074 to 0.0174) | 0.0237 | 48 | +0.0066; 13 |
| ln mseprom | 45 | 1.7501 | 0.0506 | 0.0795 (0.0628 to 0.1147) | 0.1591 | 254 | -0.1375; 2 |
| ln msegene | 45 | 0.7669 | 0.0389 | 0.0635 (0.0504 to 0.0893) | 0.1270 | 162 | -0.1320; 1 |
| ln mseenh | 45 | 2.0490 | 0.0649 | 0.0809 (0.0674 to 0.1043) | 0.1618 | 262 | -0.1701; 1 |
| ln mse1obs | 45 | 4.3124 | 0.0402 | 0.0679 (0.0517 to 0.0979) | 0.1357 | 185 | -0.1438; 1 |
| ln mse1imp | 45 | 4.0375 | 0.0459 | 0.0881 (0.0734 to 0.1220) | 0.1763 | 311 | -0.1554; 2 |
| nll | 45 | 1.3197 | 0.0221 | 0.0268 (0.0121 to 0.0514) | 0.0535 | 17 | -0.0169; 11 |
| crps | 45 | 0.9722 | 0.0276 | 0.0368 (0.0159 to 0.0714) | 0.0736 | 58 | -0.0262; 8 |
| crps_oracle_scaled | 45 | 0.9561 | 0.0316 | 0.0373 (0.0147 to 0.0720) | 0.0747 | 61 | -0.0217; 12 |
| scale_error | 45 | 0.0161 | 0.0079 | 0.0059 (0.0028 to 0.0098) | 0.0118 | 5392 | -0.0045; 7 |

### Inputs: thin3

| measure | targets | mean | seed sd | paired se (range) | resolution, 1 vs 1 | seeds per side to resolve 1% | twice the training windows: effect; seeds per side to resolve it |
|---|---|---|---|---|---|---|---|
| ln mse | 45 | 0.2356 | 0.0369 | 0.0604 (0.0463 to 0.0851) | 0.1207 | 146 | -0.0850; 3 |
| gwcorr | 45 | 0.5586 | 0.0029 | 0.0072 (0.0051 to 0.0101) | 0.0145 | 7 | +0.0131; 2 |
| gwspear | 45 | 0.3378 | 0.0108 | 0.0127 (0.0072 to 0.0194) | 0.0253 | 57 | +0.0125; 5 |
| ln mseprom | 45 | 1.6470 | 0.0358 | 0.0753 (0.0553 to 0.1132) | 0.1507 | 228 | -0.0693; 5 |
| ln msegene | 45 | 0.7306 | 0.0360 | 0.0612 (0.0456 to 0.0870) | 0.1223 | 150 | -0.0807; 3 |
| ln mseenh | 45 | 1.9615 | 0.0399 | 0.0727 (0.0629 to 0.0933) | 0.1455 | 212 | -0.0828; 4 |
| ln mse1obs | 45 | 4.3024 | 0.0465 | 0.0670 (0.0475 to 0.0995) | 0.1340 | 180 | -0.0931; 3 |
| ln mse1imp | 45 | 3.9320 | 0.0404 | 0.0835 (0.0647 to 0.1119) | 0.1669 | 279 | -0.0986; 3 |
| nll | 45 | 1.3416 | 0.0362 | 0.0441 (0.0120 to 0.0956) | 0.0882 | 44 | -0.0229; 15 |
| crps | 45 | 0.9995 | 0.0262 | 0.0401 (0.0204 to 0.0748) | 0.0802 | 65 | -0.0423; 4 |
| crps_oracle_scaled | 45 | 0.9831 | 0.0307 | 0.0409 (0.0195 to 0.0755) | 0.0819 | 70 | -0.0358; 6 |
| scale_error | 45 | 0.0164 | 0.0093 | 0.0063 (0.0027 to 0.0102) | 0.0125 | 5813 | -0.0066; 4 |

Inputs full: each plain seed alone in the field of 1 reference(s) (REF average of training (signal)), 45 targets. Mean combined rank per seed: 1.322, 1.367, 1.422, 1.300, 1.389. Mean 1.360, seed sd 0.049. Targets ranked first per seed: 29, 28, 24, 30, 26.

Inputs thin3: each plain seed alone in the field of 1 reference(s) (REF average of training (signal)), 45 targets. Mean combined rank per seed: 1.422, 1.422, 1.411, 1.344, 1.400. Mean 1.400, seed sd 0.032. Targets ranked first per seed: 24, 24, 26, 28, 26.


## 3. Rank table: every plain seed, the two twice-the-windows checkpoints and the references

## Inputs: full. Ranks among 8 entries on 45 targets (1 = best)

| position | entry | mean combined rank | squashed score | targets ranked first | mse | gwcorr | gwspear | mseprom | msegene | mseenh | mse1obs | mse1imp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | plain_twice_windows_s1 | 3.00 | 0.3086 | 10 | 3.33 | 2.89 | 3.62 | 3.53 | 3.42 | 3.24 | 3.11 | 3.84 |
| 2 | plain_twice_windows_s0 | 3.37 | 0.3198 | 11 | 3.42 | 3.40 | 3.42 | 3.78 | 3.64 | 3.62 | 4.27 | 3.29 |
| 3 | plain_s0 | 4.51 | 0.4086 | 2 | 4.49 | 4.31 | 3.98 | 4.69 | 4.44 | 4.09 | 4.58 | 4.58 |
| 4 | plain_s3 | 4.64 | 0.4148 | 3 | 4.60 | 4.96 | 4.40 | 4.33 | 4.44 | 4.98 | 4.44 | 4.58 |
| 5 | plain_s4 | 4.89 | 0.4074 | 5 | 4.49 | 5.02 | 4.62 | 4.64 | 4.62 | 4.98 | 4.58 | 4.51 |
| 6 | plain_s1 | 4.96 | 0.4198 | 4 | 4.82 | 4.56 | 4.27 | 4.76 | 4.82 | 4.73 | 5.42 | 4.98 |
| 7 | plain_s2 | 5.23 | 0.4358 | 2 | 5.24 | 5.07 | 4.31 | 5.36 | 5.09 | 5.18 | 4.98 | 5.00 |
| 8 | REF average of training (signal) | 5.40 | 0.3963 | 8 | 5.60 | 5.80 | 7.38 | 4.91 | 5.51 | 5.18 | 4.62 | 5.22 |

Mean values over the same 45 targets (signal: -log10 p; counts: per 25 bp bin)

| entry | targets | mse | gwcorr | gwspear | mseprom | msegene | mseenh | mse1obs | mse1imp | nmse | nll | crps | crps_oracle_scaled | scale_error |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain_s0 | 45 | 8.1822 | 0.5798 | 0.3551 | 73.6222 | 12.3142 | 170.8768 | 646.6011 | 741.9369 | 1.9817 | 1.3184 | 0.9573 | 0.9273 | 0.0300 |
| plain_s1 | 45 | 9.6008 | 0.5733 | 0.3418 | 71.4208 | 13.8365 | 321.6142 | 639.9310 | 870.5371 | 2.1272 | 1.3244 | 0.9794 | 0.9680 | 0.0113 |
| plain_s2 | 45 | 17.5997 | 0.5657 | 0.3442 | 113.6114 | 24.0172 | 702.6890 | 1036.8533 | 1651.2921 | 2.3800 | 1.3537 | 1.0174 | 1.0057 | 0.0116 |
| plain_s3 | 45 | 8.4880 | 0.5694 | 0.3457 | 72.8163 | 12.6083 | 175.3861 | 657.4357 | 727.1532 | 2.0177 | 1.2951 | 0.9501 | 0.9376 | 0.0125 |
| plain_s4 | 45 | 8.8670 | 0.5696 | 0.3276 | 77.7706 | 13.1957 | 195.7790 | 695.4959 | 788.5014 | 1.9697 | 1.3070 | 0.9569 | 0.9418 | 0.0151 |
| plain_twice_windows_s0 | 45 | 7.6554 | 0.5897 | 0.3624 | 68.7849 | 11.5716 | 147.0007 | 631.4546 | 684.3045 | 1.5607 | 1.3021 | 0.9335 | 0.9167 | 0.0168 |
| plain_twice_windows_s1 | 45 | 8.4082 | 0.5914 | 0.3477 | 60.5344 | 12.0059 | 264.9591 | 558.7446 | 772.1357 | 1.6270 | 1.3069 | 0.9506 | 0.9352 | 0.0155 |
| REF average of training (signal) | 45 | 9.9342 | 0.5377 | 0.1600 | 102.0327 | 15.0662 | 154.9982 | 903.4857 | 842.5151 | 3.0992 | - | - | - | - |
| NOT RANKED observed counts through the transform | 45 | 36.8681 | 0.8912 | 0.6168 | 449.8556 | 53.2176 | 544.6710 | 3666.2993 | 3644.7660 | 0.9714 | - | - | - | - |

## Inputs: thin3. Ranks among 8 entries on 45 targets (1 = best)

| position | entry | mean combined rank | squashed score | targets ranked first | mse | gwcorr | gwspear | mseprom | msegene | mseenh | mse1obs | mse1imp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | plain_twice_windows_s1 | 3.60 | 0.3420 | 9 | 3.67 | 3.33 | 3.07 | 4.13 | 3.80 | 3.80 | 3.62 | 3.98 |
| 2 | plain_twice_windows_s0 | 3.89 | 0.3543 | 9 | 3.91 | 3.31 | 3.58 | 4.22 | 4.24 | 4.09 | 4.64 | 4.22 |
| 3 | plain_s3 | 4.29 | 0.3840 | 5 | 4.18 | 5.22 | 4.44 | 4.18 | 4.09 | 4.47 | 4.42 | 4.13 |
| 4 | plain_s4 | 4.56 | 0.3877 | 7 | 4.42 | 4.73 | 4.60 | 4.22 | 4.40 | 4.82 | 4.40 | 4.22 |
| 5 | plain_s0 | 4.76 | 0.4160 | 2 | 4.62 | 4.76 | 4.18 | 4.73 | 4.69 | 4.18 | 4.69 | 4.82 |
| 6 | plain_s2 | 4.87 | 0.4259 | 1 | 4.93 | 4.64 | 4.16 | 4.73 | 4.73 | 4.69 | 4.71 | 4.80 |
| 7 | plain_s1 | 4.91 | 0.4148 | 4 | 4.84 | 4.44 | 4.49 | 4.89 | 4.84 | 4.76 | 5.07 | 4.67 |
| 8 | REF average of training (signal) | 5.13 | 0.3864 | 8 | 5.42 | 5.56 | 7.49 | 4.89 | 5.20 | 5.20 | 4.44 | 5.16 |

Mean values over the same 45 targets (signal: -log10 p; counts: per 25 bp bin)

| entry | targets | mse | gwcorr | gwspear | mseprom | msegene | mseenh | mse1obs | mse1imp | nmse | nll | crps | crps_oracle_scaled | scale_error |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain_s0 | 45 | 7.8977 | 0.5611 | 0.3504 | 70.0129 | 11.6934 | 170.5981 | 625.7095 | 707.0318 | 1.8502 | 1.3351 | 0.9895 | 0.9582 | 0.0313 |
| plain_s1 | 45 | 9.5260 | 0.5591 | 0.3310 | 68.7609 | 13.7375 | 324.6614 | 627.7232 | 844.8119 | 1.8473 | 1.3408 | 1.0184 | 1.0077 | 0.0106 |
| plain_s2 | 45 | 15.9122 | 0.5608 | 0.3418 | 96.8339 | 21.4106 | 675.3147 | 905.4783 | 1480.8674 | 2.1113 | 1.4025 | 1.0344 | 1.0241 | 0.0103 |
| plain_s3 | 45 | 8.2441 | 0.5539 | 0.3428 | 70.8596 | 12.0935 | 172.6252 | 642.0257 | 699.6269 | 1.8692 | 1.3101 | 0.9704 | 0.9605 | 0.0099 |
| plain_s4 | 45 | 8.6591 | 0.5581 | 0.3230 | 73.7925 | 12.7029 | 197.0932 | 682.9794 | 756.0140 | 1.7931 | 1.3193 | 0.9847 | 0.9648 | 0.0199 |
| plain_twice_windows_s0 | 45 | 7.5077 | 0.5719 | 0.3561 | 66.2814 | 11.1865 | 149.2268 | 611.1469 | 667.9303 | 1.6056 | 1.3120 | 0.9545 | 0.9380 | 0.0165 |
| plain_twice_windows_s1 | 45 | 8.3944 | 0.5744 | 0.3504 | 60.6192 | 11.9914 | 269.8865 | 547.9446 | 752.1891 | 1.6460 | 1.3182 | 0.9687 | 0.9563 | 0.0124 |
| REF average of training (signal) | 45 | 9.9342 | 0.5377 | 0.1600 | 102.0327 | 15.0662 | 154.9982 | 903.4857 | 842.5151 | 3.0992 | - | - | - | - |
| NOT RANKED observed counts through the transform | 45 | 36.8681 | 0.8912 | 0.6168 | 449.8556 | 53.2176 | 544.6710 | 3666.2993 | 3644.7660 | 0.9714 | - | - | - | - |


## 4. Wall time per run (seconds; from the score files)

| file | wall | waiting for windows | forward | count-to-signal | signal measures | count measures, summed over 3 worker processes |
|---|---|---|---|---|---|---|
| plain2x_s0.json | 294 | 105 | 55 | 34 | 17 | 764 |
| plain2x_s1.json | 212 | 79 | 47 | 31 | 20 | 513 |
| plain_s0.json | 367 | 99 | 56 | 35 | 17 | 1024 |
| plain_s1.json | 220 | 81 | 48 | 31 | 20 | 533 |
| plain_s2.json | 220 | 91 | 49 | 30 | 20 | 507 |
| plain_s3.json | 214 | 83 | 47 | 27 | 17 | 522 |
| plain_s4.json | 246 | 91 | 50 | 32 | 21 | 680 |
