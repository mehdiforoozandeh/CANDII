# EIC entry scores

Folder `/scratch/mforooz/t404/entry/cap_probe`. Cell = value (rank among the published entrants on that experiment, chromosome set all23; 1 = better than or equal to every entrant). Combined = the organizers' per-experiment rank of the entry added alone to the published field, mean over bootstraps 0-9 (min-max).

## MOESM2 (raw -log10 p vs the original 2019 truth; headline)

| experiment | mse | gwcorr | gwspear | mseprom | msegene | mseenh | msevar | mse1obs | mse1imp | combined |
|---|---|---|---|---|---|---|---|---|---|---|
| C12M02 | 126.1 (1) | 0.9078 (1) | 0.6591 (1) | 2362 (1) | 158.9 (1) | 659.1 (1) | 1.405e+07 (11) | 1.259e+04 (1) | 1.236e+04 (2) | 1 (1-1) of 26 |
| C19M22 | 47.45 (1) | 0.9907 (1) | 0.3566 (1) | 569.7 (1) | 88.12 (1) | 138.1 (1) | 2.077e+04 (1) | 4731 (1) | 4625 (1) | 1 (1-1) of 26 |
| C40M17 | 0.5103 (1) | 0.5568 (1) | 0.4596 (1) | 0.8296 (1) | 0.5473 (1) | 0.7224 (1) | 60.21 (1) | 12.54 (1) | 11.87 (4) | 1 (1-1) of 26 |

## MOESM4 (QN with own peaks vs the qnorm truth)

| experiment | mse | gwcorr | gwspear | mseprom | msegene | mseenh | msevar | mse1obs | mse1imp | combined |
|---|---|---|---|---|---|---|---|---|---|---|
| C12M02 | 106.9 (1) | 0.7741 (1) | 0.5982 (3) | 1418 (3) | 134.9 (1) | 887.8 (1) | 1.766e+05 (1) | 1.039e+04 (1) | 1.015e+04 (2) | 1 (1-1) of 26 |
| C19M22 | 11.55 (1) | 0.8769 (1) | 0.2917 (1) | 135.6 (1) | 21.07 (1) | 47.08 (1) | 2446 (1) | 1140 (1) | 1143 (2) | 1 (1-1) of 26 |
| C40M17 | 0.8514 (24) | 0.3933 (1) | 0.3312 (1) | 2.248 (24) | 0.9284 (24) | 1.886 (22) | 16.62 (20) | 15.76 (25) | 56.09 (24) | 13.4 (11-14) of 26 |

Lambda sources: local_background, observed_control. QN peaks: rung L7 threshold caller on the entry itself (the half-read overlap rule needs reads and is not available for a mean prediction).
