# Blind score: fair protocol + shrink toward the mean

One blind score, per the rule "one blind score per passing fix". The shrink passed the paired-end fold gate (see ../recipe/RECIPE.md). Each fair blind track x became m + rho (x - m), with m the track mean over the scorer bins and rho the mark group's fitted validation correlation (../recipe/fit_rho_fair.tsv; per-target values in rho_blind.tsv).

Jobs on Nibi: array 30021979, collect 30021989 (JOBS.txt). Entry: /scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair_shrink. Never resubmit.

## Result: the board position did not move

| board | position, fair | position, fair + shrink | teams |
|---|---|---|---|
| MOESM2 | 16 | 16 | 26 |
| MOESM4 | 15 | 15 | 26 |

Check: median gwcorr is unchanged (0.4266 MOESM2, 0.4158 MOESM4), as the shrink is affine.

Median per-target rank over the 51 targets (compare_measures.tsv), fair -> shrink:

| measure | MOESM2 | MOESM4 |
|---|---|---|
| mse | 17 -> 16 | 18 -> 12 |
| mse1obs (top 1% observed bins) | 12 -> 22 | 16 -> 21 |
| mse1imp (top 1% imputed bins) | 20 -> 21 | 20 -> 13 |
| mseprom | 19 -> 17 | 19 -> 14 |
| msegene | 18 -> 17 | 18 -> 13 |
| mseenh | 19 -> 16 | 19 -> 12 |
| msevar | 16 -> 20 | 17 -> 18 |
| combined rank | 13.3 -> 13.8 | 15.1 -> 13.3 |

Bins with nMSE above 1 fell from 15 to 6 (MOESM2) and 25 to 13 (MOESM4) of 51 targets (compare_board.tsv).

## Reading

1. The shrink fixed the background height. On MOESM4 it gained 5 to 7 rank places on mse, mse1imp, mseprom, msegene and mseenh.
2. The shrink cost the peaks. mse1obs lost 5 to 10 places on both boards, on 49 of 51 (MOESM2) and 46 of 51 (MOESM4) targets: pulling toward the mean lowers the true peaks too.
3. On MOESM2 the two effects cancel; on MOESM4 the gain is net but too small to change the board position.
4. Implication: one global scalar per mark group cannot fit both background and peaks. A height fix must be peak-aware, i.e. shrink low bins and keep high bins.
