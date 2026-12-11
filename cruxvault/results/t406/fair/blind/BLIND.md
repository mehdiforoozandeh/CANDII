# Fair-protocol miniCANDI on the EIC blind boards

One blind score of the fair protocol (`../FAIR.md`: class-typical covariates, 50 M depth, predicted control, class-median extsize), chosen on validation only. Model: t401 seed 0. Nibi entry `/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair`; jobs in `../JOBS.txt` (final collect 30001210). Files here were pulled from that folder.

| board | board position (of 26) | median gwcorr, n 51 | earlier entry (own covariates) | Average entry |
|---|---|---|---|---|
| MOESM2 (original truth) | 16 (was 17) | 0.427 | 0.357 | 0.397 |
| MOESM4 (normalized truth) | 15 (was 17) | 0.416 | 0.367 | 0.385 |

Paired per target (51): fair minus earlier median +0.046 (MOESM2), +0.040 (MOESM4); fair minus Average median +0.025 (MOESM2), +0.021 (MOESM4); fair above Average on 34 of 51 on both boards. Earlier entry and Average values: `../../baselines/entrants_long_nibi.tsv`; earlier board position: `/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M/board_stats.tsv`. One seed; no interval on the board position.

Reading: correlation now beats the Average, but the board position barely moved, because 7 of the 9 board metrics are squared errors. Median nMSE is 0.93 (MOESM2) and 0.95 (MOESM4); 15 and 25 targets have nMSE above 1. Height, the recipe round's target, now limits the rank.
