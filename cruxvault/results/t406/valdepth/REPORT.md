# t406 F2: does validation have the blind set's unknown-depth problem, and why does validation rank high?

Date: 2026-12-10. Read-only re-analysis of existing bootstrap score rows. No job was submitted, and no
blind number chose anything. Rebuild: `bash runall.sh` (pulls about 1 MB of small files to
`~/.cache/candii/t406_valdepth`, then runs `tools/t406/valdepth.py`). Ranking code:
`tools/onion_eval/eic_score.py` `global_ranks` (the organizers' statistic; its ranking functions are
identical to the deployed Fir copy). Intervals: bootstrap over experiments, 10,000 resamples, seed 0.

## Check first: positions reproduce the board files

`positions.tsv` recomputes every position from the bootstrap rows. All match the entries' own
`SUMMARY.md` / `board_stats.tsv`: validation 1, 1, 2, 2, 2 of 11; blind 17, 17 (own covariates) and
16, 15 (fair) of 26. The Average's median gwcorr from the same rows (0.482 validation, 0.397 MOESM2)
equals `../blindset/set_summary.tsv` and `../fair/blind/BLIND.md`.

## 1. Which validation entry is #1, and is it fair?

| validation entry (round-1 board, MOESM6 field of 10) | position of 11 | score_mean | depth fed | control |
|---|---|---|---|---|
| t390 final model, dense inputs, own covariates, 20 M cap | **1** | 0.241 | own store depth, capped at 20 M for ChIP | observed control of the target experiment |
| observed target reads, no model (the floor) | 1 | 0.174 | own store depth, uncapped | observed |
| t401 seed 0, dense inputs, own covariates | 2 | 0.325 | own store depth | observed |
| t401 seed 0, sparse inputs, own covariates | 2 | 0.295 | own store depth | observed |
| t401 seed 0, sparse inputs, **fair protocol** | **2** | 0.330 | 50 M (class-typical) | predicted |

Sources: Fir `/scratch/mforooz/eicx/val/rcp_s0_depthcap` (the t390 board, `../../t390/val_boards_final45/BOARDS.md`),
`/scratch/mforooz/t399/entry/val_floor`, `/scratch/mforooz/t399/entry/val_t401_seed0`,
`/scratch/mforooz/t406/entry/val_t401_seed0_sparse{,_fair}`. Fed values are in each entry's
`covariates.tsv` / `cov.tsv`, joined in `depth.tsv`.

- **We know each validation target's depth.** The validation targets are ENCODE experiments in our
  store, so the store depth is known (median 43.6 M reads, `depth_summary.tsv`). The #1 entry used it:
  `tools/eic_entry/depth_cap.py` sets depth to min(own depth, 20 M), and `score_entry.py val-cov`
  feeds the target experiment's **observed control** counts and own fragment length. So the "#1 on
  validation" claim is not comparable to the fair blind rank.
- **The leak is not why validation ranks high.** The same model (t401) under the fair protocol
  (50 M, class-typical covariates, predicted control) also places 2 of 11. Own covariates change
  score_mean only from 0.330 to 0.295, with the same position. Question 3 was therefore already
  answered by an existing scored entry; no rescoring was needed.

## 2. Same fair protocol, validation against blind

### The field

| board | field | fair entry position | Average position (same field + us) | Average among published only |
|---|---|---|---|---|
| validation (MOESM6) | full, 10 round-1 teams | 2 of 11 | 6 of 11 | 7 of 10 |
| MOESM2 | full, 25 final teams | 16 of 26 | 4 of 26 | 3 of 25 |
| MOESM4 | full, 25 final teams | 15 of 26 | 18 of 26 | 17 of 25 |
| validation | 6 teams on both boards | 2 of 7 | 6 of 7 | |
| MOESM2 | same 6 teams | 5 of 7 | 3 of 7 | |
| MOESM4 | same 6 teams | 4 of 7 | 5 of 7 | |

The 6 shared teams are BrokenNodes, Hongyang Li and Yuanfang Guan, KKT-ENCODE-Impute (model 1 on
validation), LiPingChun, Average and Avocado. Dropping msevar from the blind ranking (to match the
validation board's 8 measures) leaves 16 and 15 of 26 unchanged (`positions.tsv`, `no_msevar`).

- Field size and strength do not explain the drop. Against the same 6 teams, the fair entry falls
  from 2 of 7 (validation) to 5 of 7 (MOESM2) and 4 of 7 (MOESM4).
- The Average is a weak validation entrant (7 of 10) but a top MOESM2 entrant (3 of 25). It is the
  same method on both boards, so it is the fixed yardstick below.

### Per measure (`measures_fair.tsv`)

Rank percentile = (rank - 1) / field size; 0 is first. "Ours vs Average" = median over experiments of
log2(our value / Average value) for squared errors, and our value minus Average for correlations.

| measure | val: our pct | MOESM2 | MOESM4 | val: ours vs Average | MOESM2 | MOESM4 |
|---|---|---|---|---|---|---|
| mse | 0.30 | 0.64 | 0.66 | -0.26 [-0.45, +0.01] | +0.04 [-0.01, +0.10] | -0.09 [-0.21, +0.03] |
| gwcorr | 0.20 | 0.29 | 0.20 | +0.023 [+0.004, +0.042] | +0.025 [+0.004, +0.040] | +0.021 [+0.003, +0.037] |
| gwspear | 0.41 | 0.08 | 0.20 | -0.019 [-0.040, +0.014] | +0.017 [-0.001, +0.032] | -0.001 [-0.012, +0.011] |
| mseprom | 0.40 | 0.72 | 0.72 | +0.03 [-0.74, +0.18] | +0.07 [-0.01, +0.12] | -0.07 [-0.20, +0.07] |
| msegene | 0.40 | 0.68 | 0.68 | -0.26 [-0.52, +0.02] | +0.05 [-0.03, +0.08] | -0.19 [-0.36, -0.03] |
| mseenh | 0.31 | 0.72 | 0.74 | -0.26 [-0.55, +0.04] | +0.04 [+0.004, +0.10] | +0.02 [-0.14, +0.15] |
| mse1obs | 0.32 | 0.45 | 0.60 | -0.05 [-0.26, +0.01] | +0.10 [+0.06, +0.12] | +0.15 [+0.07, +0.20] |
| mse1imp | 0.50 | 0.76 | 0.76 | -0.22 [-1.27, +0.19] | +0.14 [-0.10, +0.36] | +0.04 [-0.24, +0.12] |
| msevar | (not ranked) | 0.64 | 0.64 | | +0.00 [-0.03, +0.02] | +0.08 [-0.10, +0.22] |

Correlation behaves the same on both sets: the fair entry beats the Average on gwcorr by +0.02, with
an interval above 0, on all three boards. Height does not: the squared-error percentiles go from
0.30-0.50 on validation to 0.64-0.76 on blind.

### Height against the Average (`height_fair_summary.tsv`)

nMSE = mse / var(truth). The Average's and the median entrant's nMSE use the bootstrap-mean mse
divided by var(truth) = our all23 mse / our nMSE. For our entry this approximation equals the all23
value to 4 decimals (0.8375 against 0.8375 on validation).

| quantity | validation (43) | MOESM2 (51) | MOESM4 (51) |
|---|---|---|---|
| median nMSE, ours | 0.838 [0.791, 0.957], 14 above 1 | 0.926 [0.897, 0.966], 15 | 0.949 [0.833, 1.073], 25 |
| median nMSE, Average | 1.040 [0.870, 1.356], 23 above 1 | 0.916 [0.812, 1.009], 20 | 1.098 [1.026, 1.179], 33 |
| median nMSE, median entrant | 1.020 | 0.908 | 0.911 |
| log2(our nMSE / Average nMSE) | -0.255 [-0.446, +0.008] | +0.040 [-0.008, +0.102] | -0.092 [-0.211, +0.033] |
| mse1obs, ours / Average | 0.965 [0.836, 1.006] | 1.071 [1.043, 1.090] | 1.112 [1.053, 1.151] |
| median gwcorr, ours / Average | 0.546 / 0.482 | 0.427 / 0.397 | 0.416 / 0.385 |

Set contrast (blind median minus validation median, independent resamples of each set):
log2(nMSE ours / Average) +0.295 [-0.001, +0.501] on MOESM2 and +0.164 [-0.156, +0.407] on MOESM4;
log2(mse1obs ours / Average) +0.150 [+0.075, +0.362] and +0.204 [+0.092, +0.425].

### Depth and the truth's tail

| quantity | validation | blind | source |
|---|---|---|---|
| store depth of the target experiment, median (q10-q90) | 43.6 M (17.6-92.8 M) | 213.5 M (155-265 M) | `depth_summary.tsv` |
| targets above 50 M / below 20 M | 17 of 45 / 7 of 45 | 51 of 51 / 0 of 51 | `depth_summary.tsv` |
| median abs log2(50 M / store depth) | 0.72 | 2.09 | `depth_summary.tsv` |
| Spearman, log2(our/Average nMSE) vs log10 depth, within set | +0.07 [-0.26, +0.39] | -0.04 [-0.35, +0.26] (MOESM2), -0.01 [-0.25, +0.24] (MOESM4) | `height_fair_summary.tsv` |
| run type of the target (measurements table) | 42 single-end, 1 paired-end, 1 mixed of 44 | 51 of 51 paired-end | `../blindset/meta_fir.tsv`, `../blindset/targets_pooled.tsv` |
| truth maximum, median | 116 | 617 | `truth_tail.tsv` |
| truth variance share of the top 0.01 % bins, median | 0.091 [0.067, 0.139] | 0.207 [0.102, 0.261] | `truth_tail.tsv` |
| observed reads scored as an entry (floor), median gwcorr | 0.923 (own depth) | 0.724 (capped at 50 M) | `../tracks.tsv` `floor_board_gwcorr` |
| floor median nMSE | 0.398, 13 of 45 above 1 | 0.535, 11 of 51 above 1 | Fir `val_floor` board; `../../t404/DIGEST.md` |

- The "store depth" is the depth of our copy of the target's reads, not the depth that the
  organizers' truth reflects. For blind it is the merged paired-end store row. F1 owns the truth's
  own depth.
- On blind, the observed reads capped at 50 M already reach 1 of 26 on MOESM2 (`../../t404/DIGEST.md`).
  So after the cap, the blind truth behaves like a track of 50 M reads or fewer, as the fair protocol assumes.
- Within each set, depth does not predict our height relative to the Average (all three intervals
  include 0). Depth separates the sets; it does not rank targets within a set. This is the same
  pattern as `../blindset/BLINDSET.md` §2.

## Answer

1. **Validation depth is known, and the #1 entry used it.** The validation targets' reads are in our
   store (median 43.6 M). The entry that ranks 1 of 11 (t390, `rcp_s0_depthcap`) fed each target's
   own depth capped at 20 M, its observed control and its own fragment length. That rank is not
   comparable to the blind fair rank. The comparable validation entry (t401 sparse, fair protocol)
   is already scored: **2 of 11**, the same position as with own covariates (score_mean 0.330 against 0.295).
2. **The rank differs because our height relative to the field gets worse on blind. The field and
   the depth leak do not explain it.**
   - Against the same 6 teams, the fair entry drops from 2 of 7 to 5 of 7 (MOESM2) and 4 of 7 (MOESM4).
   - Correlation transfers: +0.02 over the Average on all three boards, interval above 0.
   - Height does not transfer. On validation our nMSE is below the Average's (log2 -0.26); on MOESM2
     it is equal (+0.04). On the top 1 % observed bins we go from 3 % better than the Average (0.965)
     to 7-11 % worse (1.071, 1.112). The mse1obs set contrast has an interval above 0 on both blind boards.
   - The blind MOESM2 truth has heavier extremes: median maximum 617 against 116, and the top 0.01 %
     of bins hold 21 % against 9 % of the variance. The Average shares the original truth's extremes
     (`../blindset/BLINDSET.md` §3), so it ranks 3 of 25 on MOESM2 but 7 of 10 on validation.
   - Blind targets are all paired-end and 4.9 times deeper in our store (213.5 M against 43.6 M).
     The validation targets are single-end, like the training data. Our own observed reads match the
     validation truth (floor gwcorr 0.923) far better than the blind truth (0.724 at 50 M).
3. **Rescoring under the fair protocol was not needed.** It exists: Fir
   `/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair`, jobs 9296980-9296982 (`../fair/JOBS.txt`).

## Not checked

- No ENCODE portal query was made. The validation truth was taken as the organizers' Synapse
  `validation_data` (original 2019 processing), as every validation SUMMARY.md states. That the
  2019 validation tracks came from the same reads as our store rows was inferred only from the
  floor (gwcorr 0.923), not from file metadata.
- The truth's own effective depth per target, on either set (F1's question).
- The validation round-1 entries are earlier versions of the teams' methods. The shared-team
  comparison treats each team as one entrant on both boards. KKT has two round-1 models; model 1 was used.
- The 2 unscored validation DNase-seq targets (C34M02, C50M02) count as the worst on the validation
  board for every t401 entry.
- The measurements table marks 2 of 44 validation targets paired-end or mixed, while
  `../blindset/targets_pooled.tsv` marks 0 of 43. This was not resolved.
- One seed; no interval on a board position.
