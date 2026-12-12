# Rank-loss attribution of the miniCANDI EIC entry: scale or shape?

Date: 2026-12-08. Read-only analysis. No job was submitted.

## Question

Which EIC measures cost miniCANDI the most leaderboard position on the blind boards? Is the loss mostly scale (the seven squared-error measures: mse, mseprom, msegene, mseenh, msevar, mse1obs, mse1imp) or shape (gwcorr, gwspear)? The answer decides whether a scale-only fix (Max's measurement head: CRPS scale error -78%, correlation unchanged) can close the blind gap.

## Inputs

- Entry: Nibi `/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M` (array 29501961 predictions, scored by jobs 29701973-29702109). Its median MOESM2 gwcorr is 0.3568. Files used: `scores/{moesm2,moesm4}_C*M*.tsv` (bootstrap rows), `board_{moesm2,moesm4}.tsv`, `nmse.tsv`.
- Published field: MOESM2 and MOESM4 (25 entrants, 51 experiments, 10 bootstraps), sha256 checked against `eic_score.PUBLISHED_SHA256`. Copies are in the scratchpad; the 2 MB files are not in the vault.
- Validation contrast: Fir `/scratch/mforooz/t406/entry/val_t401_seed0_sparse` (sparse inputs, 43 of 45 experiments scored), against MOESM6 (10 round-1 entrants, eight measures; msevar is excluded because its weights are not reproduced).
- Ranking code: `eic_score.global_ranks` and `combined_ranks` (Nibi `/scratch/mforooz/t399/entry/code/tools/onion_eval/eic_score.py`), which `board_stats.py` calls. Rule from the code: per (experiment, bootstrap), sum over measures of log(rank/(n+1)), then re-rank; squash to min(0.5, r/(n+1)); a missing experiment counts 0.5; per bootstrap, rank the teams on the sum; position = second-best of the 10 bootstrap ranks, ties broken by score_mean. The cap of 0.5 applies to the squashed combined rank, i.e. any combined rank at or above 13.5 of 26 counts the same.
- Reproduction: `rankloss.py` gives position 17 of 26 on MOESM2 (score_mean 0.407413) and on MOESM4 (0.411656), and 2 of 11 on validation. These equal `board_stats.tsv` and `SUMMARY.md`.

Rerun: `python rankloss.py <code tools> <pub dir> <blind entry> <val entry> ../tracks.tsv ../sparse/tracks_sparse.tsv .` (header of `rankloss.py`).

## Context: the field

| board | #1 (score_mean) | median team score_mean | miniCANDI score_mean | cells with squashed rank at the 0.5 cap |
|---|---|---|---|---|
| MOESM2 | Hongyang Li and Yuanfang Guan v1 (0.2897) | 0.353 | 0.4074 | 293 of 510 |
| MOESM4 | BrokenNodes_v3 (0.2765) | 0.343 | 0.4117 | 319 of 510 |

More than half of the (experiment, bootstrap) cells are at the cap. A gain on one measure moves the position only if it pulls a cell below combined rank 13.5.

## 1. Per measure

Share = the measure's mean log(rank) over all (experiment, bootstrap) cells, divided by the sum over measures; rank 1 has log(rank) = 0. Counterfactual positions replace the entry's value in every cell: "median" = the median published entrant's value; "median where better" = the same, but only in cells where the median beats the entry; "rank 1" = just better than the best entrant.

MOESM2 (now 17 of 26; `by_measure_moesm2.tsv`)

| measure | kind | median rank | mean log(rank/27) | share of loss | pos. if median | pos. if median where better | pos. if rank 1 |
|---|---|---|---|---|---|---|---|
| mse | scale | 18.7 | -0.536 | 0.125 | 17 | 17 | 11 |
| gwcorr | shape | 18.0 | -0.804 | 0.113 | 17 | 17 | 12 |
| gwspear | shape | 2.2 | -1.932 | 0.062 | 19 | 17 | 16 |
| mseprom | scale | 18.0 | -0.734 | 0.116 | 17 | 17 | 11 |
| msegene | scale | 18.2 | -0.549 | 0.125 | 17 | 17 | 11 |
| mseenh | scale | 18.1 | -0.624 | 0.121 | 17 | 17 | 11 |
| msevar | scale | 18.5 | -0.728 | 0.117 | 17 | 17 | 11 |
| mse1obs | scale | 20.8 | -0.674 | 0.119 | 17 | 17 | 11 |
| mse1imp | scale | 11.2 | -1.076 | 0.101 | 17 | 17 | 14 |
| all 7 scale | group | | | 0.825 | 20 | 15 | 1 |
| both shape | group | | | 0.175 | 21 | 17 | 1 |

MOESM4 (now 17 of 26; `by_measure_moesm4.tsv`)

| measure | kind | median rank | mean log(rank/27) | share of loss | pos. if median | pos. if median where better | pos. if rank 1 |
|---|---|---|---|---|---|---|---|
| mse | scale | 21.1 | -0.536 | 0.128 | 17 | 17 | 13 |
| gwcorr | shape | 16.1 | -0.944 | 0.109 | 18 | 17 | 16 |
| gwspear | shape | 1.0 | -2.259 | 0.048 | 19 | 17 | 17 |
| mseprom | scale | 21.4 | -0.506 | 0.129 | 17 | 17 | 11 |
| msegene | scale | 22.0 | -0.531 | 0.128 | 17 | 17 | 13 |
| mseenh | scale | 21.0 | -0.553 | 0.127 | 17 | 17 | 13 |
| msevar | scale | 18.8 | -0.695 | 0.120 | 18 | 17 | 15 |
| mse1obs | scale | 11.8 | -1.073 | 0.103 | 18 | 17 | 16 |
| mse1imp | scale | 18.0 | -0.954 | 0.108 | 18 | 17 | 15 |
| all 7 scale | group | | | 0.843 | 19 | 15 | 1 |
| both shape | group | | | 0.157 | 19 | 17 | 8 |

Validation, sparse inputs (now 2 of 11; `by_measure_validation.tsv`): median ranks are 3-5 on the six scale measures, 2 on gwcorr and 1 on gwspear. The scale group holds 0.850 of the loss. Rank 1 on any one scale measure gives position 1; rank 1 on gwcorr alone does not.

Reading:
- The loss is spread almost evenly over the measures (0.10-0.13 each). gwspear is the exception: it is near rank 1 on both blind boards. The scale group holds 0.83-0.84 of the loss, close to its 7 of 9 share of the measures.
- No single measure, moved to the median entrant, changes the position. The cap absorbs it. Moving all seven scale measures to the median only where the median is better gives 15 on both boards; the same for shape gives 17.
- Rank 1 on all seven scale measures gives position 1 on both boards. Rank 1 on both shape measures gives 1 on MOESM2 and 8 on MOESM4.

## 2. Per assay

Share = the assay's part of the total excess squashed score (squashed rank minus 1/27). "Rank 1 here" = rank 1 on all nine measures in that assay's experiments only.

MOESM2 (`by_assay_moesm2.tsv`)

| assay | n | mean combined rank | share of excess | geomean rank, scale | geomean rank, shape | pos. if rank 1 here |
|---|---|---|---|---|---|---|
| M01 ATAC-seq | 3 | 18.8 | 0.074 | 19.0 | 12.0 | 16 |
| M02 DNase-seq | 3 | 18.0 | 0.074 | 22.3 | 4.7 | 16 |
| M16 H3K27ac | 7 | 11.7 | 0.107 | 8.3 | 12.3 | 15 |
| M17 H3K27me3 | 9 | 14.4 | 0.202 | 13.9 | 7.2 | 10 |
| M18 H3K36me3 | 8 | 11.1 | 0.121 | 9.8 | 5.9 | 14 |
| M20 H3K4me1 | 7 | 13.2 | 0.126 | 11.7 | 8.1 | 14 |
| M22 H3K4me3 | 5 | 18.8 | 0.123 | 20.6 | 6.1 | 14 |
| M29 H3K9me3 | 9 | 15.6 | 0.175 | 16.1 | 4.2 | 11 |

MOESM4 (`by_assay_moesm4.tsv`)

| assay | n | mean combined rank | share of excess | geomean rank, scale | geomean rank, shape | pos. if rank 1 here |
|---|---|---|---|---|---|---|
| M01 ATAC-seq | 3 | 4.1 | 0.018 | 5.2 | 6.5 | 17 |
| M02 DNase-seq | 3 | 3.2 | 0.013 | 2.9 | 1.4 | 17 |
| M16 H3K27ac | 7 | 20.0 | 0.170 | 21.5 | 5.1 | 15 |
| M17 H3K27me3 | 9 | 17.1 | 0.215 | 16.2 | 7.9 | 8 |
| M18 H3K36me3 | 8 | 17.2 | 0.184 | 18.9 | 5.7 | 14 |
| M20 H3K4me1 | 7 | 17.3 | 0.162 | 15.6 | 7.6 | 15 |
| M22 H3K4me3 | 5 | 6.0 | 0.049 | 6.7 | 5.5 | 17 |
| M29 H3K9me3 | 9 | 15.8 | 0.190 | 17.7 | 4.3 | 13 |

Moving the scale or the shape measures of one assay to the median entrant changes the position by at most 1 (columns in the tsv).

Reading: the broad marks H3K27me3 (M17) and H3K9me3 (M29) hold the largest share on both boards (0.18-0.22 each). On MOESM2, the accessibility assays and H3K4me3 (M22) are at the cap on every cell, with scale ranks of 19-22. On MOESM4 (quantile-normalized truth), accessibility and H3K4me3 rank 3-6, and the loss moves to H3K27ac and the broad marks. The "shape" geomean rank is low (good) because gwspear is near rank 1 everywhere; gwcorr alone is in `by_experiment_*.tsv`.

## 3. Scale or shape, per experiment

A training-only scale rule exists in the repo: `tools/eic_entry/fit_slope.py`, a per-assay count-slope fit, leave-one-experiment-out. On the t390 validation board it did not move the position (5 of 11 before and after; `../../t390/val_boards_side_by_side/BOARDS.md`). The blind entry already carries the training-fitted depth rule (depth cap at 50 M). No blind scores exist under the slope rule, so this section reports co-occurrence only.

Co-occurrence: "scale bad" = geometric-mean rank over the seven scale measures above (n+1)/2. "Pearson good" = all23 gwcorr at or above the median entrant's.

| board | scale bad, Pearson good (scale signature) | scale bad, Pearson bad (shape signature) | scale ok, Pearson good | scale ok, Pearson bad |
|---|---|---|---|---|
| MOESM2 | 7 | 26 | 7 | 11 |
| MOESM4 | 15 | 23 | 6 | 7 |
| validation (sparse) | 7 | 6 | 28 | 2 |

With gwspear in the shape score (geomean of gwcorr and gwspear ranks; `signature` column of `by_experiment_*.tsv`), the counts are: MOESM2 scale-only 20, both bad 13, shape-only 3, both good 15; MOESM4 scale-only 27, both bad 11, both good 13. gwspear hides the Pearson loss, so the Pearson split above is the one to use.

Reading: on the blind boards, most experiments with poor squared-error ranks also have below-median Pearson correlation (26 of 33 on MOESM2, 23 of 38 on MOESM4). gwspear is near rank 1 while gwcorr is near rank 18. The ordering of bins is right; the relative heights of the high-signal bins are wrong. A single multiplicative scale does not change Pearson correlation, so it does not fix this part.

### Oracle-affine ceiling (uses blind truth; a bound, never a protocol number)

For each experiment, the best affine map of the prediction gives mse = var(truth)(1 - r^2), with r the all23 gwcorr. Its ratio to the current mse is f = (1 - r^2) / nmse, from the board files only. The median f is 0.909 on MOESM2 and 0.669 on MOESM4. The table applies f to the bootstrap rows and reruns the leaderboard (`oracle_affine.tsv`). Applying f to measures other than mse assumes each falls by the same factor; that is an assumption, not a measurement. "Half" uses (1 + f) / 2, i.e. a fix that recovers half of the affine gain.

| measures scaled by f | MOESM2 position | MOESM4 position | validation position |
|---|---|---|---|
| mse only | 15 | 16 | 1 |
| mse, mseprom, msegene, mseenh | 1 | 1 | 1 |
| all 7 scale | 1 | 1 | 1 |
| all 7 scale, half gain | 1 | 11 | 1 |
| mse, mseprom, msegene, mseenh, half gain | 14 | 17 | 1 |

On the all23 mse alone, the affine-oracle mse is at or below the best entrant's on 19 of 51 MOESM2 experiments and 20 of 51 MOESM4 experiments, and above the median entrant's on 10 and 7 (`baseline.tsv`, `oracle_affine_mse_vs_entrants` column).

Reading: the field is tight (#1 at 0.29, the median team at 0.35, miniCANDI at 0.41). A perfect affine fix on the four regional mse measures reaches #1 on both boards. Half of that gain reaches 14 and 17. Max's head is a count-space multiplicative fix, not an oracle affine fit in -log10 p space, so it sits below this ceiling.

## Verdict

The blind rank loss is spread almost evenly over the nine measures, so the seven squared-error measures hold 83-84% of it mostly by count. The measures with the largest single shares are mse, msegene and mseprom (0.125-0.129 each); gwcorr adds 0.11 and gwspear costs almost nothing. Most experiments that lose on squared error also lose on Pearson correlation while they keep rank 1-2 on Spearman, which is a shape (peak-height) signature that a multiplicative scale cannot fix. A scale-only fix reaches #1 only near the oracle-affine ceiling on all four regional mse measures; at half of that gain it reaches 14 (MOESM2) and 17 (MOESM4), so a scale-only fix is not likely to reach #1 alone.

## Not checked

- The rule that each squared-error measure falls by the same factor f as genome-wide mse is not measured. mse1obs, mse1imp and msevar depend on the top-1% bins and on variance weights.
- MOESM2 bootstrap rows of the published entrants have no all23 row here, so the all23 comparisons use the `best_entrant` and `median_entrant` columns of the entry's board files.
- Whether the MOESM4 entry was scored on a quantile-normalized prediction or on the raw track was not checked in `score_ext.py`.
- The fair-protocol blind entry (`slurm/t406/submit_fair_blind.sh`) has not run: Nibi `/scratch/mforooz/t406/FP_blind` does not exist.
- The slope rule (`fit_slope.py`) was not applied to the blind predictions; that would need new scoring jobs.
- The validation board lacks msevar, and 2 of 45 experiments (C34M02, C50M02) are unscored and count as the worst.
- The files are not in `../MANIFEST.tsv`.
