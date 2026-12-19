# t434 arm rules

Written 2026-12-13, before any arm is scored (plan interface I7). An arm is an alternative to the
default choice of one fork of `cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md`. This file
is frozen once the first arm is scored. After that, a change is a dated amendment at the end of
this file, with its reason. Each amendment is also logged in `.longrun/DECISIONS.md` and reported
to the PI at the next milestone. No rule changes silently. An amendment does not wait for PI
sign-off.

## Validation arms (forks 4, 5, 6, 7, 8)

- Set: the 45 validation targets on the pilot chromosomes (chr1, chr8, chr21; chr21 is never
  subsampled by prefix). Model: the train-only twin, i.e. the same recipe trained on the train
  split only. Core: the 3-seed ensemble core. The ceiling and rho are fitted leaving the target's
  cell type out.
- Primary metric: `floored_mean_raw_r2`, i.e. the mean over tracks of raw R² on raw -log10 p, with
  negative values counted as 0.
- Reported with the primary: `gwcorr` median, `mse1obs` median, `s` (sd of prediction / sd of
  truth), and raw R² mean.
- Interval: 95% bootstrap over cell types (the resample unit is the cell type, with all its
  targets).
- Decision: an arm replaces the default only when (1) the 95% interval of (arm minus default) on
  the primary is above 0, and (2) the `gwcorr` median of the arm is not lower than that of the
  default. Otherwise the default stays.
- Output: `python -m tools.t434.arms compare --default D --arm A --out <fork folder>/ARM.tsv`,
  columns `fork, arm, set, n_targets, metric, value, lo, hi, delta_vs_default, delta_lo, delta_hi,
  verdict`.

## ICC arms (fork 13, ICC distribution)

- Primary metric: `pit_deviation_pooled`. Guard: `count_crps`.
- A difference counts when the gap of the seed means is above 2 x the larger seed SD.
- Seed 0 is scored first. Seeds 1 and 2 are scored only when the seed-0 gap is above the base's
  seed SD.

## Fork 4 skip rule (MOESM4; PI-approved)

- MOESM4 is pursued while a validation-chosen MOESM4 arm improves on position 9 of 26 (the t406
  truth-matched look).
- If, after blind entry 1, both MOESM4 arms (corrected processing raw; corrected processing plus
  the organizers' quantile normalization) place worse than 9 of 26, MOESM4 is reported and no
  longer optimized. The record of that is `cruxvault/results/t434/arms/fork4/SKIP.md`.

## PI forks

A result that would overturn a fork the PI chose (fork 9, the arithmetic mean of the 3 seeds; fork
8, late fusion as the default) is reported to the PI. It changes no recipe until the PI rules.

## Amendments

1. **The set is 43 validation targets, not the 45 this file froze (line 12).** Recorded
   2026-12-15, after the audit found that every arm report since the first one scored 43 while
   this file still said 45. The reason was decided and written down in `default/DECISIONS.md`
   item 1 at the time, but never carried here, which this file's own amendment rule requires.
   Two of the 45, C34M02 and C50M02, have no target row in the `eic_v1_3` tables, so they have
   no predicted core and no processing row (`valpilot/VALPILOT.md`); the truth cache still holds
   all 45. No arm was scored on a different set from any other, and no verdict changes.
