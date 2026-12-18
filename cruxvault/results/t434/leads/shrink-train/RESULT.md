# Shrinkage factor fitted on training data, not on validation data

Date: 2026-12-18. Scope: pilot chromosomes (chr1, chr8, chr21). No model was trained by this lead.
The frozen recipe, the scorer and the registration were not changed. No board row was stamped.

## 1. The answer

Yes: shrinkage factors fitted only on training libraries reproduce the validation-fitted result
on the validation board. With the model alone the board mean changed by -0.0004, and with the
blend at model share 0.25 it changed by -0.0080 (lower is better; noise 0.005; projection error
at most 0.004), so the first is a tie and the second is a tie that leans to the training-fitted
factors. The proposal is to replace the four validation-fitted factors by the four
training-fitted ones; the PI registers it.

Terms. The **shrinkage factor** (rho) of a mark group multiplies the deviation of the rendered
signal track from its own mean: track = m + rho (x - m). A **left-out training library** is a
training experiment that one model, the **fold model**, never used in training (not as a loss
target, not as an input, not in the cross-cell average); 47 of the 237 training libraries are
left out. The **board mean** is the mean over the 45 validation experiments of the squashed
combined rank among the 10 published entries plus ours. **Model share** is the weight of the
model in the blend with the neighbor-cell ridge regression. **Projected** means computed on
the pilot chromosomes and expressed in genome-wide board units.

### How the factor is fitted today

- Rule: `tools/t406/recipe.py` lines 175-185 (`fit_rho`). The factor of a mark group is the
  mean, over the fit libraries of the group, of max(r, 0). r is the Pearson correlation between
  the uncapped rendered signal track and the observed signal track on the scorer's bins. The
  accessibility group also takes the libraries of H3K4me3, H3K27ac, H3K4me2 and H3K9ac
  (`GROUPS` lines 49-52, `group_members` lines 117-120).
- Data: the 43 validation experiments, pilot chromosomes, the mean of three seeds blended at
  model share 0.625, mixed control. Script `cruxvault/results/t434/valboard/make_fits.py` lines
  32-48; input `cruxvault/results/t434/arms/fork8/grid`.
- On the validation board each experiment takes factors fitted without its own cell type
  (`tools/t434/recipe.py` `fit_loco`, lines 389-394; file `valboard/fits/loco_late.json`; read
  at lines 600-602). The blind entry takes the factors fitted on all 43 validation experiments
  (`recipe_v1.json`, key `height`; lines 604-607). The factor is applied at lines 611-625.
- So every factor in the recipe comes from validation experiments. None comes from the scored
  experiment's own cell type on the validation board, and none comes from training data.

### How the training-side fit was made

Each of the 47 left-out training libraries was hidden and imputed by the fold model (seed 0,
993,615 parameters, same configuration as the training-only model) from the other training
assays of its cell type, rendered by the recipe's own code at the library's recorded processing,
and correlated with its official challenge signal track. The factors follow from the recipe's
own rule (`tools/t434/shrink_train.py` `fit_grid`, which calls `fit_rho`). The log of every
prediction states that the library was not a training track of the fold model (47 of 47).

## 2. Comparison

### Factors (`factors.tsv`)

n is the number of libraries; SE is the standard error over libraries; the interval is a 95%
bootstrap over libraries.

| Mark group | Training, never fitted (proposed) | Training, fitted (in-sample, 24 libraries) | Validation, same model form (one seed, no blend) | Validation, recipe today (three seeds, blend) |
|---|---|---|---|---|
| Sharp active | 0.565 (n 26, SE 0.042, 0.486 to 0.642) | 0.562 (n 8, SE 0.069) | 0.670 (n 23, SE 0.026) | 0.701 |
| Broad active | 0.385 (n 11, SE 0.061, 0.265 to 0.492) | 0.377 (n 6, SE 0.050) | 0.537 (n 13, SE 0.051) | 0.560 |
| Repressive | 0.289 (n 7, SE 0.032, 0.235 to 0.349) | 0.316 (n 7, SE 0.031) | 0.251 (n 6, SE 0.035) | 0.312 |
| Accessibility | 0.675 (n 12, SE 0.055, 0.566 to 0.771) | 0.651 (n 6, SE 0.063) | 0.719 (n 13, SE 0.035) | 0.734 |

Support. Sharp active has 26 libraries of 16 assay kinds. Broad active has 11 of 6 kinds.
Repressive has 7 of 2 kinds, which is few. Accessibility has 12, of which only 3 are
DNase-seq; the other 9 are the four sharp marks that the rule lends to this group (the
validation fit has 1 DNase-seq experiment of 13).

### The fitted-library bias (`per_library.tsv`)

The same 24 libraries with the same inputs, under the training-only model (which fitted them)
and under the fold model (which did not). Difference in correlation, fitted minus never fitted:

| Set | n | Mean difference | SE | Libraries with a positive difference |
|---|---|---|---|---|
| All | 24 | +0.038 | 0.012 | 18 |
| Sharp active | 8 | +0.008 | 0.009 | 4 |
| Broad active | 6 | +0.071 | 0.035 | 4 |
| Repressive | 7 | +0.026 | 0.006 | 7 |
| DNase-seq | 3 | +0.078 | 0.043 | 3 |

The bias exists and has the expected sign. Its size is 0.01 to 0.08, at or below the SE of a
group factor. A fit on fitted training libraries would therefore be only slightly too high.

### Why the training-side factors are lower than the validation-side factors

The training-side factors are 0.10 to 0.15 below the validation-side factors for sharp active
and broad active marks. The fitted-library bias has the opposite sign, so it is not the cause.
The cause is the mix of libraries. The left-out training set holds marks that the model
predicts poorly and that the validation set holds less often: H2AK9ac 0.00, the histone variant
H3.3 0.00, H3K79me1 0.11 and 0.18, H4K5ac 0.24, the histone variant H2A.Z in one cell type 0.31.
Several cell types also had many assays left out and so gave few inputs. The four classic sharp
marks agree with validation (H3K4me3 0.75 to 0.89). The factor is a mean over a population of
libraries, and the two populations differ.

### Board test (`board.tsv`)

All arms: the three-seed mean of the training-only model, no ceiling, the frozen scorer's
measures on the pilot chromosomes, projected on the genome-wide board as in
`cruxvault/results/t434/xcell_attn/analyze.py` (measured projection error at most 0.004,
`xcell_attn/pilot_agreement.tsv`). The baseline (validation-fitted factors, own cell type left
out) is the genome-wide board itself. The training-fitted arms use one fixed set of four
numbers for all 43 experiments; no validation data enters them. The interval is a 95%
bootstrap over experiments. Noise of a board mean: 0.005.

| Arm | Model share | Board mean | Difference to validation-fitted | Noise | Interval over experiments | Better / worse experiments |
|---|---|---|---|---|---|---|
| Validation-fitted (baseline) | 1.0 | 0.2957 | 0 | 0.005 | | |
| Training-fitted, never fitted | 1.0 | 0.2954 | -0.0004 | 0.005 | -0.030 to +0.027 | 4 / 14 |
| Training-fitted, in-sample | 1.0 | 0.2957 | 0.0000 | 0.005 | -0.030 to +0.028 | 4 / 13 |
| No shrinkage | 1.0 | 0.2920 | -0.0037 | 0.005 | -0.037 to +0.032 | 14 / 10 |
| Validation-fitted (baseline) | 0.25 | 0.2557 | 0 | 0.005 | | |
| Training-fitted, never fitted | 0.25 | 0.2478 | -0.0080 | 0.005 | -0.035 to +0.014 | 5 / 10 |
| Training-fitted, in-sample | 0.25 | 0.2489 | -0.0069 | 0.005 | -0.032 to +0.015 | 6 / 10 |
| No shrinkage | 0.25 | 0.2656 | +0.0098 | 0.005 | -0.027 to +0.047 | 14 / 14 |

Readings. (1) Training-fitted factors tie the validation-fitted factors at both model shares.
(2) At share 0.25 they lean better by 0.008, which is 1.6 times the noise and inside the
interval over experiments; it is a direction, not a measured gain. (3) The shrinkage step
itself is worth little: removing it changed the board mean by -0.004 with the model alone (a
tie) and by +0.010 with the blend. This agrees with the genome-wide sweep of the factor, which
was flat (`cruxvault/results/t434/room_diag/ROOM.md` line 192: no setting gained more than
0.006).

## 3. By mark group (`board_by_group.tsv`, board mean per group)

| Group | n | Share 1.0: validation-fitted | training-fitted | none | Share 0.25: validation-fitted | training-fitted | none |
|---|---|---|---|---|---|---|---|
| Sharp active | 12 | 0.208 | 0.163 | 0.278 | 0.192 | 0.193 | 0.235 |
| Broad active | 13 | 0.383 | 0.408 | 0.342 | 0.294 | 0.246 | 0.308 |
| Repressive | 6 | 0.336 | 0.339 | 0.347 | 0.310 | 0.310 | 0.349 |
| Other acetylation and H2A.Z | 11 | 0.245 | 0.262 | 0.196 | 0.217 | 0.240 | 0.174 |
| Accessibility | 3 | 0.375 | 0.375 | 0.372 | 0.378 | 0.378 | 0.375 |

The groups are those of the board analysis; the accessibility row holds one model experiment
and the two experiments filled by the Average. The stronger training-fitted shrinkage helps
the sharp marks with the model alone and the broad marks with the blend. It costs on the other
acetylation marks, which do best with no shrinkage at all. These group means rest on 6 to 13
experiments; each has an uncertainty of several hundredths.

## 4. Proposal

Replace `height.rho` of the recipe by the factors fitted on the 47 left-out training libraries
under the fold model, one fixed set for the validation board and for the blind boards:

| Mark group | Today | Proposed |
|---|---|---|
| Sharp active | 0.7010 | 0.5653 |
| Broad active | 0.5602 | 0.3845 |
| Repressive | 0.3123 | 0.2893 |
| Accessibility | 0.7339 | 0.6754 |

File: `fits/train_honest.json` (and `fit_train_honest.json` with every library). The
leave-one-cell-type-out file is then not needed, because no validation experiment enters the
fit. The step no longer uses target-side data; it needs one extra model with a fold of
training libraries left out, which already exists.

Limits of the proposal. (a) The fold model is one seed and is not blended, while the recipe
renders three seeds blended. On the validation grids one seed against three changes the factor
by at most 0.005 (repressive 0.035), and the blend raises it by 0.02 to 0.03; both are below
the SE over libraries. (b) The board test is on the pilot chromosomes with a projection.
(c) The honest factor depends on which libraries are left out; one fold was measured.

The sibling lead on synthetic libraries (`origin/exp/t434-lead-synthetic-libraries`,
`DESIGN.md`) names a model-side replacement of the shrinkage, the mean integrated over the
population of libraries. It had no board result when this report was written.

## 5. Next steps, ranked, with cost

1. Register the replacement and score it genome-wide once at the registered model share. Cost:
   about 25 CPU-h, 1 hour (the recipe loop).
2. Fit the factor on the blended render of the left-out libraries, so that the fit matches the
   recipe's render: build the ridge regression for the 47 libraries with the fold's tables.
   Cost: about 20 CPU-h, no training. Expected change of the factors: +0.02 to +0.03.
3. Fit the other validation-fitted steps on the same 47 predictions (ceiling per assay first:
   the grids of this lead already hold every ceiling, `grids/fold`, so the cost is zero CPU-h
   for the fit and about 12 CPU-h for a board test).
4. More folds, so that every training library has one never-fitted prediction and rare marks
   have more than one library. Cost: about 63 CPU-h of training plus about 45 CPU-h of
   prediction for each fold.
5. A test of no shrinkage on the acetylation marks only. Cost: none beyond a rerun of the
   analysis, but it would be a choice made on validation data, so it needs the training-side
   evidence of step 4 first.

## 6. Other recipe steps fitted on validation data (for the PI; nothing was changed)

| Step | Fitted on | Where |
|---|---|---|
| Shrinkage factor per mark group | Validation experiments (own cell type left out on the validation board; all 43 for the blind boards) | `tools/t406/recipe.py` 175-185; `tools/t434/recipe.py` 389-394, 600-607 |
| Ceiling per assay (H3K27me3 5, H3K4me1 10, H4K20me1 10) | Validation experiments, same grid, same leave-out rule | `tools/t406/recipe.py` 151-172; `recipe_v1.json` key `cap` |
| Ceiling per target from the genome-wide sweep (not in the frozen recipe) | Validation board ranks of the same assay in other cell types | `tools/t434/capsweep.py` 54-67 |
| Model share of the blend (0.625 in the recipe; 0.25 best in the sweep) | Validation experiments: 0.625 from earlier validation targets, 0.25 from the genome-wide validation sweep | `tools/t434/fusion.py` 57; `cruxvault/results/t409/CLOSEOUT.md` 17; `capsweep/w/SWEEP.tsv` |
| The blend's ridge regression (coefficients) | Training experiments only, refitted for each target; the target is never read; the penalty is fixed at 1.0 | `tools/t406/xcell_regress.py` 24-29, 96-110, 150-153 |
| Control mix (half predicted, half class average) | The choice between two arms was made on validation experiments; the class average is from training controls with the own cell type left out | `arms/fork7`; `tools/t406/pconv.py` 364-371 |
| Three-seed arithmetic mean; no smooth ceiling | Chosen on validation arms | `arms/fork6_smooth/ARM.tsv` |
| Render processing (depth, run type, fragment length) | The target experiment's own recorded metadata; no signal of the target | `tools/t434/recipe.py` 163-210 |
| Center of the shrinkage | The rendered track's own mean; no observed data | `tools/t434/recipe.py` 623-625 |
| Calibrated count distribution | Validation tracks; already dropped by the PI | `recipe_v1.json` key `icc_distribution` |

## 7. Not determined

- The genome-wide board mean of the training-fitted factors. It is projected from the pilot
  chromosomes.
- The seed-to-seed spread of the honest factors. One fold model with one seed exists.
- Whether another fold gives the same factors. The broad active factor rests on 11 libraries,
  two of which have a correlation near zero.
- The factor of a blended, three-seed render fitted on training data (step 2 above).
- The naive in-sample factor with all training assays as inputs. Both models were given the
  same reduced inputs, so the in-sample column is a lower bound of the naive fit.
- A DNase-seq factor of its own: 3 training libraries support it, and the rule mixes them with
  9 sharp-mark libraries.

## Verification by a second route

- Fit code: it reproduces the four frozen factors from the validation grid to 1e-12
  (`tests/test_t434_shrink_train.py`).
- Truth and render path: on two validation experiments the correlation equals the stored
  validation grid to 10 digits.
- Scoring path: the validation-fitted arm equals the earlier pilot board on all 43 experiments
  and 8 measures (largest relative difference 3e-15, printed by `analyze.py board`).
- Headline: the tie agrees with the independent genome-wide sweep of the factor, in which a
  scale of 0.70 to 0.85 on the validation-fitted factors (the proposed factors are 0.69 to 0.93
  of them) moved the mean combined rank from 3.48 to 3.45 and 3.34
  (`cruxvault/results/t434/capsweep/rho/SWEEP.tsv`, model share 0.625).

## 8. Model share of the blend, fitted on training data (second assignment, 2026-12-18)

The model share is the weight of the model in the blend of the model with the neighbour-cell
ridge regression. The recipe file holds 0.625. The genome-wide sweep on the validation board
chose 0.25, which is a choice made on scored experiments. This section fits the share on the
47 left-out training libraries of the fold model, as section 2 did for the shrinkage factor.

**Result.** The training-side best share is 0.375. Share 0.25 is not excluded (1.8 SE from the
best). Share 0.625 is not excluded (1.7 SE). Share 1.0, that is, the model alone, is excluded
(2.9 SE). By the rule written before the scores existed, the recipe keeps 0.25. The
training-side fit therefore supports the validation-side choice of a low model share, and a
low share is no longer a choice that rests on scored experiments alone.

### Method (rules in `DECISIONS.md` entries 9 to 16, written before any score)

- The ridge of each left-out library was fitted with the fold's tables and the fold's
  cross-cell mean. Both hold only the 190 libraries that the fold model fitted. The target and
  the other 46 left-out libraries were never read.
- 45 of the 47 libraries have a ridge. Two have none, because no training cell type holds the
  same mark: the acetylation of histone H2A at lysine 9 in one cell type, and the histone
  variant H3.3 in another. These two were left out, because their blend equals the model at
  every share.
- Each library was blended at 8 shares, rendered with the recipe's render path, and scored with
  the frozen scorer's eight board measures on chr1, chr8 and chr21.
- The shrinkage factor was refitted for each share (the recipe's rule on the left-out libraries
  of other cell types), because the factor is a mean correlation and the correlation changes
  with the share. `factors_by_share.tsv` holds the refitted factors.
- A training library has no published rival entries, so the board mean does not exist for it.
  The statistic is the mean combined rank: for each library the 8 shares are ranked against
  each other on the eight measures, combined as the organizers combine ranks; 1 is best and 8
  is worst. The uncertainty is a bootstrap over libraries (10,000 draws).

### All 45 libraries (`share_fit/share_scores.tsv`, rows `all`, factor `refit`)

| model share | mean combined rank | difference to the best | SE of the difference | share of bootstrap draws in which it is best |
|---|---|---|---|---|
| 0 (ridge alone) | 4.36 | +0.49 | 0.50 | 0.156 |
| 0.125 | 4.33 | +0.47 | 0.37 | 0.024 |
| **0.25** | 4.24 | +0.38 | 0.21 | 0.003 |
| **0.375** | **3.87** | 0 | | 0.687 |
| 0.5 | 4.11 | +0.24 | 0.23 | 0.117 |
| **0.625** | 4.51 | +0.64 | 0.37 | 0.012 |
| 0.75 | 5.04 | +1.18 | 0.49 | 0.001 |
| 1.0 (model alone) | 5.53 | +1.67 | 0.58 | 0.001 |

The 95% bootstrap interval of the best share is 0 to 0.5. Share 0.25 is inside it. Share 0.625
is outside it, although the 2 SE test does not exclude 0.625; the two tests disagree on 0.625
and agree on 0.25 and 1.0.

The optimum is flat between 0 and 0.5. The result changes with the shrinkage factor: with no
shrinkage, shares 0.25 and 0.375 tie (3.89 each); with the fixed factors of section 2, the best
share is 0 (4.19) and share 0.25 scores 4.40. The mean correlation over libraries peaks at
share 0.25 (0.5408, against 0.5405 at 0.375, 0.5321 at 0.625 and 0.4983 at 1.0). Against share
0.25, share 0.625 has a higher error on 5 of the 6 error measures (for example +6.6% at
promoters and +7.0% on the top 1% of predicted bins) and a lower error on the top 1% of
observed bins (-1.7%) (`measures_against_share_0.25.tsv`).

### By mark group (factor `refit`)

| mark group | libraries | best share | score at 0.25 | score at 0.625 | score at 1.0 | excluded at 2 SE |
|---|---|---|---|---|---|---|
| sharp active marks | 25 | 0.375 | 4.24 (+0.52, SE 0.29) | 4.40 (+0.68, SE 0.54) | 5.92 (+2.20, SE 0.77) | 1.0 |
| broad active marks | 10 | 0.5 | 4.50 (+0.90, SE 0.57) | 4.00 (+0.40, SE 0.53) | 4.70 (+1.10, SE 1.13) | none |
| repressive marks | 7 | 0 | 4.43 (+0.57, SE 0.75) | 4.86 (+1.00, SE 1.88) | 4.29 (+0.43, SE 2.32) | none |
| DNase-seq | 3 | 0 | 3.00 | 6.33 | 8.00 | not testable |

For the repressive marks the share does not matter inside the noise. The three DNase-seq
libraries have the same order of shares (the ridge alone is best, the model alone is worst), so
the bootstrap SE is zero and the test has no meaning with 3 libraries.

### The two marks that carry the 2019 blind board

| mark | libraries | best share | score at 0.25 | score at 0.625 | score at 1.0 |
|---|---|---|---|---|---|
| H3K4me3 | 5 | 0.125 | 4.20 (+0.40, SE 0.54) | 4.60 (+0.80, SE 1.76) | 5.20 (+1.40, SE 2.72) |
| H3K27ac | 2 | 0 | 3.00 | 6.00 | 8.00 |
| both | 7 | 0 | 3.86 (+0.71, SE 0.66) | 5.00 (+1.86, SE 1.66) | 6.00 (+2.86, SE 2.36) |

(`combined_rank_per_library.tsv`.) The H3K4me3 libraries split. In 3 of the 5 the ridge side
is best; in 2 of the 5 the order is the exact reverse and the model alone is best. No share is
excluded for H3K4me3. For H3K4me3 the mean correlation is 0.833 at share 0, 0.840 at 0.25,
0.842 at 0.625 and 0.824 at 1.0, so the shares differ by less than 0.02. Both H3K27ac libraries
have the same order: a lower model share is better at every step (mean correlation 0.591 at
share 0, 0.575 at 0.25, 0.542 at 0.625, 0.502 at 1.0). With 2 libraries the bootstrap SE is
zero and is not a measure of uncertainty. These libraries give no evidence that a low model
share costs on H3K4me3 or H3K27ac. They cannot rule out a cost on the blind board either: 7
libraries, one seed, pilot chromosomes, and training cell types that are not the blind cell
types.

### Limits

1. The fold model is one seed. The recipe blends a three-seed mean, which is a better model.
   The training-side optimum is therefore biased toward the ridge, that is, toward a lower
   share than the recipe needs. The direction of this bias favors 0.375 or higher over 0.25.
2. The fold model fitted 190 libraries, and the recipe's model fitted 237.
3. The fold's cross-cell mean holds the DNase-seq view without deduplication; the recipe's
   holds the deduplicated view.
4. The statistic ranks shares against each other. It is not the board mean, and a difference
   in this statistic does not convert to a difference on the board.
5. Pilot chromosomes only.

### Proposal

Keep the model share at 0.25, by the rule fixed in advance. A share of 0.375 is equally
defensible: it is the training-side optimum, it is the direction that limit 1 favors, and on
the validation board the sweep is nearly flat between the two (`capsweep/w/SWEEP.tsv` has no
point at 0.375; it has 3.20 at 0.25 and 3.30 at 0.45, mean combined rank among the entries).
The PI decides. This lead changed no recipe file.

## Files

| File | Content |
|---|---|
| `factors.tsv`, `fit_*.json` | factors of every fit, with libraries, SE and intervals |
| `per_library.tsv` | correlation of each left-out library under both models |
| `grids/fold`, `grids/insample` | moments of each library at every ceiling |
| `fits/` | the four factor files of the board arms |
| `share_fit/` | section 8: `analyze_share.py`, the 45 score tables in `scores/`, `share_scores.tsv`, `combined_rank_per_library.tsv`, `factors_by_share.tsv`, `measures_against_share_0.25.tsv`, `targets.tsv` |
| `pilot_scores.tsv`, `board.tsv`, `board_by_group.tsv`, `board_per_experiment.tsv` | board test |
| `analyze.py`, `libs/`, `DECISIONS.md`, `JOBS.tsv` | script, library lists, decisions, job ledger |
| `tools/t434/shrink_train.py`, `slurm/t434/shrink_train_job.sh`, `slurm/t434/submit_shrink_train.sh` | code |

Fir: `/scratch/mforooz/t434/leads/shrink-train` (cores, grids, scores, logs). Compute: 112.30
CPU-h reserved of 120 for sections 1 to 7. With section 8 the total is 143.96 CPU-h reserved of the
raised cap of 145 (`JOBS.tsv`).

**TL;DR:** The shrinkage factors can be fitted on training data alone. Fitted on 47 training
libraries that a fold model never saw, they are 0.57, 0.38, 0.29 and 0.68, lower than today's
validation-fitted 0.70, 0.56, 0.31 and 0.73 because the training libraries include rare marks
that the model predicts poorly. On the validation board they tie the validation-fitted factors
(-0.0004 with the model alone, -0.0080 at model share 0.25, noise 0.005). The proposal is to
register them in place of the validation-fitted ones; the same 47 predictions can then refit
the ceiling, which is the next validation-fitted step in the list above. The model share of the blend was also
fitted on the same 47 libraries: the best share is 0.375, share 0.25 is 1.8 SE from it and
share 0.625 is 1.7 SE from it, and the model alone is excluded. By the rule fixed in advance
the recipe keeps 0.25; the 5 H3K4me3 and 2 H3K27ac libraries show no cost of a low share, but
they are too few to settle the blind board.
