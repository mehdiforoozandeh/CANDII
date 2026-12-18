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

## Files

| File | Content |
|---|---|
| `factors.tsv`, `fit_*.json` | factors of every fit, with libraries, SE and intervals |
| `per_library.tsv` | correlation of each left-out library under both models |
| `grids/fold`, `grids/insample` | moments of each library at every ceiling |
| `fits/` | the four factor files of the board arms |
| `pilot_scores.tsv`, `board.tsv`, `board_by_group.tsv`, `board_per_experiment.tsv` | board test |
| `analyze.py`, `libs/`, `DECISIONS.md`, `JOBS.tsv` | script, library lists, decisions, job ledger |
| `tools/t434/shrink_train.py`, `slurm/t434/shrink_train_job.sh`, `slurm/t434/submit_shrink_train.sh` | code |

Fir: `/scratch/mforooz/t434/leads/shrink-train` (cores, grids, scores, logs). Compute: 112.30
CPU-h reserved of 120.

**TL;DR:** The shrinkage factors can be fitted on training data alone. Fitted on 47 training
libraries that a fold model never saw, they are 0.57, 0.38, 0.29 and 0.68, lower than today's
validation-fitted 0.70, 0.56, 0.31 and 0.73 because the training libraries include rare marks
that the model predicts poorly. On the validation board they tie the validation-fitted factors
(-0.0004 with the model alone, -0.0080 at model share 0.25, noise 0.005). The proposal is to
register them in place of the validation-fitted ones; the same 47 predictions can then refit
the ceiling, which is the next validation-fitted step in the list above.
