# Results of the two experiments of this lead (final, 2026-12-18, 17:30 UTC)

Sections A and B are the interim record of 13:45 UTC. Sections C to E are final and supersede every "pending" line above them.

Terms are those of `DESIGN.md`. All numbers are in the imputation condition, 64 confirmation
regions on chr1, chr8 and chr21, the target is the second half of the library's reads. Tables:
`tables/layer_by_setting.tsv`, `tables/layer_per_library.tsv`, `tables/gap.tsv`.

## A. The measurement layer without training (experiment 3, step 1): verdict in, choice pending

Three frozen seeds, 41 validation libraries (2 with a defect are apart), 46 training libraries.
Changes are paired within a library; the value after "±" is the standard error across libraries.

| setting, validation libraries | seed | squared error over variance | change | likelihood change | 90% coverage (calibrated) | peak stratum coverage (calibrated) | pooled PIT deviation |
|---|---|---|---|---|---|---|---|
| unchanged | 0 / 1 / 2 | 0.689 / 0.863 / 0.688 | | | 0.960 (0.970) / 0.961 (0.970) / 0.958 (0.971) | 0.869 / 0.817 / 0.820 (0.915) | 0.0113 / 0.0064 / 0.0064 |
| up to 8 identities | 0 / 1 / 2 | 0.721 / 0.816 / 0.724 | +0.032 ± 0.037 / -0.046 ± 0.096 / +0.036 ± 0.030 | -0.005 ± 0.020 / +0.008 ± 0.012 / +0.003 ± 0.011 | 0.974 / 0.968 / 0.967 (0.969) | 0.938 / 0.896 / 0.910 | 0.0068 / 0.0087 / 0.0125 |
| strength, log spread 0.2 | 0 / 1 / 2 | 0.683 / 0.858 / 0.685 | -0.006 ± 0.003 / -0.004 ± 0.002 / -0.003 ± 0.001 | -0.010 ± 0.006 / -0.004 ± 0.003 / -0.006 ± 0.003 | 0.967 / 0.966 / 0.964 (0.969) | 0.880 / 0.830 / 0.837 | 0.0107 / 0.0048 / 0.0049 |
| strength, log spread 0.3 | 0 / 1 / 2 | 0.679 / 0.855 / 0.682 | -0.010 ± 0.004 / -0.008 ± 0.003 / -0.006 ± 0.002 | -0.011 ± 0.008 / -0.004 ± 0.003 / -0.006 ± 0.003 | 0.969 / 0.968 / 0.966 (0.969) | 0.895 / 0.845 / 0.853 | 0.0112 / 0.0046 / 0.0042 |

Verdict by the rule written in `DESIGN.md` (likelihood and pooled PIT deviation better by more
than 2 standard errors in all three seeds): **neither layer works.** The verdict does not depend
on the setting, because no setting of either family passes in all three seeds.

- The identity-integrated prediction repairs the pooled coverage (0.974, 0.968, 0.967 against
  0.969 calibrated) and most of the peak stratum. Its likelihood per library is a tie, and the
  pooled PIT deviation is worse in seeds 1 and 2. The 24-region gain of the design round
  (likelihood 1.2605 to 1.2497) did not hold at 64 regions and three seeds.
- The strength-integrated distribution gives a small gain of the same sign in all three seeds:
  squared error over variance -0.006 to -0.010, likelihood -0.004 to -0.011 per library at a
  log spread of 0.3. Each is between 1.2 and 2.4 standard errors. It is the model-side
  alternative to the recipe's shrink factor, and its effect on the mean is about 1% of the
  squared error. The mean was not rendered to the signal-track scale (not cheap: it needs the
  genome-wide stores and the frozen scorer).
- The mechanism replicated in all three seeds: a training library under the identities of
  other training libraries loses +0.097 ± 0.023, +0.138 ± 0.037 and +0.112 ± 0.032.

Pending: the setting that the left-out training libraries choose. It needs the fold baseline
model of the calibration lead, which was at step 10,250 of 20,000 at 13:40 UTC.

## B. Anonymous targets (experiment 1): trained and scored; the baseline is pending

One seed, the calibration lead's fold (47 left out, 190 fitted), 20,000 steps, 22.0 CPU-h.

| measure | 47 left-out libraries | fitted libraries (42, weighted to the same mark-group mix) | gap |
|---|---|---|---|
| squared error over variance | 0.776 | 0.668 | 0.108 ± 0.054 |
| Pearson correlation | 0.583 | 0.628 | -0.044 ± 0.033 |
| PIT deviation per library | 0.0315 | 0.0165 | 0.0150 ± 0.0061 |
| 90% coverage (calibrated) | 0.961 (0.971) | 0.971 (0.967) | |
| oracle log strength, standard deviation | 0.40 | 0.15 | |

The gap is as large as the gap that the design round expected for the baseline (0.11 and
0.016). So the model without the output identity still knows the libraries that it fitted: it
finds them through its inputs. The decision rule needs the baseline's own gap; if that gap is
near 0.11, the verdict is **fails**.

On the 41 validation libraries the pooled distribution of this model is close to calibrated:
coverage 0.967 against 0.969, low-band ratio 0.95, peak-band ratio 0.80, pooled PIT deviation
0.0029, likelihood 1.239, squared error over variance 0.700, PIT deviation per library 0.028.
The comparison model for these numbers is the fold baseline, not the frozen model, because the
frozen model fitted 47 more libraries.

## C. Anonymous targets: final verdict against the fold baseline. Verdict: tie by the rule; the gap closed because fitted libraries got worse.

Baseline = the calibration lead's fold model (same tables, seed, steps; the output identity kept).
Source: `tables/gap.tsv`, `tables/layer_by_setting.tsv`, `tables/layer_per_library.tsv`.

| measure | baseline: left-out / fitted / gap | anonymous targets: left-out / fitted / gap | gap as a share of the baseline gap |
|---|---|---|---|
| squared error over variance | 0.801 / 0.594 / 0.207 ± 0.063 | 0.776 / 0.668 / 0.108 ± 0.054 | 0.52 |
| PIT deviation per library | 0.0271 / 0.0147 / 0.0123 ± 0.0045 | 0.0315 / 0.0165 / 0.0150 ± 0.0061 | 1.22 |
| oracle log strength, SD | 0.39 / 0.09 | 0.40 / 0.15 | |

Rule (written before the result): works at 0.5 or less of the baseline gap in both measures;
fails at 0.8 or more in squared error over variance; between is a tie. The squared-error gap is
at 0.52 and the PIT gap did not shrink, so the verdict is a **tie**, and it is not "works".

Paired change, anonymous targets minus baseline, per library:

| libraries | squared error over variance | Pearson | likelihood | PIT deviation |
|---|---|---|---|---|
| 42 fitted | +0.075 ± 0.026 | -0.015 ± 0.006 | +0.005 ± 0.012 | +0.001 ± 0.002 |
| 47 left out | -0.025 ± 0.030 | -0.011 ± 0.006 | +0.018 ± 0.014 | +0.004 ± 0.004 |
| 41 validation | -0.023 ± 0.036 | -0.008 ± 0.007 | -0.009 ± 0.012 | -0.006 ± 0.004 |

The gap halved because the fitted libraries lost accuracy. The left-out and the validation
libraries did not gain beyond the noise on any per-library measure.

Pooled distribution measures on the 41 validation libraries (baseline to anonymous targets):
90% coverage 0.962 to 0.967 (calibrated 0.970 and 0.969), peak stratum coverage 0.850 to 0.911
(calibrated 0.917), low-band ratio 2.07 to 0.95, peak-band ratio 0.70 to 0.80, pooled PIT
deviation 0.0125 to 0.0029. On the 47 left-out libraries: pooled PIT deviation 0.0113 to 0.0050,
peak stratum coverage 0.798 to 0.863, low-band ratio 1.72 to 1.54. The pooled distribution is
better in both sets. This is one seed, and the pooled measures have no standard error here.

The pilot board was not run (coordinator order: one seed cannot resolve its seed spread of 0.032).

## D. The layer without training: the choice on the left-out training libraries

Rule: lowest pooled negative log likelihood on the 47 left-out libraries of the baseline
(`tables/layer_choice.tsv`).

- Identity-integrated: the unchanged prediction wins (1.1802 against 1.2035, 1.1924 and 1.1915
  for 2, 4 and 8 identities). **No identity-integrated layer is chosen.**
- Strength-integrated: log spread **0.4** wins (1.1710 against 1.1802 unchanged).
- The chosen strength setting on the validation libraries of the three frozen seeds: squared
  error over variance -0.014 ± 0.006, -0.013 ± 0.005, -0.008 ± 0.004; likelihood
  -0.011 ± 0.009, -0.003 ± 0.004, -0.006 ± 0.004; 90% coverage 0.971, 0.969, 0.968 against
  0.968 calibrated; peak stratum coverage 0.909, 0.863, 0.872 against 0.915; pooled PIT
  deviation 0.0118, 0.0053, 0.0036 against 0.0113, 0.0064, 0.0064 unchanged.
- Verdict by the rule (likelihood and pooled PIT deviation better by more than 2 standard
  errors in all three seeds): **does not work.** The likelihood gain is under 2 standard errors
  in every seed. The gain in squared error is over 2 standard errors in every seed and is
  about 1.5% of the error.

## E. Which input lets the anonymous-target model recognise a fitted library

Check: the anonymous-target model, 42 fitted and 47 left-out libraries, 24 regions, the
covariates of the INPUT tracks changed (`tables/input_key.tsv`).

| input covariates | fitted: squared error over variance | left out | fitted: PIT deviation | left out |
|---|---|---|---|---|
| as trained | 0.670 | 0.767 | 0.017 | 0.030 |
| identity covariates of the inputs "unknown" | +0.026 ± 0.018 | -0.005 ± 0.015 | +0.045 ± 0.006 | +0.013 ± 0.005 |
| all input covariates neutral | +0.025 ± 0.022 | -0.016 ± 0.018 | +0.049 ± 0.005 | +0.018 ± 0.005 |

- The identity covariates of the cell type's other assays (the input side) are a key for the
  level and the distribution of a fitted library: without them the PIT deviation of fitted
  libraries rose 3.5 times more than that of left-out libraries (difference 0.032, about 4
  standard errors). The processing covariates of the inputs add nothing to this.
- They are not the key for the mean: the fitted-against-left-out difference in squared error
  stayed at 0.07 (0.696 against 0.762). That part must come through the count inputs, the
  cross-cell average or the control. I could not separate these three: it needs dataset changes
  and forward passes beyond the cap.
- The "unknown" code on the input side was never seen in training, so only the difference
  between fitted and left-out libraries is read.
