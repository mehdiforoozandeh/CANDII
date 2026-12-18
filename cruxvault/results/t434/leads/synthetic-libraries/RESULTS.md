# Results of the two experiments of this lead (status 2026-12-18, 13:45 UTC)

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
