---
title: zero-shot baseline of the cross-cell-type programme
status: final
date: 2026-12-19
---

# Zero-shot baseline: four training cell types left out

Terms. A **library** is one experiment (one assay in one cell type). **Left out** means the full status of a validation library: never a loss target, never an input in training, and not summed into the cross-cell average input. The **model** is the unchanged small model (993,615 parameters, seed 0, 20,000 steps). The **neighbor-cell ridge** is a ridge regression that predicts a target assay from the same assays of other cell types. The **plain blend** mixes the model and the ridge in log space with a stated model share. The **mean-matched blend** first multiplies the ridge by sum(model) / sum(ridge), then blends. The **shape-only blend** takes the rank order from the blend and the heights from the model. The **run-type tag cap** renders a track at no more than 30 million tags (single-end and mixed ChIP-seq), 60 million (paired-end ChIP-seq) or 50 million (DNase-seq, ATAC-seq), as the official pipeline does. **r** is the Pearson correlation of the rendered track with the truth. **Best slope** is the least-squares factor that would fit the prediction to the truth; 1 is a correct height. **SE** is the standard error over libraries of a paired per-library difference.

## 1. Answer

On four cell types that the model never saw (NCI-H929, trophoblast cell, DND-41, K562; 44 libraries), the model alone reaches a mean r of 0.543, and the blend with the neighbor-cell ridge at model share 0.25 adds +0.052 (SE 0.011; better on 36 of 42 libraries). The mean-matched blend ties the plain blend on these cell types and on the paired-end targets: its r differs by -0.001 (SE 0.001) and its squared error by +0.008 log units (SE 0.033), and its only measured effect is a smaller height error (-0.098 log units, SE 0.045). The cost of never seeing the cell type is not measurable with nine libraries and one seed (r -0.014, SE 0.018, against a model that held out the same libraries only), and the model's heights for a paired-end view and a single-end view of the same reads agree inside the design limit.

## 2. Comparison tables

All numbers are on chromosomes 8 and 21, seed 0, against the official signal tracks unless stated. One seed gives a direction, not a measured gain. A difference inside 2 SE is a tie.

### 2.1 Zero-shot yardstick: 42 libraries whose assay exists in a remaining training cell type

Source: `tables/z_arms.tsv`, `tables/z_against_plain_blend.tsv`, `tables/height_check.txt`. Differences are against the model alone on the same libraries. "log error" is the log of squared error over variance; lower is better.

Run-type tag cap (headline):

| variant | mean r | r difference (SE) | better / worse | log error difference (SE) | median best slope |
|---|---|---|---|---|---|
| model alone (baseline) | 0.543 | | | | 1.59 |
| plain blend, share 0.625 | 0.582 | +0.040 (0.006) | 39 / 3 | -0.039 (0.012) | 1.60 |
| plain blend, share 0.25 | 0.595 | +0.052 (0.011) | 36 / 6 | -0.038 (0.031) | 1.50 |
| mean-matched blend, share 0.625 | 0.582 | +0.039 (0.006) | 39 / 3 | -0.029 (0.020) | 1.66 |
| mean-matched blend, share 0.25 | 0.594 | +0.052 (0.011) | 35 / 7 | -0.030 (0.049) | 1.45 |
| shape-only blend, share 0.625 | 0.572 | +0.029 (0.005) | 38 / 4 | -0.032 (0.006) | 1.62 |
| shape-only blend, share 0.25 | 0.578 | +0.036 (0.009) | 34 / 8 | -0.047 (0.013) | 1.60 |
| ridge alone | 0.592 | +0.050 (0.014) | 30 / 12 | -0.001 (0.049) | 1.42 |

Recorded depth:

| variant | mean r | r difference (SE) | better / worse | log error difference (SE) |
|---|---|---|---|---|
| model alone (baseline) | 0.549 | | | |
| plain blend, share 0.625 | 0.585 | +0.037 (0.005) | 39 / 3 | -0.053 (0.020) |
| plain blend, share 0.25 | 0.597 | +0.048 (0.010) | 36 / 6 | -0.036 (0.047) |
| mean-matched blend, share 0.25 | 0.597 | +0.048 (0.010) | 36 / 6 | -0.005 (0.064) |
| shape-only blend, share 0.25 | 0.584 | +0.036 (0.009) | 35 / 7 | -0.053 (0.014) |

Mean-matched blend against the plain blend, both at share 0.25, paired on the same libraries:

| set, depth | n | r difference (SE) | log error difference (SE) | height error difference (SE) |
|---|---|---|---|---|
| all, cap | 42 | -0.0009 (0.0007) | +0.008 (0.033) | -0.098 (0.045) |
| all, recorded | 42 | -0.0000 (0.0007) | +0.031 (0.043) | -0.049 (0.048) |
| paired-end or mixed, cap | 5 | +0.0035 (0.0017) | +0.060 (0.155) | -0.189 (0.221) |
| paired-end or mixed, recorded | 5 | +0.0053 (0.0024) | +0.213 (0.241) | +0.018 (0.214) |

The height error is the absolute log of the best slope. The mean-match factor has a median of 1.03 and a range of 0.61 to 1.72 over the 42 libraries (`tables/z_per_library.tsv`).

The two libraries whose assay no remaining training cell type holds (H3F3A in NCI-H929, H4K12ac in trophoblast cell) are apart: the model alone has r -0.03 and -0.23 at recorded depth. The model never trained these two outputs, and no ridge can be fitted. They are not a test of anything.

### 2.2 Zero-shot cost: the same nine libraries, the same inputs, three models

Source: `tables/cost.tsv`, `tables/cost_per_library.tsv`. The library-fold model held out these nine libraries but saw other libraries of their cell types. The full model (seed 0) trained on them.

| comparison (model alone) | depth | n | mean r, first | mean r, second | r difference (SE) | first worse in |
|---|---|---|---|---|---|---|
| zero-shot minus library-fold | cap | 9 | 0.524 | 0.538 | -0.014 (0.018) | 6 |
| zero-shot minus library-fold | recorded | 9 | 0.522 | 0.534 | -0.012 (0.018) | 4 |
| zero-shot minus full | cap | 9 | 0.524 | 0.570 | -0.046 (0.028) | 6 |
| library-fold minus full | cap | 9 | 0.538 | 0.570 | -0.032 (0.017) | 7 |

All three differences are inside 2 SE. The sign is the expected one. The largest single loss is H2AFZ: r 0.50 against 0.63 in trophoblast cell and 0.63 against 0.68 in DND-41. The zero-shot model's heights are worse on these libraries (best slope 4.5, 6.1, 2.4 against 2.4, 3.5, 1.1 for the library-fold model on H2AFZ in DND-41, H3K9ac in K562, H2BK12ac in trophoblast cell).

### 2.3 Processing yardstick: the same reads as a paired-end view and as a single-end view

Six libraries of NCI-H929 (four paired-end, two mixed). Each view is scored against the track built from its own counts. Source: `tables/p.tsv`. The design limit for the height difference is log 1.25 = 0.223.

| variant, at the cap | n | mean r, paired-end view | mean r, single-end view | r difference (SE) | log slope difference (SE) |
|---|---|---|---|---|---|
| model alone | 6 | 0.334 | 0.358 | -0.025 (0.013) | -0.007 (0.079) |
| plain blend, share 0.25 | 5 | 0.579 | 0.596 | -0.017 (0.015) | +0.008 (0.050) |
| mean-matched blend, share 0.25 | 5 | 0.584 | 0.600 | -0.017 (0.015) | -0.038 (0.042) |

At recorded depth the model alone gives -0.015 (0.016) in r and +0.016 (0.068) in log slope. Every height difference is inside the limit, and every r difference is inside 2 SE. The paired-end view is slightly harder in r for every variant. The plain blend is too high in both views (mean log slope +0.66 and +0.65); the mean-matched blend lowers this to +0.22 and +0.26.

### 2.4 Second-route checks

- Two truths. On the six NCI-H929 libraries the official track and the count-built track give the same order of variants (`tables/check_truths.tsv`): at recorded depth the blend at share 0.25 beats the model alone on four of five with both truths, and loses on H3K36me3 with both.
- Two chromosomes. The gain of the plain blend at share 0.25 is +0.054 (0.011) on chromosome 8 and +0.046 (0.010) on chromosome 21, at the cap (`tables/check_by_chrom.tsv`).
- No leak. The built tables hold 0 training rows of the four cell types (`zs0_check.tsv`); the training data set opened in training mode holds 0 readable rows, 0 training tracks, 0 average members and 0 sampled cells of them in 20,000 draws (`verify_zs0.json`); the run record names the new tables folder and its hash `9ad44c2e...`, which I recomputed from the folder on Fir with the code's own rule. The configuration differs from the scored run in the average file only.
- All 27 job names completed; no log holds a traceback.

## 3. Breakdown by mark group, cell type and run type

At the run-type tag cap, r difference against the model alone (SE). Source: `tables/z_by_group.tsv`.

| group | n | model alone, mean r | plain blend 0.25 | mean-matched blend 0.25 |
|---|---|---|---|---|
| sharp active marks | 25 | 0.612 | +0.062 (0.014) | +0.062 (0.014) |
| broad active marks | 11 | 0.505 | +0.031 (0.023) | +0.032 (0.024) |
| repressive marks | 5 | 0.301 | +0.052 (0.029) | +0.044 (0.028) |
| accessibility (DNase-seq) | 1 | 0.422 | +0.055 | +0.055 |
| NCI-H929 | 6 | 0.454 | +0.139 (0.046) | +0.143 (0.046) |
| trophoblast cell | 17 | 0.533 | +0.059 (0.011) | +0.058 (0.010) |
| DND-41 | 9 | 0.638 | +0.024 (0.012) | +0.021 (0.011) |
| K562 | 10 | 0.527 | +0.016 (0.017) | +0.013 (0.017) |
| single-end libraries | 37 | 0.560 | +0.039 (0.008) | +0.037 (0.008) |
| paired-end or mixed libraries | 5 | 0.416 | +0.154 (0.054) | +0.158 (0.053) |
| deeper than the cap | 33 | 0.549 | +0.062 (0.012) | +0.061 (0.012) |

The gain passes 2 SE for sharp active marks, NCI-H929, trophoblast cell, DND-41 (just), single-end libraries and paired-end libraries. It is a tie for broad active marks, repressive marks and K562. The model alone is weakest on the paired-end libraries (0.416), and the ridge repairs most of that. The squared-error gain is clear in trophoblast cell only (-0.076, SE 0.028, plain; -0.089, SE 0.029, mean-matched).

## 4. Proposal

No change to the frozen recipe is proposed from this lead. Three facts for the registration decision, which is the PI's:

1. The neighbor-cell blend transfers to cell types the model never saw: +0.04 to +0.05 in r, on about 9 of 10 libraries, at both depths and on both chromosomes.
2. The mean-matched blend does not add to that on unseen cell types. It ties the plain blend in r and in squared error, and it lowers the height error. The sibling lead's genome-wide validation gain (0.2415 against 0.2546, no paired difference at 2 SE there either) is therefore not confirmed and not contradicted here. The measures are different: the sibling's board uses the frozen scorer, and this lead uses r, best slope and squared error over variance.
3. For a squared-error measure the shape-only blend at share 0.25 is the only blend variant whose gain passes 2 SE at both depths (-0.047, SE 0.013 at the cap). It gives up one third of the r gain.

## 5. Next steps, ranked

1. Two more seeds of the same left-out run (about 88 CPU-h each with scoring). This turns the direction of the zero-shot cost and of the blend gain into a measured gain.
2. Score the 44 libraries with the frozen scorer on the stored cores (about 2 CPU-h). This puts the mean-matched blend on the sibling's board measure for unseen cell types.
3. A second left-out set that holds more paired-end libraries (one training run, about 90 CPU-h). Five paired-end targets from one cell type cannot separate a run-type effect from a cell-type effect.
4. Genome-wide cores for the 44 libraries (about 60 CPU-h), so the mean-match factor and the scores use 23 chromosomes.

## 6. What could not be determined

- The zero-shot cost: nine libraries and one seed give SE 0.018 on a difference of -0.014.
- Whether the paired-end result is a run-type effect: all paired-end and mixed libraries are in NCI-H929.
- Seed noise for every number: one seed.
- The three-seed full model was not used for the cost; seed 0 only had comparable cores.
- The library-fold model's core of H3K4me1 in NCI-H929 was stored for a request that differs from the recorded processing, so its height is wrong (best slope 0.20, squared error over variance 5.6). The squared-error columns of the cost table are dominated by this one library; I report r for the cost.
- The H3K4me3 training library of KMS-11 has a near-empty count track on chromosome 8. KMS-11 is not left out. The ridges for H3K4me3 targets read it as a neighbor and were not refitted without it. No library of the four left-out cell types has this fault.
- The class-average control used by the rendering includes libraries of the other left-out cell types.
- The mean-match factor and all scores use chromosomes 8 and 21 only. The count-built truth at the cap is a scaled track, not a real subsample.
- The eight measures of the frozen scorer were not computed.

Compute: 139.94 CPU-h reserved in `JOBS.tsv` (cap 140, plus 15 granted for the second round, of which 2.7 were reserved); 105.9 CPU-h used by the scheduler's count.

**TL;DR:** With NCI-H929, trophoblast cell, DND-41 and K562 fully left out of training, the model alone reaches r 0.543 on 42 of their libraries at the run-type tag cap, and the blend with the neighbor-cell ridge at model share 0.25 adds +0.052 (SE 0.011), on 36 of 42 libraries, on both chromosomes and with both truths. The mean-matched blend ties the plain blend in r and squared error on unseen cell types and on the five paired-end targets; it only lowers the height error (-0.098 log units, SE 0.045). The cost of never seeing a cell type (-0.014 in r, SE 0.018, nine libraries) and the paired-end against single-end height difference (-0.007 log units, SE 0.079, limit 0.223) are both inside the noise. Everything is one seed and two chromosomes, so the next step with the most value is two more seeds of the same run.
