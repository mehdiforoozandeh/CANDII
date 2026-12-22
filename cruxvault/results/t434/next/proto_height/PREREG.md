# Height faults: proxy, noise floor and pass rule

Written 2026-12-22, before any score of a training arm was read. Branch `exp/t434-proto-height`.

## Proxy

- Training: the pilot of `next/single` (80,000 windows, whole genome, configuration `sg_base`),
  one seed (seed 0) per arm. A second seed is trained only for the best arm.
- Baseline: the four finished `sg_base` seeds (0 to 3) of `next/single`.
- Fault libraries (in-sample, the library hidden from the inputs): 4 ATAC-seq training
  experiments (C02, C20, C35, C45), 4 paired-end histone training experiments of cell C31
  (H2AFZ, H3K36me3, H3K4me1, H3K4me2), and 4 single-end training experiments of the same four
  assays as comparators (C12M03, C02M18, C02M20, C12M21). File: `fir:/scratch/mforooz/t434/proto/height/libs12.tsv`.
- Guard libraries: the 15 validation experiments of `next/single` (`targets15.tsv`), chr1, chr8
  and chr21 whole (no prefix).

## Measures

All ratios are (model) / (measured), on chr1 + chr8 + chr21, blacklist bins deleted.

1. `atac_top1_count`: the geometric mean over the 4 ATAC-seq libraries of (mean of the top 1% of
   the predicted count mean) / (mean of the top 1% of the measured counts), at the recorded depth.
   This is the primary measure of fault 1. `atac_top1_signal` is the same ratio after rendering
   (model alone, run-type tag cap) against the official signal track; it is the secondary measure.
2. `pe_top1_signal`: the geometric mean over the 4 paired-end histone libraries of the top-1%
   ratio of the rendered track against the official signal track. This is the primary measure of
   fault 2. `pe_top1_count` and the whole-track ratio `pe_mean_signal` are secondary.
3. `se_top1_signal`: the same for the 4 single-end comparators. It shows whether a change moves
   every histone track or only the paired-end ones.
4. Guard: the primary score of `next/single`, i.e. the mean over the 15 validation experiments of
   log(mse of the arm / mse of the baseline), model alone, recipe v2 rendering without the blend.
   The baseline mse of an experiment is the mean over the four baseline seeds.

## Noise floor

For each measure: 2 x the standard deviation over the four baseline seeds (log scale for the
ratios; the guard uses each baseline seed against the mean of the four).

## Pass rule

- "works" for a fault: the arm moves the primary measure of that fault toward 1 by more than the
  floor, and the guard is not above its floor.
- "does not work": the move is inside the floor or away from 1.
- "unclear": the fault measure passes and the guard is above its floor, or one seed passes and
  the second seed does not.
- The arm with the largest pass gets a second seed. A fix is recommended for the next full
  training only when both seeds pass.

## Use of sibling arms

The arms of `proto_train` (peak weight, log link with exact depth, covariates at every level) and
`proto_lik` (per-read weight, structured size) are not retrained. Their seed-0 checkpoints are
scored on the measures above.

## Addendum 1 (2026-12-22, written before any score of this arm was read)

The covariate sweep showed that the hidden-library core of the 4 paired-end histone libraries of
C31 falls to 0.56 to 0.69 of its value when every covariate of the request is the record of the
library itself. The standard request takes 7 covariates (mapping-quality threshold, pipeline,
pipeline version, laboratory, platform, antibody, donor) from the typical training experiment of
the assay class. This gives one more arm. Call it the own-covariates request. It changes the
request only. It needs no training and fits nothing on a scored experiment.

- Test set: the 15 validation experiments of the guard, the three final models and their mean,
  chr1 + chr8 + chr21.
- Measure: per experiment, log(mse with the own-covariates request / mse with the standard
  request), model alone, same rendering. Summary: the mean over the 15 experiments and its 95%
  interval from a paired t-test.
- Pass rule: "works" = the interval is below 0. "Does not work" = the interval is above 0.
  "Unclear" = the interval holds 0.
- Second measure, reported and not used for the verdict: the geometric mean of |log top-1% signal
  ratio|, both requests.
- Limit known before the read: the validation set has no paired-end histone experiment, so this
  test measures the general effect of the request, and the 4 training libraries measure the fault.

The preregistered primary measure of fault 2 (top-1% signal ratio, floor 0.43 on the log scale)
cannot resolve an arm on the pilot proxy: the baseline value is 1.17, i.e. |log| = 0.16, which is
below the floor. The second measure "model / data at the model's top 1%, count space" (baseline
1.65, floor 0.30) is reported next to it and is marked as not preregistered as primary.
