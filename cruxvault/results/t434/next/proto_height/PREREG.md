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
