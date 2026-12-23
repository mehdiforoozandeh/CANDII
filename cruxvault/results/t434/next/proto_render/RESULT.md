# Rendering-side prototypes on the final train-only models: result

Written 2026-12-22. Branch `exp/t434-proto-render`. No training was started. No blind experiment
was read. Every number below is in `tables.md` (written by `analyze.py` in this folder from
`rows_val.tsv.gz`, `rows_fold.tsv`, `rows_expo.tsv`, `refs.tsv`).

## 1. Setup in one paragraph

The three final train-only models (`final_mm_nd_trainonly`, seeds 0, 1, 2) predicted the 45
validation experiments on chr1, chr8 and chr21. All bins of the three chromosomes that the scorer
keeps were used (17,632,200 bins before the blacklist; no prefix of chr21 was cut). The current
rendering is recipe v2: recorded processing, run-type tag cap, mixed control, mean-matched blend
with the 5-neighbor ridge at model share 0.25, no ceiling, no shrink. Classes: 23 narrow histone,
19 broad histone, 3 accessibility (all DNase-seq: 1 single-end, 2 paired-end). No validation
experiment is ATAC-seq.

Scores, as in `../single/RESULT.md`: primary = mean over experiments of log(mse / mse of the
reference); d_r = mean difference of Pearson r; matched = mean log((1 - r^2) / (1 - r^2 of the
reference)). Below 0 is better for primary and matched. The noise floor of a comparison is the
larger of (1) 2 x SD over the three seeds of "seed against 3-seed mean" and (2) 2 x SD over the
three seeds of the compared score. A difference inside the floor is a tie.

## 2. Verdicts

| idea | verdict | evidence (3-seed mean, 45 experiments, against recipe v2 unless stated) |
|---|---|---|
| Ceiling on the rendered value, fitted on training tracks | Does nothing on validation. Not needed. | No rendered bin was above the training maximum of its assay in any seed. The ceiling at 3 x the training 99.99th percentile changed 1 experiment by less than 0.0001. |
| Keep the neighbor-cell blend (against the model alone) | Works. Keep it. | Model alone: +0.062 (floor 0.007), d_r -0.041, 14 of 45 better. |
| Plain cross-cell mean in place of the 5-neighbor ridge | Does not work. | +0.240 (floor 0.043), d_r -0.086. |
| Cross-cell mean plus 3 principal directions in place of the ridge | Does not work overall. Unclear for broad histone and accessibility. | 36 experiments: +0.073 (floor 0.013). Broad histone -0.022 (floor 0.018, 7 of 16 better). Accessibility -0.024 (floor 0.016, 3 of 3 better). Narrow histone +0.179. |
| Ridge with no neighbor list in place of the 5-neighbor ridge | Does not work. | +0.028 (floor 0.007); accessibility +0.148. |
| 3-seed mean against a single seed | Works for the model alone. A tie after the blend. | Model alone: a single seed is +0.013 worse (floor 0.010), worst seed +0.089. After the blend: +0.003 (floor 0.007), worst seed +0.042. |
| Height anchor without the shrink | Does not work. | Strength 0.25: +0.028 (floor 0.018). Strength 1: +0.871. |
| Height anchor with the training-fitted shrink | Does not work. | The strength chosen on training (0.25, with shrink) gave +0.015 (floor 0.009), 9 of 45 better. The shrink alone gave +0.039. |
| Per-assay map a + b x model + c x Average | Does not work. | Fitted on left-out training libraries: +0.300 with the blend as x, +0.493 with the model alone as x. Five other fitting rules were all worse or tied (section 6). |

## 3. Question 1: extreme predictions ("towers")

Thresholds per assay, from the 236 official training signal tracks: q = the median over training
tracks of their 99.99th percentile; max = the largest value in any training track.

| source | rendering | experiments with a bin > 3q | bins > 3q | experiments with a bin > 10q | experiments with a bin > max | largest (rendered max) / (training max) |
|---|---|---|---|---|---|---|
| 3-seed mean | recipe v2 | 1 | 44 | 0 | 0 | 0.47 |
| 3-seed mean | model alone | 0 | 0 | 0 | 0 | 0.23 |
| seed 0 | model alone | 0 | 0 | 0 | 0 | 0.28 |
| seed 1 | model alone | 0 | 0 | 0 | 0 | 0.26 |
| seed 2 | model alone | 0 | 0 | 0 | 0 | 0.17 |

The one experiment above 3q is C09M20 (H3K4me1). Its largest rendered value is 86 and its largest
truth value is 123, so it is not a tower. The largest core value in any seed was 247, and no core
bin was above 640. A ceiling at max changed no experiment. A ceiling at 3q changed one experiment
(primary 0.0000).

The rendered tracks are low at the top. The ratio (top-1% mean of the rendering) / (top-1% mean of
the truth) had a median of 0.51 under recipe v2, and it was below 0.67 in 33 of 45 experiments.

**ATAC-seq and paired-end exposure.** No validation experiment is ATAC-seq or paired-end histone,
so 8 training libraries were predicted with the library hidden from the inputs (4 ATAC-seq, 4
paired-end histone of cell C31; a fifth, C38M16, has no other training assay in its cell and
cannot be predicted). The models were fitted on these libraries, so this is an in-sample check.

| library | assay | largest core value (3-seed mean) | largest rendered value | largest truth value | bins > max | (top-1% rendering) / (top-1% truth) | raw R2, 3-seed mean | raw R2, worst seed |
|---|---|---|---|---|---|---|---|---|
| C02M01 | ATAC-seq | 50 | 42 | 5244 | 0 | 0.06 | +0.060 | +0.057 |
| C20M01 | ATAC-seq | 44 | 26 | 5367 | 0 | 0.34 | +0.049 | +0.046 |
| C35M01 | ATAC-seq | 47 | 47 | 5034 | 0 | 0.19 | +0.107 | +0.100 |
| C45M01 | ATAC-seq | 47 | 47 | 4298 | 0 | 0.54 | +0.069 | +0.066 |
| C31M03 | H2AFZ, paired-end | 39 | 59 | 86 | 0 | 1.76 | -0.672 | -1.390 |
| C31M18 | H3K36me3, paired-end | 41 | 49 | 30 | 0 | 2.36 | -2.547 | -6.196 |
| C31M20 | H3K4me1, paired-end | 38 | 70 | 101 | 0 | 1.37 | -0.599 | -1.953 |
| C31M21 | H3K4me2, paired-end | 40 | 116 | 229 | 0 | 1.13 | +0.070 | -0.337 |

Reading: recipe v2 shows no tower on ATAC-seq or on paired-end rows. ATAC-seq renderings are far
too low at the top. Paired-end histone renderings of cell C31 are too tall as a whole track (1.1
to 2.4 x at the top 1%), most in seed 0, and the 3-seed mean reduces it. A ceiling does not repair
a track that is too tall everywhere (3q ceiling on C31M18, seed 0: raw R2 -6.196 to -6.157).

## 4. Question 2: with and without the neighbor-cell blend

Reference: recipe v2 on the same source. Primary below 0 is better than recipe v2.

| entry | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | floor | verdict | d_r | experiments better |
|---|---|---|---|---|---|---|---|---|---|---|
| model alone | all | 45 | +0.071 | +0.076 | +0.072 | +0.062 | 0.007 | worse | -0.0411 | 14 of 45 |
| model alone | narrow histone | 23 | +0.072 | +0.093 | +0.089 | +0.070 | 0.022 | worse | -0.0423 | 6 of 23 |
| model alone | broad histone | 19 | +0.031 | +0.020 | +0.018 | +0.016 | 0.016 | tie | -0.0277 | 7 of 19 |
| model alone | accessibility | 3 | +0.313 | +0.298 | +0.291 | +0.298 | 0.023 | worse | -0.1171 | 1 of 3 |
| blend with the plain cross-cell mean | all | 45 | +0.218 | +0.261 | +0.239 | +0.240 | 0.043 | worse | -0.0863 | 13 of 45 |
| blend with the mean plus 3 principal directions | all | 36 | +0.069 | +0.080 | +0.068 | +0.073 | 0.013 | worse | -0.0329 | 17 of 36 |
| blend with the mean plus 3 principal directions | narrow histone | 17 | +0.176 | +0.184 | +0.174 | +0.179 | 0.014 | worse | -0.0697 | 7 of 17 |
| blend with the mean plus 3 principal directions | broad histone | 16 | -0.026 | -0.011 | -0.027 | -0.022 | 0.018 | better | -0.0024 | 7 of 16 |
| blend with the mean plus 3 principal directions | accessibility | 3 | -0.026 | -0.022 | -0.021 | -0.024 | 0.016 | better | +0.0126 | 3 of 3 |
| blend with the ridge that has no neighbor list | all | 45 | +0.028 | +0.029 | +0.026 | +0.028 | 0.007 | worse | -0.0139 | 17 of 45 |
| blend with the 5-neighbor ridge fitted on the 3 chromosomes | all | 45 | +0.002 | +0.002 | +0.002 | +0.002 | 0.007 | tie | +0.0009 | 25 of 45 |

Three more facts. First, the 5-neighbor ridge alone (model share 0) scored +0.009 against the
blend (d_r -0.0019), so the model adds little to the blend at share 0.25. Second, the neighbor
list is worth 0.025 (ridge without the list against the ridge with it, same 3-chromosome fit).
Third, the "better" of the principal-direction variant on broad histone rests on 7 of 16
experiments, and its d_r is negative, so this row is unclear.

The principal-direction variant was built for this task: the 3 cell-space principal directions of
the assay over its training cells, with the 3 weights fitted on the target cell's own training
assays (chr21). 9 experiments have fewer than 5 training cells for the assay and got no
prediction. The weights were small (r2 of the fit 0.02 to 0.24 in the logs).

## 5. Question 3: single seed, 3-seed mean, and the height step

Each seed against the 3-seed mean of the same rendering:

| rendering | class | seed 0 | seed 1 | seed 2 | mean of seeds | floor | seed spread | worst seed |
|---|---|---|---|---|---|---|---|---|
| model alone | all | +0.007 | +0.016 | +0.016 | +0.013 | 0.010 | 0.108 | +0.089 |
| model alone | narrow histone | -0.002 | +0.032 | +0.022 | +0.017 | 0.036 | 0.144 | +0.131 |
| model alone | broad histone | +0.019 | -0.003 | +0.012 | +0.009 | 0.022 | 0.051 | +0.048 |
| recipe v2 | all | -0.001 | +0.003 | +0.006 | +0.003 | 0.007 | 0.059 | +0.042 |
| recipe v2 | narrow histone | -0.004 | +0.009 | +0.004 | +0.003 | 0.014 | 0.078 | +0.059 |
| recipe v2 | broad histone | +0.004 | -0.007 | +0.009 | +0.002 | 0.016 | 0.030 | +0.024 |

The blend halves the seed spread (0.108 to 0.059) and the worst-seed cost (+0.089 to +0.042).

Height step. The strength was fixed on 45 left-out training libraries (section 7), then
validation was read once. Shrink factors fitted on those libraries for the blended rendering:
accessibility 0.730, broad active 0.491, repressive 0.341, sharp active 0.615. On training, the
best setting was strength 0.25 with the shrink (primary -0.053, SE 0.036), and the best without
the shrink was strength 0 (no step).

Validation, recipe v2 rendering, reference = the 3-seed mean with no height step:

| strength | shrink | chosen on training | seed 0 | seed 1 | seed 2 | 3-seed mean with the step | floor | verdict | seed spread | worst seed | experiments better |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.00 | no | yes (no shrink) | -0.001 | +0.003 | +0.006 | +0.000 | 0.007 | tie | 0.059 | +0.042 | 0 of 45 |
| 0.25 | no | | +0.022 | +0.040 | +0.030 | +0.028 | 0.018 | worse | 0.048 | +0.066 | 25 of 45 |
| 0.50 | no | | +0.149 | +0.181 | +0.159 | +0.161 | 0.033 | worse | 0.045 | +0.198 | 21 of 45 |
| 0.75 | no | | +0.448 | +0.469 | +0.454 | +0.455 | 0.021 | worse | 0.033 | +0.482 | 14 of 45 |
| 1.00 | no | | +0.877 | +0.868 | +0.876 | +0.871 | 0.009 | worse | 0.027 | +0.895 | 12 of 45 |
| 0.00 | yes | | +0.044 | +0.035 | +0.044 | +0.039 | 0.010 | worse | 0.040 | +0.069 | 8 of 45 |
| 0.25 | yes | yes | +0.017 | +0.013 | +0.021 | +0.015 | 0.009 | worse | 0.037 | +0.043 | 9 of 45 |
| 0.50 | yes | | +0.015 | +0.018 | +0.020 | +0.016 | 0.007 | worse | 0.029 | +0.039 | 21 of 45 |
| 0.75 | yes | | +0.082 | +0.090 | +0.088 | +0.085 | 0.008 | worse | 0.022 | +0.103 | 19 of 45 |
| 1.00 | yes | | +0.288 | +0.283 | +0.288 | +0.284 | 0.007 | worse | 0.020 | +0.302 | 18 of 45 |

The height step lowers the seed spread (0.059 to 0.020 at strength 1 with the shrink), and it
raises the mean squared error at every setting. The gain seen on the training libraries (-0.053)
did not carry to validation (+0.015). By class, the only rows below 0 are accessibility (3
experiments): -0.044 at strength 0.25 without the shrink (floor 0.046, tie) and -0.041 at
strength 0.5 with the shrink (floor 0.040). The same table for the model alone is in `tables.md`;
it gives the same verdicts.

## 6. Question 4: per-assay map a + b x model + c x Average

A = the mean of the official training signal tracks of the assay (the target's own track left
out for a training library). Coefficients: the mean over the left-out training libraries of the
per-library least-squares fit, per assay when the assay has 2 or more libraries, otherwise per
mark group. Only the recorded-processing truth exists for validation in the score cache, so the
corrected-processing comparison was not made.

| x | coefficients | class | n | seed 0 | seed 1 | seed 2 | 3-seed mean | floor | verdict | d_r | experiments better |
|---|---|---|---|---|---|---|---|---|---|---|---|
| recipe v2 rendering | per assay | all | 45 | +0.278 | +0.323 | +0.297 | +0.300 | 0.046 | worse | +0.0108 | 22 of 45 |
| recipe v2 rendering | per assay | narrow histone | 23 | +0.353 | +0.439 | +0.402 | +0.397 | 0.086 | worse | +0.0007 | 8 of 23 |
| recipe v2 rendering | per assay | broad histone | 19 | -0.033 | -0.023 | -0.038 | -0.031 | 0.016 | better | +0.0127 | 13 of 19 |
| recipe v2 rendering | per assay | accessibility | 3 | +1.667 | +1.632 | +1.615 | +1.651 | 0.053 | worse | +0.0761 | 1 of 3 |
| recipe v2 rendering | per mark group | all | 45 | +0.209 | +0.249 | +0.228 | +0.228 | 0.040 | worse | +0.0104 | 26 of 45 |
| model alone | per assay | all | 45 | +0.478 | +0.554 | +0.458 | +0.493 | 0.102 | worse | -0.0331 | 16 of 45 |
| the Average alone (a = 0, b = 0, c = 1) | none | all | 45 | | | | +0.731 | | worse | -0.1053 | 7 of 45 |

The map was fitted on a different model than the one it was applied to (section 7), and the
fitted slopes show it: accessibility b = 6.97 on the fold model against 3.32 as the mean
least-squares slope on validation. To separate the idea from this mismatch, the map was also
fitted on the other 44 validation experiments (leave one experiment out, final models). This is a
diagnostic and not a recipe step. It was still worse: +0.189 per assay and +0.149 per mark group
for all 45, with d_r +0.007 and +0.009. One pooled least-squares fit per mark group was also
worse: +0.043 (fold libraries) and +0.054 (other validation experiments) with per-experiment
weights, and +0.429 and +0.216 without weights. The per-experiment height varies more than a
fixed per-assay slope can follow. The map raises r a little (d_r about +0.01) and loses much more
in height. The broad-histone row (-0.031 with fold coefficients) did not hold in the diagnostic
(+0.242 per assay, +0.129 per mark group), so it is unclear.

## 7. The recipe I would register for the blind boards

Recipe v2, unchanged: the arithmetic mean of the three seed cores, run-type tag cap, mean-matched
blend with the 5-neighbor ridge at model share 0.25, no shrink, no ceiling, mixed control. No word
of the entry text in `../../final/BLIND_REGISTRATION.md` section 3 changes. This work adds
evidence for three of its phrases: "arithmetic mean of the three seed cores" (the single seed is
worse before the blend and tied after it), "no shrinkage" and "no per-assay ceiling".

## 8. Limits

1. Three chromosomes, not the genome. The blind boards score the whole genome.
2. Left-out training libraries came from another model: the fold model of the `shrink-train`
   lead (one seed, old tables `eic_v1_3`, 47 libraries left out of training, 45 with a height
   reference). The final models were fitted on every training experiment, so they have no left-out
   training experiment. The strength of the height step and the map coefficients were fitted on
   that model and applied to the final models.
3. The ATAC-seq and paired-end check is in-sample, on 8 libraries, and all 4 paired-end histone
   libraries are of one cell (C31).
4. Accessibility on validation is 3 DNase-seq experiments. Any accessibility verdict is weak.
5. The training maximum of DNase-seq (136,240) comes from one extreme training track, so "bins >
   max" cannot fire for DNase-seq. The 3q and 10q counts are the useful ones there, and they were 0.
6. The ridge of recipe v2 was fitted genome-wide by the board chain. The variants were fitted on
   the 3 chromosomes. The 5-neighbor ridge refitted on the 3 chromosomes tied with it (+0.002), so
   the fit region does not explain the differences.
7. The principal-direction variant is one design of several possible. It covers 36 of 45
   experiments.
8. The leave-one-experiment-out and coefficient diagnostics of section 6 read the validation truth
   a second time. They selected nothing.
9. This folder is not yet converted to the tracked-evidence contract (`runall.sh`,
   `MANIFEST.tsv`).

## 9. Decisions the brief left open

All made on 2026-12-22 by the agent; the PI can reverse any of them.

1. Cores: the board chain had not finished, so the 3 chromosomes were predicted here for every
   target it had not finished; its finished files were read where they existed. Options: wait for
   the board (hours). Reason: speed.
2. Compute cap of 300 CPU-h counted as measured CPU time plus live reservations, as in the pilot.
   Measured total: 125.5 CPU-h (`sacct`, all `t434_pr_*` jobs). The summed time limits in
   `JOBS.tsv` are larger than 300.
3. Left-out training experiments = the 47 fold libraries of the `shrink-train` lead. Option
   rejected: a new fold training (the brief forbids training).
4. Height reference = the mean over the assay's training tracks of (top-1% mean minus mean), on
   chr1 and chr21, leave-one-out for a training library.
5. Tower thresholds q and max as defined in section 3; ceilings tested at max and at 3q.
6. Mean plus 3 principal directions: first judged not cheap, then built once the other jobs were
   queued (0.9 CPU-h).
7. Two extra blends: the ridge with no neighbor list, and the 5-neighbor ridge refitted on the 3
   chromosomes as its control.
8. Shrink factors refitted on the fold libraries by the recipe's rule (mean of max(r, 0) per mark
   group).
9. Map coefficients per assay with 2 or more libraries, otherwise per mark group. Recorded
   processing only.
10. Noise floor of a comparison = the larger of the two floors of section 1.
11. Exposure set: 4 ATAC-seq and 5 paired-end histone training libraries; 1 could not be
    predicted.
12. `tools/t434/budget.py` was not edited. The coordinator reported the PI's new limit of 34,000
    CPU-h (D292, commit c5dc1d23, verified on `origin/exp/t434-final-recipe`). The gate never
    refused a job here, so no change was needed.
13. A session hook asked for an audit of an older, closed run whose record sits in this
    worktree's `.longrun/`. It does not belong to this task and was not run.

## 10. Files

- Code: `tools/t434/proto_render.py`, `slurm/t434/proto_render_job.sh`,
  `slurm/t434/submit_proto_render.sh`, `tests/test_t434_proto_render.py` (9 tests).
- Evidence here: `tables.md`, `numbers.json`, `rows_val.tsv.gz`, `rows_fold.tsv`,
  `rows_expo.tsv`, `refs.tsv`, `libs/`, `JOBS.tsv`.
- Fir, 531 files, 30 GB: `/scratch/mforooz/t434/proto/render/`.

## 11. Follow-up (2026-12-22): from the predicted count to the scored signal

Status: 33 of the 45 validation experiments (16 narrow histone, 14 broad histone, 3 DNase-seq).
A Fir node cancelled 15 tasks; 12 are still queued as job `t434_pr_modes_r1` (12613957) and write
`/scratch/mforooz/t434/proto/render/rows_modes/<track>.tsv`. To refresh: concatenate those files
into `rows_modes.tsv` here and run `python analyze_modes.py`. The rule was written and pushed
before any score was read (`PREREG_MODES.md`, commit 2754b850). All numbers are in
`tables_modes.md`. Nothing was fitted. Variants were rendered for each seed and for the 3-seed
mean, for the model alone and in the blend.

### 11.1 How recipe v2 turns the Negative Binomial into the signal

Read from `tools/t434/recipe.py` (`counts`, `render`) and
`tools/onion_eval/signal_from_counts.py`. (1) Count mean per bin: mu = core x tags x fragment
length / 2.7e9, with tags limited by the run-type tag cap, times the kept share of the
deduplication model for a single-end deduplicated library. (2) Background rate lambda: for
ChIP-seq the MACS2 rule on the "mixed" control (half predicted control, half class-average
training control); for DNase-seq and ATAC-seq max(genome background, 10 kb mean of mu). (3) Signal
= -log10 P(Poisson(lambda) > floor(mu)). This is the `plug_in` mode: the score of the mean. No
other transform follows. The NB size is used only inside the deduplication step. The alternatives
that the renderer holds are the `expectation` mode, the controls "predicted" and "none", the tag
cap on or off, the deduplication step on or off, the "corrected" processing, the per-assay ceiling
(section 3) and the shrink (section 5).

### 11.2 Count space against signal space (3-seed mean, geometric mean over experiments)

| rendering | group | n | count: whole track | count: top 1 % | count: model / data at the model's top 1 % | signal: whole track | signal: top 1 % [min, max] |
|---|---|---|---|---|---|---|---|
| model alone | all | 33 | 0.99 | 0.72 | 0.98 | 0.78 | 0.53 [0.11, 2.77] |
| model alone | narrow histone | 16 | 1.02 | 0.78 | 0.95 | 0.88 | 0.64 |
| model alone | broad histone | 14 | 0.97 | 0.60 | 0.94 | 0.73 | 0.42 |
| model alone | accessibility | 3 | 0.97 | 1.21 | 1.47 | 0.54 | 0.57 |
| blend | all | 33 | 0.98 | 0.69 | 0.91 | 0.76 | 0.50 [0.10, 2.14] |
| blend | narrow histone | 16 | 1.01 | 0.75 | 0.90 | 0.86 | 0.62 |
| blend | broad histone | 14 | 0.96 | 0.59 | 0.89 | 0.74 | 0.41 |
| blend | accessibility | 3 | 0.95 | 0.94 | 1.08 | 0.44 | 0.38 |

The claim of the peak-height study was reproduced. In count space the model is calibrated where
it predicts a peak (0.98) and over the whole track (0.99). In signal space the top 1 % is at 0.53
and the whole track at 0.78. The count-space top 1 % with each side ranked by itself is 0.72: a
calibrated mean has less spread than the noisy data, so this ratio is below 1 for any
least-squares predictor.

### 11.3 Every rendering variant against recipe v2 (blend at model share 0.25, 3-seed mean)

| variant | n | seed 0 | seed 1 | seed 2 | 3-seed mean | floor | verdict | d_r | signal: top 1 % | signal: whole track |
|---|---|---|---|---|---|---|---|---|---|---|
| recipe v2 | 33 | | | | 0 | 0.016 | reference | | 0.50 | 0.76 |
| expectation over the NB | 33 | +0.035 | +0.060 | +0.041 | +0.045 | 0.026 | worse | +0.0053 | 0.65 | 1.23 |
| expectation, Poisson noise only | 33 | | | | +0.018 | 0.016 | worse | +0.0013 | 0.56 | 1.14 |
| no tag cap | 33 | +0.169 | +0.227 | +0.151 | +0.183 | 0.079 | worse | -0.0003 | 0.76 | 0.87 |
| no tag cap, expectation | 33 | | | | +0.375 | 0.016 | worse | +0.0049 | 0.99 | 1.42 |
| predicted control | 30 | +0.013 | +0.014 | +0.012 | +0.012 | 0.016 | tie | -0.0050 | 0.47 | 0.75 |
| no control | 30 | +0.096 | +0.103 | +0.089 | +0.098 | 0.016 | worse | -0.1404 | 0.29 | 0.74 |
| no deduplication step | 33 | +0.003 | +0.009 | -0.001 | +0.004 | 0.016 | tie | +0.0036 | 0.55 | 0.78 |
| corrected processing | 33 | +0.028 | +0.034 | +0.028 | +0.029 | 0.016 | worse | -0.0111 | 0.52 | 0.73 |
| mean of the seeds' signals | 33 | | | | -0.003 | 0.016 | tie | +0.0027 | 0.50 | 0.76 |
| mean of the seeds' expectation signals | 33 | | | | +0.044 | 0.016 | worse | +0.0053 | 0.65 | 1.23 |

No variant beats recipe v2 by the rule. For the model alone the verdicts are the same or worse
(expectation +0.061, no tag cap +0.286; `tables_modes.md` section M2). By class, the expectation
is better only on the 3 DNase-seq experiments in the blend (-0.102, floor 0.029, 3 of 3), and
worse on both histone classes (+0.072 and +0.045). For the model alone it is worse on DNase-seq
too (+0.080). The no-deduplication variant is better on DNase-seq (-0.087, 1 of 3 experiments)
and worse on narrow histone (+0.025). Three experiments do not carry a verdict.

### 11.4 The Jensen gap

The signal of the mean is below the mean of the signal. On the same core, the expectation over
the NB is 1.30 x the score of the mean at the top 1 % and 1.62 x over the whole track (blend, 33
experiments; DNase-seq 1.46 and 1.71). With Poisson noise only the factors are 1.12 and 1.50. The
median NB size of the cores is 5.5 (3.4 to 9.8). Seed disagreement adds nothing: the mean of the
three seeds' signals is 0.996 x the signal of the mean core.

Integrating over the predictive distribution does not close the peak deficit by the rule (top-1 %
signal ratio 0.65, outside 0.8 to 1.25), and it raises the whole track to 1.23 of the measured
signal: the gap is larger in the background than in the peaks, so the expectation mostly lifts
the background. The squared error rises (+0.045). The variant that does bring the top 1 % to the
measured height is "no tag cap, expectation" (0.99), and it is the worst of all (+0.375).

Reading. Two rendering choices hold the peaks down, and both lower the squared error: the tag
cap (top 1 % 0.50 with it, 0.76 without) and the score of the mean (0.50 against 0.65). With a
correlation near 0.5 between prediction and truth, the least-squares height is well below the
measured height, as the height step of section 5 also showed. The low peak height in signal space
is therefore the price of the squared-error score, and no rendering mode removes it for free.

### 11.5 Decisions of the follow-up

1. The expectation was computed with the renderer's own function on values rounded to 0.5 %,
   0.5 % and 1 % log steps. Largest relative error on the checked samples: 0.038 (median 0.009).
2. The blended core keeps the model's NB size, because the ridge has none.
3. `exp_pois` and `nocap_exp` were rendered for the 3-seed mean only, to save compute.
4. The "corrected" processing was scored against the recorded-processing truth, the only truth in
   the cache.
5. Reported at 33 of 45 because the queue slowed before the clusters disconnect.
6. Compute of the follow-up so far: about 20 CPU-h measured (33 tasks of 7 to 12 minutes on 3
   CPUs, plus the probe).

**TL;DR:** None of the rendering-side ideas beat recipe v2 on the 45 validation experiments. The
neighbor-cell blend is worth keeping (the model alone is 0.062 worse), the 5-neighbor ridge beats
the plain mean, the neighbor-free ridge and the principal-direction variant, and the height step
and the per-assay map both raise the error. No tower appeared, so the ceiling does nothing. I
would register recipe v2 unchanged. The next gain has to come from training, and the two leads
this work points at are the low peak height of ATAC-seq and the over-tall paired-end histone
tracks. In the follow-up, no rendering mode beat recipe v2 either: the `expectation` mode raised the
peaks (top 1 % from 0.50 to 0.65 of the measured signal) and the background more, and the squared
error rose by 0.045 (33 of 45 experiments scored so far).

## What I need from you

Nothing needed from you, for now!
