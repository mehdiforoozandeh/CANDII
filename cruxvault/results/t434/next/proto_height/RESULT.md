# Height faults of the final models: causes, tested fixes, and the change for the next training

Date: 2026-12-22. Branch `exp/t434-proto-height`. All numbers come from `tables.md`, which
`analyze.py` writes from the rows in `rows/`. Every job is in `JOBS.tsv`. The proxy, the noise
floor and the pass rule were written in `PREREG.md` before any arm score was read.

Terms. The **core** is the model's output before rendering, that is, the predicted read density
relative to a uniform library (1 = background). A **hidden-library prediction** is the core of a
training experiment that is hidden from the model's inputs. The **standard request** is the set of
covariates that the recipe gives to the model for a target: depth, run type, read length and
deduplication are the target's own; the other 7 covariates (mapping-quality threshold, pipeline,
pipeline version, laboratory, platform, antibody, donor) are those of the typical training
experiment of the assay class. **Model / data at the model's top 1%** is the mean predicted count
over the mean measured count in the bins that the model ranks in its top 1% (1 = calibrated).

## 1. The two faults were reproduced, and they are two cases of one general fault

Reproduction (three final models, mean of the three, model alone):

| fault | experiments | top-1% signal ratio (model / official track) | reported |
|---|---|---|---|
| 1 | ATAC-seq of C02, C35, C20, C45 | 0.06, 0.19, 0.34, 0.54 | 0.06 to 0.54 |
| 2 | paired-end histone of C31: H3K4me2, H3K4me1, H2AFZ, H3K36me3 | 1.13, 1.37, 1.76, 2.36; the seed-0 model gives 1.02, 1.90, 2.01, 3.32 | 1.1 to 2.4, worst in seed 0 |

Widened to 67 hidden training libraries and 45 validation experiments (chr1 + chr8 + chr21, whole
chromosomes; `tables.md` section 2):

| group | role | n | whole-track count ratio, median | top-1% count ratio, median [min, max] | model / data at the model's top 1%, median [min, max] |
|---|---|---|---|---|---|
| ATAC-seq, paired-end | train | 4 | 0.98 | 0.52 [0.26, 0.86] | 0.59 [0.29, 1.01] |
| DNase-seq, paired-end | train | 10 | 0.98 | 1.50 [0.57, 3.88] | 1.90 [0.67, 6.21] |
| DNase-seq, paired-end | val | 2 | 0.95 | 1.81 [0.74, 2.88] | 2.22 [0.89, 3.55] |
| DNase-seq, single-end | train | 10 | 0.92 | 0.46 [0.31, 1.08] | 0.82 [0.43, 1.62] |
| DNase-seq, single-end | val | 1 | 1.02 | 0.82 | 1.00 |
| histone, paired-end | train | 4 | 1.02 | 1.31 [1.13, 1.49] | 1.91 [1.64, 2.07] |
| broad histone, single-end | train | 6 | 1.09 | 1.02 [0.38, 2.17] | 1.67 [0.49, 3.13] |
| broad histone, single-end | val | 19 | 0.96 | 0.59 [0.23, 1.51] | 0.88 [0.29, 2.33] |
| narrow histone, single-end | train | 8 | 1.00 | 0.63 [0.24, 1.45] | 0.76 [0.31, 2.36] |
| narrow histone, single-end | val | 22 | 0.98 | 0.77 [0.35, 2.07] | 1.01 [0.39, 2.98] |

Three statements follow.

1. The whole-track level is correct everywhere (0.92 to 1.09). Depth is not the fault.
2. The peak height of one experiment is wrong by a large factor in both directions in every group.
   The ATAC-seq experiments are at the low end and the paired-end histone experiments of C31 are at
   the high end of one wide distribution. They are the 4 ATAC-seq experiments (all of the ATAC-seq
   data: 4 training experiments, no validation experiment, one laboratory) and 4 of the 5
   paired-end histone training experiments.
3. In signal space the median validation experiment is too low at the top (top-1% signal ratio:
   geometric mean 0.46 on the 15 guard experiments). The rendering is convex, so it enlarges every
   count-space error.

## 2. Causes

### Refuted by measurement

| candidate cause | measurement | result |
|---|---|---|
| paired-end fragments are counted in different units | count total x 25 / (recorded reads x extension length), 395 count tables (`tablestat.tsv`) | median 1.00, range 0.90 to 1.00, in every assay class and run type. Refuted. |
| the depth covariate has the wrong scale for a run type | request depth / 4, / 2, x 2 on the final models, 12 libraries, 3 seeds, chr21 | the top-1% core changed by 0.93 to 1.10. Refuted. |
| the run-type flag | flag inverted in the request | paired-end histone 0.79 to 0.98; ATAC-seq 0.86 to 0.95; single-end histone 0.98 to 1.17. Too small, and seed dependent. |
| the tag cap at 60 M | signal rendered with and without the cap | without the cap the paired-end histone ratio is larger (2.74, 3.99, 1.80, 1.87 against 1.76, 2.36, 1.37, 1.13). The cap hides a part of fault 2; it does not cause it. |
| head saturation | largest predicted core | 44 to 57 on every ATAC-seq library and seed (measured 1,800 to 5,583), but the top-1% mean of the core is 5.3 to 6.9, far below that limit. The mean link has no clip. Not the cause of the top-1% error. |

### Cause of fault 2: the request, and memorised experiments

When all 7 class-typical covariates of the request were replaced by the library's own record, the
top-1% core of the 4 paired-end histone libraries fell to 0.56, 0.61 and 0.69 of its value (three
final models), and model / data at the model's top 1% fell from 2.54, 2.23, 2.10 to 1.36, 1.31,
1.42. The same change brought the 4 single-end comparison libraries from 1.23, 1.35, 1.07 to 0.97,
0.87, 0.89, and the paired-end DNase-seq training libraries from a median of 1.94 to 1.08 (seed 0).

No single covariate does this. With one own covariate at a time (seed 0) the top-1% core changed by
1.00 (mapping quality, pipeline, pipeline version), 1.16 (laboratory), 0.96 (platform), 1.02
(antibody) and 0.92 (donor). All seven together gave 0.56. The model therefore recognises a
training experiment from the combination of its covariates and has stored that experiment's own
contrast. The standard request removes the combination, and the model returns a typical contrast.
The 4 libraries of C31 have a low measured contrast (top-1% mean of the measured core 5.4 to 8.8
for three of them, at 80 to 106 M reads), so a typical contrast is too tall for them.

Seed noise is the second part. Across the 4 baseline pilot models the paired-end top-1% signal
ratio was 0.87, 1.23, 1.17 and 1.47. "Worst in seed 0" is this noise: in the pilot, seed 0 is the
lowest.

The own-covariates request does not help on experiments that the model has not seen. On the 15
guard validation experiments (preregistered in Addendum 1) the mean log mse ratio own / standard
was -0.020 with a 95% interval of [-0.134, +0.094], and the top-1% signal ratio stayed at 0.45
against 0.46. Verdict: unclear. The memory of a training experiment does not transfer.

### Cause of fault 1: one common ATAC-seq contrast, and a compressed output range

The model predicts almost the same ATAC-seq contrast for the four cell types (top-1% mean of the
core 5.3, 6.2, 6.4, 6.9) while the measured values are 20.4, 7.3, 11.8, 13.9. Only the weakest
experiment (C45) is calibrated. The position agreement is also low (Pearson correlation of the
counts 0.25 to 0.64). The four experiments share the laboratory and the processing, so the
covariates cannot tell them apart: the own-covariates request changed their top-1% core by only
1.04 to 1.09.

The low common value is one case of a general compression (`tables.md` section 3b). In the units of
the network's output, the model's top-1% mean is close to 3 for every experiment (medians of 2.7 to
3.7 over the fifths), while the value needed to reach the measured height ranges from 0.7 to 18.6.
Experiments that need more than about 4 are too low, and experiments that need less are too tall.
ATAC-seq needs a median of 7.6, the largest of all assays with more than one training experiment,
because its fixed Pearson size is large (0.33 to 0.59 over the seeds, against 0.10 for DNase-seq and
medians of 0.10 to 0.33 for the histone tracks with more than one training experiment). The correlation of log(needed) with log(model / data at the model's top 1%)
was -0.83 (n = 285 rows of one experiment and one final model). A part of that correlation is
forced, because the needed value holds the measured height.

Status of this cause: the compression is measured; its origin is not found. The direct test of
the Pearson-size explanation failed: with the size of every track set to 0.1, the ATAC-seq top-1%
count ratio was 0.50 against 0.45 for the baseline pilot of the same seed and 0.50 for the baseline
mean (inside the floor). The loss explanation ("the NB likelihood underweights tall bins") is half
supported: the Poisson mean raised ATAC-seq to 0.60, but it raised every other group too, and the
4 x tempered form did nothing. Two candidates were not tested: (1) the ATAC-seq average track that
the model gets as an input is the mean of only 3 other experiments, and (2) 4 experiments of one
laboratory cannot teach the model how contrast varies.

### The general statement

The contrast of one experiment (its signal-to-noise level) is not predictable from the standard
request. The model returns a typical contrast with a compressed range. Experiments above the
typical contrast come out too low (ATAC-seq, most single-end validation tracks), and experiments
below it come out too tall (the paired-end histone libraries of C31, paired-end DNase-seq).

On experiments that the model has not seen, the count-space heights are correct on average and
scattered. On the 15 guard validation experiments the 4 baseline pilots gave a geometric mean of
model / data at the model's top 1% of 0.78 to 1.10, with an error factor per experiment of 1.44 to
1.56 (geometric mean of exp|log ratio|). In signal space the same models gave a top-1% ratio of
0.38 to 0.57 and an error factor of 2.16 to 2.91. The count mean is near calibration while the signal is at about half. The deficit at the top in signal
space therefore arises after the count mean, in the rendering, and the rest is the scatter between
experiments and between seeds. No tested arm lowered the count-space error factor (1.40 to 1.64).

## 3. Fixes and verdicts

Proxy: the pilot training of the final recipe (80,000 windows), seed 0, scored on 12 fault
libraries (4 ATAC-seq, 4 paired-end histone, 4 single-end comparison) by hidden-library prediction,
and on the 15 guard validation experiments. Baseline: the 4 finished baseline pilots. Floor: 2 x SD
of the 4 baseline seeds on the log scale. All numbers in this section are proxy numbers.

| arm (what changes in training) | source | ATAC-seq top-1% count ratio (baseline 0.50, floor 0.155) | fault 1 | paired-end histone top-1% signal ratio (baseline 1.17, floor 0.43) | paired-end model / data at the model's top 1% (baseline 1.65, floor 0.30) | fault 2 | guard (floor 0.034) | verdict |
|---|---|---|---|---|---|---|---|---|
| Poisson likelihood for the mean, NB size on the detached mean (`ph_pois.json`) | this work | 0.60 | pass | 1.98 | 2.01 | worse | +0.004 (12 experiments; 3 validation cores timed out) | does not work: it repairs fault 1 a little and makes fault 2 worse |
| mean trained at 4 x the NB size (`ph_temper4.json`) | this work | 0.45 | inside the floor | 1.20 | 1.72 | inside the floor | -0.037 | does not work |
| Pearson size of every track limited to 0.1 (`ph_rcap.json`) | this work | 0.50 | inside the floor | 1.23 | 1.68 | inside the floor | -0.030 | does not work |
| weight on tall bins (`loss_peak_weight`, power 1, limit 10) | training prototype | 0.54 | inside the floor | 1.85 | 2.07 | worse | +0.060, above the floor | does not work |
| log mean link and depth hidden on the output side | training prototype | 0.62 | pass | 2.13 | 2.20 | worse | +0.270, above the floor (14 experiments) | does not work |
| multi-scale loss | training prototype | 0.49 | inside the floor | 1.26 | 1.68 | inside the floor | -0.027 | does not work on the heights |
| input-side change of the training prototype (`pt_a_in`) | training prototype | 0.44 | inside the floor | 0.87 | 1.38 | inside the floor | -0.007 | does not work on the heights |
| pyramid input (`pt_a_pyr`) | training prototype | 0.43 | worse | 1.21 | 1.62 | inside the floor | +0.033 | does not work |
| likelihood per read | likelihood prototype | 0.50 | inside the floor | 0.97 | 1.40 | inside the floor | +0.011 (chr21 only, floor 0.036) | does not work on the heights |
| NB size from assay plus bin | likelihood prototype | 0.41 | worse | 1.20 | 1.60 | inside the floor | -0.030 (chr21 only) | does not work on the heights |
| own-covariates request (no training) | this work, final models | not applicable: ATAC-seq core changed by 1.04 to 1.09 | no effect | in sample: model / data 2.1 to 2.5 fell to 1.3 to 1.4 | | in sample only | validation: -0.020 [-0.134, +0.094] | unclear: no gain on experiments the model has not seen |

Reading of the table.

1. Three arms raise tall bins (Poisson mean, weight on tall bins, log link). Each raises every
   group together: ATAC-seq rises by 0.04 to 0.12, the paired-end histone ratio rises to 1.85 to
   2.13, and the single-end comparison libraries rise from 1.13 to 1.21 to 1.48 (model / data at
   the model's top 1%). Fault 1 and fault 2 are opposite ends of one distribution, so one global
   change of the contrast cannot repair both.
2. The milder form of the same idea (mean trained at 4 x the size) changed nothing: ATAC-seq 0.45
   against 0.45 for the baseline pilot of the same seed.
3. No arm passed both faults and the guard. No arm had a second seed, so by the preregistered rule
   no arm is recommended.
4. The baseline seeds differ by as much as the arms do on fault 2 (0.87 to 1.47). An average of
   several seeds is the only tested thing that lowers that part: the 4-seed mean gives 1.18.

Not scored: the arms of the training prototype and the likelihood prototype that had not finished
by 11:00 Fir time (feature-wise modulation at every layer, average pooling, shared NB size). The
commands are the `t434_ph_tc_*`, `t434_ph_cs_arm_*` and `t434_ph_gd_*` rows of `JOBS.tsv`.

## 4. The change to apply to the next full training

No change to the training recipe is recommended for the heights. No arm passed both faults and the
guard, and no arm has a second seed. In detail:

1. Keep the loss, the mean link and the Pearson statistics of the final recipe. The config keys
   `loss: poisson_mean_detached_size`, `loss_mean_size_scale`, `pearson_size_cap` and the sibling
   keys `loss_peak_weight` and `mean_link: log` stay out of the next full training.
2. Keep the mean of several seeds. The seed spread of the paired-end heights (0.87 to 1.47 on the
   pilot) is as large as any arm effect.
3. Keep the standard request. The own-covariates request repairs only experiments that the model
   has memorised.
4. Do not use the 4 paired-end histone libraries of C31 or the 4 ATAC-seq experiments as evidence
   for the heights of new experiments. They are training experiments, and their error under the
   standard request is the distance of each from the typical contrast.

The code of the three new options stays on this branch (`tools/minicandi/losses.py`,
`tools/minicandi/train.py`, three configs under `tools/minicandi/configs/t434/proto_height/`).
The default path is unchanged when the keys are absent.

Items for the PI (none blocks the next training):

- The remaining height error is a property of the task: a blind experiment's contrast is not in
  its request. A covariate that carries contrast (for example the fraction of reads in peaks) would
  need the PI's ruling on whether a blind experiment's recorded quality metrics are fair input.
- The signal-space deficit at the top on validation (0.38 to 0.57 with a calibrated count mean)
  points at the rendering. The `expectation` mode of the count-to-signal conversion is the untested
  candidate; an earlier PI ruling chose the plug-in mode.
- The 51 blind targets are paired-end at a median of 213.5 M reads. The training data hold 5
  paired-end histone experiments (80 to 106 M reads) and no deeper one, so the blind heights are an
  extrapolation that this work could not test.

## 5. Checks

| check | result |
|---|---|
| Reproduction of the reported numbers from the stored rows of the rendering prototype | matched (section 1) |
| Second method, independent script `verify_headline.py` (h5py and numpy only, no shared code, no blacklist filter), from the stored cores and the count table: ATAC-seq of C02, three-model mean, top-1% count ratio | 0.260, whole-track ratio 0.951. `rows/final.tsv` gives 0.26 and 0.95. Pass. |
| Same script: H3K36me3 of C31, chr21, top-1% core at the own-covariates request / standard request, per final model | 0.339, 0.508, 0.442. The rows give 0.339, 0.508, 0.441. Pass. |
| Gradient test of the new loss option (`tests/test_t434_proto_height.py`) | scale 1 equals the NB likelihood; a large scale equals the Poisson mean. 4 tests passed. |
| Default path of `tools/minicandi/losses.py` and `tools/minicandi/train.py` | unchanged when the new keys are absent; `pytest tests -q -k loss`: 182 passed. `tools/golden.py check` was not run (no reference file in this worktree). |

Limits. (1) ATAC-seq and paired-end histone have no validation experiment, so both faults were
measured on hidden training libraries. (2) Every arm has one seed. (3) The arms of the likelihood
prototype stored validation cores for chr21 only; their guard is on chr21 against the baseline on
chr21. (4) The `expectation` rendering mode was not tested; the recipe uses the plug-in mode by an
earlier PI ruling. (5) No blind experiment was read.

## 6. Compute

Measured CPU time of all `t434_ph_*` jobs (sacct, 789 job records): 460.8 CPU-h of the 500 CPU-h
cap. Items: three pilot trainings 115, hidden-library cores of the 4 baseline pilots and the 10 scored
arms 134, hidden-library cores of the final models 95, validation cores of the three own arms 45,
validation cores of the own-covariates test 43, sweeps and statistics 29. No job of this work is running. The budget gate was passed before every submission.

## 7. Decisions (all 2026-12-22)

| # | choice | options | reason |
|---|---|---|---|
| 1 | Diagnose in count space at the recorded depth, and in signal space with and without the tag cap | signal space only | the rendering is convex and capped, so it hides which part of the error is the model's |
| 2 | Merge the pilot tooling branch (`exp/t434-next-single`) into this branch | copy the files; write new tooling | one proxy for all prototypes; no second copy |
| 3 | Widened set: 42 more hidden training libraries (21 DNase-seq, 14 single-end histone, 7 mixed run type) x 3 final models, and all 45 validation experiments | the 8 libraries of the rendering prototype only | the brief asks how general each fault is. 13 DNase-seq training experiments are left out because their cell type has no other training assay |
| 4 | Proxy, floor and pass rule as in `PREREG.md`; guard on the 15-experiment set | 45 experiments for every arm | 3 times cheaper; 45 only for a winner |
| 5 | Covariate sweeps on whole chr21 (never a prefix), 12 libraries | 3 chromosomes | the sweep reads a ratio of two cores of the same model, which needs little data |
| 6 | Overlay kit of links plus the changed files | a full copy (7,082 files) | Fir scratch is near its file-count quota |
| 7 | Own arms: Poisson mean with NB size on the detached mean; mean trained at 4 x the size; Pearson size limited to 0.1 (added after the output-range table was read, before its score) | also oversampling of rare cell types | the first two test "the loss underweights tall bins", the third tests the compressed output range. Oversampling was dropped: ATAC-seq cell types are 4 of the training cell types and are not rarer than many histone marks |
| 8 | Own-covariates request tested as an arm, with its own preregistration (Addendum 1) | report the sweep only | it needs no training and fits nothing on a scored experiment, so the rule against calibration on scored experiments allows it |
| 9 | The second measure of fault 2 (model / data at the model's top 1%) is reported next to the preregistered one and is marked | replace the primary measure | the preregistered measure cannot resolve an arm on the pilot (baseline 1.17, floor 0.43 on the log scale); the pass rule was not changed after the read |
| 10 | Budget: the 500 CPU-h cap is counted on measured CPU time (sacct), the gate on reservations | count reservations against the cap | reservations are sized from the slowest node and are about 3 times the use |
| 11 | No second seed | second seed of the best arm | no arm passed fault 1, fault 2 and the guard on seed 0, and 39 CPU-h of the cap were left, less than one more training with its cores |
| 12 | Sibling arms scored on the height measures: those whose training had finished by 11:00 Fir time (7 arms) | wait for all | the unfinished ones can be scored later with the same commands (`JOBS.tsv` shows the pattern) |
| 13 | The audit reminder of the long-run memory in this worktree was not acted on | spawn the auditor | that memory belongs to a run that closed on 2026-12-12 and does not cover this task |
