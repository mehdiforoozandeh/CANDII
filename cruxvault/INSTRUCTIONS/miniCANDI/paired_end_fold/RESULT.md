---
title: paired-end fold model, a measurement of the blend on paired-end and mixed targets
status: final
date: 2026-12-19
---

# Is the mean-matched blend safe on paired-end targets? A fold model that leaves out paired-end training libraries

Sections 0 and 1 were written and committed (commit `7b7b81d6`) before any job of this lead was submitted. Sections 2 to 7 were written after scoring. No blind data and no validation data were read. Nothing ran on Nibi. No recipe file, board row or registration was changed.

## Terms

- **Library**: one experiment (one assay in one cell type). **Run type**: single-end, paired-end, or mixed (replicates of both kinds).
- **Left out**: never a loss target, never an input in training, and not summed into the cross-cell average input of the model. This is the status of a validation library.
- **Fold model**: the unchanged small model (the configuration of the scored run, seed 0, 20,000 steps) trained with a stated set of training libraries left out.
- **Core**: the predicted read density of a bin relative to the genome mean.
- **Ridge**: the neighbor-cell ridge regression, a linear model that predicts the target assay from the same cell type's other assays and from other cell types.
- **Plain blend**: expm1(0.25 log1p(model core) + 0.75 log1p(ridge core)), then the model's rendering. **Mean-matched blend**: the ridge core is first multiplied by sum(model core) / sum(ridge core); then the plain blend. Model share 0.25 in both.
- **Run-type tag cap**: rendering at no more than 30 million tags (single-end and mixed ChIP-seq), 60 million (paired-end ChIP-seq) or 50 million (DNase-seq, ATAC-seq).
- **r**: Pearson correlation of the rendered track with the official signal track. **Best slope**: the least-squares factor that fits the rendered track's deviation to the official track; 1 is a correct height. **Height error**: the absolute value of the natural log of the best slope. **Log error**: the natural log of squared error over the variance of the official track, without shrinkage.
- **SE**: the standard error over libraries of a paired per-library difference.

## 0. What was run (design, fixed before scoring)

### 0.1 The 17 libraries, verified from the training manifest

Source: Fir `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv` (training rows, pooled, base view, control experiments excluded). 20 training libraries are not single-end. The existing library fold already leaves out 3 of them (DNase-seq of urinary bladder, H3K4me1 and H3F3A of NCI-H929). The other 17:

| Assay class | Paired-end | Mixed | Total |
|---|---|---|---|
| ATAC-seq | 4 | 0 | 4 |
| DNase-seq | 1 | 1 | 2 |
| Histone ChIP-seq | 5 | 6 | 11 |
| Total | 10 | 7 | 17 |

| Cell type | Assay | Run type | Million tags | In this fold |
|---|---|---|---|---|
| KMS-11 | H2AFZ | mixed | 80.7 | left out, scored |
| KMS-11 | H3K27me3 | mixed | 68.8 | left out, scored |
| KMS-11 | H3K36me3 | mixed | 61.0 | left out, scored |
| KMS-11 | H3K79me2 | mixed | 84.1 | left out, scored |
| KMS-11 | H4K20me1 | mixed | 65.0 | left out, scored |
| KMS-11 | H3K4me3 | paired-end | 15.3 | left out, not scored (defective: reads on chr1 to chr4 only) |
| NCI-H929 | H2AFZ | paired-end | 96.8 | left out, scored |
| NCI-H929 | H3K36me3 | paired-end | 106.0 | left out, scored |
| NCI-H929 | H3K4me2 | paired-end | 100.6 | left out, scored |
| NCI-H929 | H3K9ac | mixed | 68.4 | left out, scored |
| RWPE2 | H3K27ac | paired-end | 103.6 | kept in training (only library of its cell type) |
| heart left ventricle | ATAC-seq | paired-end | 37.0 | left out, scored |
| testis | ATAC-seq | paired-end | 71.9 | left out, scored |
| adrenal gland | ATAC-seq | paired-end | 133.7 | kept in training (see below) |
| omental fat pad | ATAC-seq | paired-end | 106.3 | kept in training (see below) |
| SJCRH30 | DNase-seq | paired-end | 60.8 | kept in training (only library of its cell type) |
| NCI-H460 | DNase-seq | mixed | 58.9 | kept in training (only library of its cell type) |

### 0.2 Two departures from "leave out all 17", and the reason

1. **Three libraries cannot be tested by any fold.** The DNase-seq libraries of SJCRH30 and NCI-H460 and the H3K27ac library of RWPE2 are each the only training library of their cell type. A left-out library is predicted from the other libraries of its cell type; these three have none. They stay in training. So this fold gives no new DNase-seq test.
2. **All 4 ATAC-seq training libraries are paired-end.** With all 4 left out, the model has no ATAC-seq training track and its ATAC-seq output is untrained. So 2 are left out (heart left ventricle, testis) and 2 stay in training (adrenal gland, omental fat pad), by a rule on metadata (`DECISIONS.md` entry 3).

The fold therefore leaves out 12 libraries and scores 11: 9 histone (3 paired-end, 6 mixed, in 2 cell types) and 2 ATAC-seq (paired-end). The defective H3K4me3 library is dropped by the training code in every run.

### 0.3 What each part may read

- The model never fits a left-out library (table copy `tables_pe0`; leak check `pe_verify.py`, the zero-shot lead's check at track level).
- At prediction the model reads all other training libraries of the target's cell type, as it does for a blind target. For the two myeloma cell lines most of those inputs are themselves left-out libraries, so the model never trained on them as targets. This makes the test harder for the model alone than the blind case.
- The ridge of a target reads no row of the target's own track and no row of the defective H3K4me3 library (`pe_ridge_prep.py`). It reads every other training library, as it does for a blind target.
- No validation experiment and no blind experiment enters any fit or any score.

## 1. Decision rule (written before any score)

Measures, per scored library, on chr1, chr8 and chr21 pooled, against the official signal track, without ceiling and without shrinkage: r, height error, log error. Headline depth: the run-type tag cap. The recorded depth is reported beside it.

Statistic: the paired per-library difference of each measure between two forms, with its mean and SE over libraries, split by assay class (histone, DNase-seq, ATAC-seq) and by run type (paired-end, mixed).

1. **Safety of a blend.** A blend (plain or mean-matched, share 0.25) is safe on paired-end targets if, at the run-type tag cap, in every assay class with at least 4 scored libraries, both hold: (a) the mean r difference, blend minus model alone, is not below zero by more than 2 SE; (b) the mean height-error difference, blend minus model alone, is not above zero by more than 2 SE. If either fails in such a class, the blend is not safe there. Histone ChIP-seq is the only class with at least 4 scored libraries (9), so the verdict is the verdict on histone marks.
2. **Run types.** Paired-end and mixed libraries are pooled in the verdict. The two run types are also reported apart. If the sign of a mean difference differs between them and either one is beyond 2 SE, the report says so and the verdict is given for paired-end libraries alone as well.
3. **Mean-matched against plain.** The same two differences, mean-matched minus plain. "Better" needs a difference beyond 2 SE in the good direction on one measure and no difference beyond 2 SE in the bad direction on the other. Inside 2 SE is a tie.
4. **Log error** is reported with every difference. It is not part of the verdict, because without a shrinkage factor it mixes height and shape. A log-error loss beyond 2 SE is stated as a warning.
5. **ATAC-seq** is reported apart: 2 libraries give a direction, not a verdict. The fair baseline is the model alone of the same fold model on the same library at the same depth (a paired comparison). That fold model trained its ATAC-seq output on 2 libraries instead of the recipe's 4, so the model alone is weaker here than in the recipe; the ridge also has 3 fit cell types instead of 4. The ridge alone is the second reference: a blend that ties the ridge alone adds nothing from the model.
6. **Exclusions, fixed now.** A library without a ridge prediction (the ridge code writes a fail record) is reported apart and is out of every blend comparison. The defective library is not scored.
7. **Limits known before scoring.** One seed gives a direction. The 9 histone libraries sit in 2 cell types (KMS-11 and NCI-H929), so they are not 9 independent tests, and the SE over libraries is too small; the means are also given per cell type. The zero-shot lead scored 4 of the 9 (those of NCI-H929) under a model that had never seen the cell type. Mixed libraries are rendered as single-end.
8. **Beside the verdict.** The two clean paired-end proxies of the existing library fold (DNase-seq of urinary bladder, H3K4me1 of NCI-H929) are rescored with the same scorer and listed with the new libraries. They do not enter the verdict (another fold model, another ridge rule).

## 2. Answer

Under the registered rule, both blends are safe on the 9 left-out histone libraries: each raised r over the model alone by more than 2 SE (plain blend +0.042, SE 0.018; mean-matched blend +0.049, SE 0.018), and neither changed the height error beyond 2 SE (-0.037, SE 0.160; +0.012, SE 0.070). The run-type clause of the rule (rule 2) applies, and it changes the picture for the mean-matched blend: on the 3 paired-end histone libraries it made the height error worse than the model alone on all 3 (+0.155, SE 0.006) and worse than the plain blend on all 3 (+0.633, SE 0.075), while on the 6 mixed libraries it tied or helped. So the claim "the mean-matched blend is the form that is safe in height on paired-end targets" is not supported by this fold; the claim "a blend at share 0.25 does not lose correlation on paired-end or mixed targets" is supported.

One seed gives a direction. The 3 paired-end histone libraries are in one cell type and number fewer than the 4 that the rule asks for.

## 3. Tables

All numbers: fold model, seed 0, chr1, chr8 and chr21 pooled, official signal track, no ceiling, no shrinkage. Sources: `tables/summary.tsv`, `tables/verdict.tsv`, `tables/per_library.tsv` (script `pe_analyze.py`, from the score files in `scores/`). In the tables of this folder, "myeloma line A" is KMS-11 and "myeloma line B" is NCI-H929.

### 3.1 The verdict: 9 histone libraries at the run-type tag cap

Paired difference, mean (SE), with the count of libraries better / worse.

| Comparison | r | Height error | Log error (not in the verdict) |
|---|---|---|---|
| Plain blend minus model alone | +0.042 (0.018), 7 / 2 | -0.037 (0.160), 6 / 3 | -0.214 (0.125), 6 / 3 |
| Mean-matched blend minus model alone | +0.049 (0.018), 7 / 2 | +0.012 (0.070), 3 / 6 | +0.016 (0.082), 4 / 5 |
| Mean-matched minus plain blend | +0.006 (0.003), 8 / 1 | +0.049 (0.187), 4 / 5 | +0.230 (0.192), 5 / 4 |

Levels (mean over the 9): r 0.500 for the model alone, 0.543 for the plain blend, 0.549 for the mean-matched blend, 0.529 for the ridge alone. Mean height error 0.75, 0.72, 0.76, 0.75.

Rule 1: both blends pass both conditions. Rule 3: by its letter the mean-matched blend is "better" than the plain blend, because its r is higher beyond 2 SE and the height error is a tie. The r difference is 0.006.

### 3.2 By run type (rule 2) and by cell type, at the run-type tag cap

| Group (n) | Comparison | r | Height error | Log error |
|---|---|---|---|---|
| Paired-end histone (3) | plain minus model | +0.028 (0.045) | -0.478 (0.071) | -0.567 (0.249) |
| Paired-end histone (3) | mean-matched minus model | +0.041 (0.044) | **+0.155 (0.006)** | **+0.267 (0.110)** |
| Paired-end histone (3) | mean-matched minus plain | +0.013 (0.006) | **+0.633 (0.075)** | **+0.834 (0.358)** |
| Mixed histone (6) | plain minus model | +0.049 (0.019) | +0.183 (0.177) | -0.037 (0.079) |
| Mixed histone (6) | mean-matched minus model | +0.052 (0.019) | -0.059 (0.093) | -0.109 (0.066) |
| Mixed histone (6) | mean-matched minus plain | +0.003 (0.001) | -0.243 (0.178) | -0.072 (0.088) |
| KMS-11 (5, all mixed) | mean-matched minus model | +0.043 (0.021) | -0.007 (0.095) | -0.093 (0.079) |
| NCI-H929 (4: 3 paired-end, 1 mixed) | mean-matched minus model | +0.056 (0.034) | +0.036 (0.119) | +0.153 (0.138) |
| NCI-H929 (4) | plain minus model | +0.045 (0.036) | -0.269 (0.215) | -0.427 (0.225) |

Bold: beyond 2 SE in the bad direction. The sign of the height-error difference differs between the two run types for both blends, and on the paired-end side it is beyond 2 SE for both, so rule 2 asks for a verdict on paired-end libraries alone: the plain blend passes (r tie, height better); the mean-matched blend fails the height condition and carries a log-error warning. This paired-end verdict rests on 3 libraries of one cell type.

### 3.3 Why the mean-matched blend fails in height on these 3 libraries

Best slope at the run-type tag cap (1 is a correct height; below 1 the rendering is too tall). Source: `tables/per_library.tsv`, and the core means in the score files.

| Library (run type) | Model core mean | Mean-match scale | Model alone | Plain blend | Mean-matched blend | Ridge alone |
|---|---|---|---|---|---|---|
| NCI-H929 H2AFZ (paired-end) | 1.35 | 1.68 | 0.56 | 1.07 | 0.49 | 1.11 |
| NCI-H929 H3K36me3 (paired-end) | 1.12 | 1.41 | 0.37 | 0.52 | 0.32 | 0.49 |
| NCI-H929 H3K4me2 (paired-end) | 1.75 | 1.95 | 0.32 | 0.57 | 0.27 | 0.66 |
| NCI-H929 H3K9ac (mixed) | 1.40 | 1.86 | 2.29 | 3.27 | 1.66 | 3.38 |
| KMS-11 H2AFZ (mixed) | 1.29 | 1.79 | 1.84 | 3.96 | 1.77 | 4.35 |
| KMS-11 H3K27me3 (mixed) | 0.90 | 1.33 | 0.84 | 1.13 | 0.82 | 1.07 |
| KMS-11 H3K36me3 (mixed) | 1.00 | 1.27 | 0.37 | 0.46 | 0.34 | 0.48 |
| KMS-11 H3K79me2 (mixed) | 0.98 | 1.26 | 1.39 | 2.37 | 1.74 | 2.62 |
| KMS-11 H4K20me1 (mixed) | 1.21 | 0.97 | 0.33 | 0.44 | 0.46 | 0.35 |

- A core has a mean of 1 by definition. On the 3 paired-end libraries the model's core mean was 1.12 to 1.75, and the model alone was 2 to 3 times too tall. The mean match multiplies the ridge by 1.4 to 1.95 to reach the model's mean, so it copies the model's level error. The plain blend keeps the ridge's lower level, which here cancels part of the model's overshoot.
- This is the reverse of the paired-end H3K9ac validation experiment of the blend-fix report, where the model's height was right and the ridge was too low. So the blend-fix report's sentence holds again: no single source of height was right every time.
- The mean-matched blend's best slope is within a factor of 1.4 of the model's in all 9 libraries (it follows the model, by construction). The plain blend's height follows the ridge.
- The model's own height is not stable between fold models. The zero-shot lead scored the same 3 paired-end libraries under a model that never saw the cell type (chr8 and chr21): best slope of the model alone 1.26, 0.59, 0.49 there against 0.56, 0.37, 0.32 here.

### 3.4 Recorded depth (beside the headline)

| Group (n) | Comparison | r | Height error | Log error |
|---|---|---|---|---|
| Histone (9) | plain minus model | +0.039 (0.016) | -0.243 (0.138) | -0.487 (0.146) |
| Histone (9) | mean-matched minus model | +0.047 (0.016) | +0.033 (0.076) | -0.012 (0.136) |
| Histone (9) | mean-matched minus plain | +0.009 (0.003) | +0.276 (0.136) | +0.475 (0.230) |
| Paired-end histone (3) | mean-matched minus model | +0.039 (0.042) | +0.174 (0.014) | +0.408 (0.108) |
| Paired-end histone (3) | mean-matched minus plain | +0.016 (0.005) | +0.690 (0.089) | +1.290 (0.249) |
| Mixed histone (6) | mean-matched minus plain | +0.005 (0.002) | +0.069 (0.132) | +0.068 (0.124) |

At the recorded depth the same verdicts hold, and the mean-matched blend is worse than the plain blend in height (2.0 SE) and in log error (2.1 SE) over all 9. Every form is too tall on most libraries at the recorded depth (mean height error of the model alone 0.99).

### 3.5 Beside the verdict: the two clean paired-end proxies of the existing library fold, same scorer

| Library | Depth | Model alone: r, best slope | Plain blend | Mean-matched blend |
|---|---|---|---|---|
| NCI-H929 H3K4me1 (paired-end) | cap | 0.501, 0.18 | 0.568, 1.37 | 0.584, 0.51 |
| Urinary bladder DNase-seq (paired-end) | cap | 0.621, 2.75 | 0.776, 1.79 | 0.776, 1.77 |

The H3K4me1 library shows the same pattern as section 3.3 (the model is more than 5 times too tall; the plain blend has the smaller height error, 0.31 against 0.67). The DNase-seq library is a tie between the two blends. So over the 4 paired-end histone libraries of NCI-H929 that any fold has tested, the plain blend had the smaller height error on 4 of 4, and the mean-matched blend had the higher r on 4 of 4.

## 4. ATAC-seq (2 libraries, a direction only)

Baseline judged fair: the model alone of the same fold model on the same library (paired). This fold model trained its ATAC-seq output on 2 libraries, not the recipe's 4, so the model alone is weaker here than in the recipe. Second reference: the ridge alone. The two libraries are at 37.0 and 71.9 million tags; the cap of 50 million changes the second only.

| Library | Form | r, 3 chromosomes | r, chr8 and chr21 | Best slope, 3 chromosomes |
|---|---|---|---|---|
| Heart left ventricle | model alone | 0.328 | 0.638 | 2.42 |
| Heart left ventricle | plain blend | 0.382 | 0.684 | 3.00 |
| Heart left ventricle | mean-matched blend | 0.383 | 0.686 | 2.69 |
| Heart left ventricle | ridge alone | 0.397 | 0.683 | 3.10 |
| Testis | model alone | 0.328 | 0.677 | 1.57 |
| Testis | plain blend | 0.438 | 0.715 | 2.46 |
| Testis | mean-matched blend | 0.438 | 0.715 | 2.32 |
| Testis | ridge alone | 0.491 | 0.697 | 2.72 |

- Both blends raised r on both libraries (+0.082, SE 0.028 over the 2). The two blends tie in r (difference 0.001).
- Every form is too low (best slope above 1), and the blends are lower than the model alone: height error +0.33 (plain) and +0.25 (mean-matched) against the model. The mean-matched blend is slightly less low than the plain blend on both libraries (-0.083, SE 0.027).
- Against the ridge alone the blends lose r on the 3 chromosomes (-0.034) and win or tie on chr8 and chr21. With a model trained on 2 ATAC-seq libraries, this fold cannot show that the model adds to the ridge for ATAC-seq.
- chr1 is an anomaly for both libraries and every form: r of the model alone is 0.29 and 0.28 on chr1 against 0.64 to 0.68 on chr8 and chr21 (`tables/by_chrom.tsv`). Histone libraries do not show it (mean r 0.53 on chr1, 0.45 and 0.47 on the others). I did not find the cause.

## 5. What this means for the recipe (a proposal; the PI registers any change)

1. The cross-cell step at model share 0.25 is supported on non-single-end targets for correlation: +0.04 to +0.05 on histone marks (beyond 2 SE), +0.08 on ATAC-seq (2 libraries), and no class or run type with a loss.
2. The choice between the mean-matched blend and the plain blend is not settled for paired-end targets, and this fold moves it against the mean-matched blend. Its r is higher by 0.006 to 0.013. Its height follows the model. When the model's core level is right (the paired-end validation experiment), it wins; when the model's core mean is above 1 (the 4 paired-end libraries of NCI-H929, in two fold models), it is 2 to 3 times too tall and the plain blend is closer.
3. I do not propose a change of form from this result alone. The evidence that the mean-matched blend is the safer form on paired-end targets is now 1 experiment for and 4 libraries of one cell type against, and those 4 come from fold models that fitted few paired-end libraries (this fold: 3 non-single-end histone libraries in training, against 12 in the recipe's model, which is 13 less the defective one). The recipe's own model may have a better paired-end level than this fold model. That is the open question, and it cannot be answered by leaving paired-end libraries out.
4. A check that needs no new training: the core mean of the recipe's three-seed model on its paired-end targets. A core mean far from 1 on a blind target is a warning that the mean match will copy a level error. It reads nothing from the target experiment.

## 6. Checks, failures, compute

**Second-method checks.**
- The scorer against an independent code path: the two old proxies, rescored here from their stored cores, reproduce the blend-fix report's numbers, which came from the frozen scorer's own correlation. Recorded depth, r of model alone / plain blend / mean-matched blend: H3K4me1 0.4996 / 0.5626 / 0.5827 here against 0.500 / 0.563 / 0.583 there; DNase-seq 0.6227 / 0.7760 / 0.7760 against 0.623 / 0.776 / 0.776. Height ratios agree too (3.75, 0.53, 1.49 and 0.25, 0.48, 0.49).
- One new library by hand (`pe_check.py`, `check_C31M21.json`; paired-end H3K4me2 at the cap): the mean-match scale and both blends recomputed from the stored model core and ridge core by the written formula, and r, best slope and error recomputed with numpy on the rendered and official tracks. Scale 1.954636 both ways; r 0.611228 / 0.641980 / 0.666110 both ways; best slope 0.319933 / 0.572175 / 0.270893 both ways.
- Leak check (`verify_pe0.json`, the training code's own dataset class): 0 readable rows of the 12 left-out tracks, 0 of them among the 293 training tracks, 0 among the 293 members of the rebuilt cross-cell average, 0 named in 20,000 sampled training windows; ATAC-seq training tracks 2. Every score file records that its library was not a training track of the model. Each ridge's preparation record (`ridge_prep/<track>/prep.txt` on Fir) shows the target's rows and the 9 rows of the defective library unreadable, and the target dropped from the member lists.
- The run record shows 20,000 steps, 160,000 windows, 993,615 parameters, 0 resumes; the tables hash in the run record belongs to the fold tables.

**What failed or surprised.** No job failed. All 11 ridges were fitted (the ATAC-seq ridges with 3 fit cell types, H4K20me1 with 2). Training took 2 h 40 min, less than half of the earlier runs. The design changed before submission (section 0.2); the PI confirmed it.

**Compute.** Fir only. Reserved 120.75 CPU-h of the cap of 140 (`JOBS.tsv`, 10 job names). Used 48.7 CPU-h by the scheduler's count. No job is running.

## 7. Not determined

- Whether the recipe's own three-seed model has the same level error on paired-end targets as this fold model (section 5, item 3).
- Any DNase-seq target: the 2 other non-single-end DNase-seq libraries cannot be predicted (section 0.2).
- ATAC-seq against the recipe's model: the fold model trained on 2 of 4 ATAC-seq libraries. The cause of the low r on chr1 for both ATAC-seq libraries.
- Seed noise: one seed. Independence: 9 histone libraries in 2 cell types of the same cancer type; 3 paired-end libraries in one cell type.
- A target whose cell type brings a single training library, as two blind cell types do (the challenge's published track list, `tests/fixtures/eic_published_accessions.tsv`).
- Mixed libraries are rendered as single-end at a 30 million tag cap; whether that is the right rendering for them was not tested.
- Squared error at a training-fitted shrinkage factor, and the frozen scorer's eight measures, were not computed. The mean-match scale uses 3 chromosomes, not 23.
- The per-library table of the model head (extension size and removed reads) still lists the left-out libraries, as in both earlier folds.

## 8. Follow-up: does the model's core mean tell which blend form to use? (no training)

Asked after sections 0 to 7. Script `pe_followup.py`; tables `tables/followup_*.tsv`. Parts 8.1 and 8.3 use stored scores only and needed no job.

**Targets.** 99 libraries with a stored model core, a stored ridge core and stored scores of the three forms: (1) 43 validation experiments under the recipe's three-seed model (41 single-end, 1 paired-end, 1 mixed); (2) 45 left-out training libraries of the existing library fold under its seed-0 fold model (43 single-end, 2 paired-end); (3) the 11 libraries of this report (5 paired-end, 6 mixed). 84 are single-end and 15 are not single-end. Only 2 of the 15 were predicted by the recipe's own model. The **model core mean** is the mean of the model core over chr1, chr8 and chr21; a core has mean 1 by definition. The **scale** is the factor of the mean-matched blend, that is, model core mean / ridge core mean.

### 8.1 Core means by run type

| run type | n | model core mean: median (range) | above 1.2 | ridge core mean, median | scale: median (range) |
|---|---|---|---|---|---|
| single-end, validation, three-seed model | 41 | 0.92 (0.78 to 1.16) | 0 | 0.80 | 1.17 (0.73 to 2.38) |
| single-end, existing fold | 43 | 0.94 (0.61 to 1.25) | 1 | 0.80 | 1.18 (0.75 to 2.23) |
| not single-end, all three sets | 15 | 1.14 (0.81 to 1.75) | 7 | 0.80 | 1.33 (0.97 to 1.95) |
| of these: paired-end | 8 | 1.13 (0.81 to 1.75) | 3 | - | - |
| of these: mixed | 7 | 1.21 (0.90 to 1.40) | 4 | - | - |
| of these: histone | 12 | 1.23 (0.90 to 1.75) | 7 | - | - |
| of these: ATAC-seq and DNase-seq | 3 | 0.89 (0.81 to 0.94) | 0 | - | - |

- The model core mean is higher on targets that are not single-end: 7 of 15 are above 1.2, against 1 of 84 single-end targets. The ridge core mean does not move with run type (median 0.80 in every row), so the scale is larger on these targets because the model's level is higher.
- The two validation targets that are not single-end, under the recipe's own three-seed model, are at 1.14 (paired-end H3K9ac) and 1.25 (mixed H3K4me2). They are inside the range of the fold models. This is 2 targets.
- The accessibility targets (2 ATAC-seq, 1 DNase-seq, all paired-end) have a core mean below 1 and a scale of 1.01 to 1.18. The high level is a property of the histone targets.

### 8.2 Does the core mean predict the height of the model alone?

Height of the model alone = its best slope at the run-type tag cap, no shrinkage. A slope below 1 means that the rendering is too tall.

| targets | n | Pearson r of ln(core mean) with ln(best slope) | Spearman | Spearman of abs ln(core mean) with height error |
|---|---|---|---|---|
| single-end | 84 | -0.25 | -0.18 | +0.02 |
| not single-end | 15 | -0.56 | -0.54 | +0.47 |
| all | 99 | -0.34 | -0.26 | +0.09 |

- The direction is as expected: a higher core mean goes with a rendering that is too tall. The relation is weak. On single-end targets the core mean explains about 6% of the variance of the log slope (0.25 squared). On the 15 targets that are not single-end it explains about 31%; with n = 15 the 95% interval of that correlation is about -0.83 to -0.07.
- The core mean does not separate the tall targets from the low ones. Among the 15: of the 7 with a core mean above 1.2, 5 are too tall (slope below 1) and 2 are too low (slopes 1.84 and 2.29). Of the 8 with a core mean of 1.2 or less, 4 are too tall and 4 are too low.

### 8.3 A rule on the core mean, tested

**Rule.** Use the mean-matched blend when the model core mean is between 0.8 and 1.2; else use the plain blend. The rule needs no target data. The band and four other candidates were written before the script ran, and all were scored in one run. The scores of 11 of the 15 targets were known before the rule existed. This is a fit check, not a registered test (`DECISIONS.md` entry 15).

Height error of the rule minus height error of the plain blend, at the run-type tag cap (SE in parentheses; negative is better). The last column is the same difference for "always mean-matched".

| targets | n | mean-matched by the rule | rule minus plain | always mean-matched minus plain |
|---|---|---|---|---|
| not single-end, all three sets | 15 | 8 | -0.016 (0.064) | +0.011 (0.122) |
| of these: paired-end | 8 | 5 | -0.040 (0.108) | +0.181 (0.165) |
| the 11 libraries of this report | 11 | 6 | +0.037 (0.063) | +0.025 (0.152) |
| single-end | 84 | 78 | -0.035 (0.035) | -0.024 (0.037) |
| validation, three-seed model | 43 | 41 | -0.113 (0.056) | -0.105 (0.056) |
| existing fold | 45 | 39 | +0.028 (0.038) | +0.054 (0.044) |
| all | 99 | 86 | -0.032 (0.031) | -0.018 (0.036) |

- **The rule did not work.** On the 15 targets that are not single-end it changed the height error by -0.016 (SE 0.064) against the plain blend. That is no measurable difference. No other band did better beyond 1 SE (`tables/followup_rules.tsv`; best: band 0.8 to 1.3, -0.061, SE 0.084).
- The rule only removed the worst case of "always mean-matched" on paired-end targets (+0.181 became -0.040, n = 8, both within 2 SE of zero).
- r: the mean-matched blend keeps its small gain over the plain blend in every set (+0.004, SE 0.001, n = 99). The rule gives up part of that gain on the targets that it sends to the plain blend.
- Per target, the core mean does not order the outcome. With a core mean of 1.29 and of 1.40 (two mixed libraries) the mean-matched blend was far better in height (-0.80, -0.68). With 1.35, 1.65 and 1.75 (three paired-end libraries) it was far worse (+0.66, +0.36, +0.75). With 1.12 it was worse (+0.49); with 1.14 it was better (-0.64).

**The quantity that decides the form.** The plain blend lowers the rendering: its best slope is 1.24 to 7.75 times the model's slope on the 12 histone targets that are not single-end (median 1.57). The mean-matched blend keeps the model's height: its slope is 0.72 to 2.91 times the model's (median 0.97). So the plain blend is the better form where the model alone is too tall, and the mean-matched blend is the better form where the model alone is too low. This held on 13 of the 15 targets. Whether the model is too tall on a target is known only from the truth of that target, and the core mean predicts it weakly (section 8.2). A rule without target data therefore cannot choose the form per target from the core mean alone.

### 8.4 Blind targets: our own predictions only

Both stored prediction sets exist on the Nibi cluster and were not changed: the mean core of the three seeds of the blind model (102 files, `/scratch/mforooz/t434/cores/base_mm_nd_trainval_blindavg/ens_arithmetic/blind/`) and the ridge prediction of each of the 51 blind targets (`/scratch/mforooz/t434/blind1/cores_late/_ridge/base_mm_nd_trainval/blind/pred/full/counts/`). One read-only job (`blind_means.py`) computes the model core mean, the ridge core mean and the scale per blind target. It opens no truth track, renders nothing and scores nothing.

The job completed (5 min 26 s, 0.18 CPU-h, no error in the log). All 51 targets have both files and all 23 chromosomes. Per-target table: `tables/blind_means.tsv` (genome-wide and chr1, chr8, chr21). Run type comes from the recorded metadata of the blind experiments: **all 51 are paired-end**. The numbers below are on chr1, chr8 and chr21, as in sections 8.1 to 8.3. The genome-wide values differ little (median model core mean 0.83, median scale 1.33) and are in the table.

| assay (all paired-end) | n | model core mean: median (range) | above 1.2 | below 0.8 | ridge core mean: median (range) | ridge below 0.6 | scale: median (range) | validation, same assay: model, ridge, scale (n) |
|---|---|---|---|---|---|---|---|---|
| H3K27ac | 7 | 0.79 (0.74 to 1.18) | 0 | 4 | 0.54 (0.38 to 1.00) | 5 | 1.44 (1.14 to 2.16) | 0.90, 0.88, 1.03 (3) |
| H3K4me3 | 5 | 0.72 (0.70 to 0.95) | 0 | 4 | 0.44 (0.36 to 0.70) | 3 | 1.58 (1.19 to 2.10) | 0.89, 0.66, 1.41 (3) |
| H3K4me1 | 7 | 0.83 (0.58 to 1.24) | 1 | 3 | 0.54 (0.38 to 1.00) | 5 | 1.54 (1.06 to 1.69) | 0.97, 0.76, 1.28 (3) |
| H3K36me3 | 8 | 0.83 (0.78 to 1.10) | 0 | 2 | 0.72 (0.49 to 0.78) | 2 | 1.14 (1.06 to 1.74) | 0.93, 0.66, 1.41 (3) |
| H3K27me3 | 9 | 0.89 (0.85 to 1.01) | 0 | 0 | 0.69 (0.48 to 0.87) | 2 | 1.34 (0.99 to 1.89) | 0.89, 0.73, 1.24 (3) |
| H3K9me3 | 9 | 0.85 (0.70 to 0.99) | 0 | 1 | 0.74 (0.54 to 1.32) | 2 | 1.14 (0.75 to 1.62) | 0.86, 0.66, 1.42 (3) |
| DNase-seq | 3 | 1.10 (0.84 to 1.11) | 0 | 0 | 0.89 (0.86 to 0.98) | 0 | 1.12 (0.94 to 1.30) | 0.94, 0.84, 1.12 (1) |
| ATAC-seq | 3 | 1.01 (0.85 to 1.10) | 0 | 0 | 0.77 (0.77 to 0.88) | 0 | 1.24 (1.10 to 1.31) | none |
| **all blind** | 51 | 0.85 (0.58 to 1.24) | 1 | 14 | 0.69 (0.36 to 1.32) | 19 | 1.31 (0.75 to 2.16) | - |
| all 43 validation experiments | 43 | 0.92 (0.78 to 1.25) | 1 | 1 | 0.80 | 7 | 1.17 (0.73 to 2.38) | - |

- **The high level of the fold models is absent on the blind targets.** 1 of 51 blind targets has a model core mean above 1.2. On the 12 histone fold targets that are not single-end the count was 7. The blind model's level is low instead: 14 of 51 are below 0.8, against 1 of 43 validation experiments. So the level error that made the mean-matched blend fail on my 3 paired-end fold libraries (core means 1.12, 1.35, 1.75) is not seen in the blind predictions. Caveats: the blind model is the three-seed model trained on training and validation libraries, the fold model is one seed with 12 libraries left out, and the core mean predicts height weakly (section 8.2). The low core mean does not show that the blind heights are correct.
- **The ridge level is lower on blind targets than on validation, mainly on the three marks of active promoters and enhancers.** 19 of 51 ridge core means are below 0.6 (37%), against 7 of 43 on validation (16%). The medians are 0.54 (H3K27ac), 0.44 (H3K4me3) and 0.54 (H3K4me1), against 0.88, 0.66 and 0.76 on the 3 validation experiments of each assay. On H3K36me3, H3K27me3, H3K9me3 and the accessibility assays the ridge level is close to validation. The cause was not examined (no blind table or ridge input was opened beyond the prediction files).
- **Consequence for the two forms on blind targets.** The scale is above 1.5 on 16 of 51 blind targets (9 of 43 on validation) and has median 1.5 on the three active marks. The plain blend takes three quarters of its log level from the ridge. On those targets it will therefore lower the rendering below the model alone by more than it did on validation. The mean-matched blend removes exactly this difference. The two forms will differ most on H3K27ac, H3K4me3 and H3K4me1 (19 of the 51 blind targets) and least on H3K36me3, H3K9me3 and DNase-seq (scale median 1.12 to 1.14). Which direction is correct there is not known without the truth.

### 8.5 What this means for the form question

1. The level of the model is higher on histone targets that are not single-end (section 8.1). This is the signal that section 5 asked for, and it is present under the recipe's own model on the 2 validation targets that exist.
2. The core mean is not a usable switch between the two blend forms (section 8.3). The evidence for any per-target rule rests on 15 targets in 5 cell types, under three different models; the 12 histone targets are in 2 cell types, both myeloma cell lines.
3. The choice between the forms on paired-end targets is a choice between two errors. The mean-matched blend keeps the model's height, so it is wrong where the model is too tall (5 of 8 paired-end targets). The plain blend lowers every target by a factor of 1.2 or more, so it is wrong where the model is correct or too low (3 of 8). On the 8 paired-end targets the mean height error was 0.61 for the plain blend and 0.80 for the mean-matched blend (difference +0.181, SE 0.165: not separated).
4. The blind predictions do not show the failure signature of my fold (section 8.4): the blind model's core mean is 0.85 in the median and above 1.2 on 1 of 51 targets. The ridge level on blind targets is low on the three active marks (median 0.44 to 0.54), so there the plain blend lowers the rendering most. On the blind set the two forms are therefore a real choice on about 19 targets and a small one on the rest.

**TL;DR:** The fold model left out 12 non-single-end training libraries and scored 11 (9 histone in two myeloma cell lines, 2 ATAC-seq). Under the registered rule both blends at model share 0.25 are safe on histone targets: r rises by +0.042 (plain) and +0.049 (mean-matched), SE 0.018, with no change of height error beyond 2 SE. Split by run type, the mean-matched blend made heights worse than the model alone and than the plain blend on all 3 paired-end histone libraries, because it copies the model's level and this model's level was 2 to 3 times too tall there; on the 6 mixed libraries it tied or helped. On ATAC-seq both blends raised r by about +0.08 and tied each other. So the correlation gain of the cross-cell step holds on non-single-end targets, and the claim that the mean-matched form is the height-safe form on paired-end targets does not hold in this fold. The open question for the recipe is whether the recipe's own model has the same level error on paired-end targets; its core mean on those targets can be read without new training.

**TL;DR of section 8:** The model's core mean is higher on histone targets that are not single-end in the fold models (7 of 15 above 1.2, against 1 of 84 single-end targets), and the ridge's is not. The core mean predicts the height of the model alone only weakly (r = -0.56 on 15 targets, -0.25 on 84 single-end targets). A rule that picks the mean-matched blend only inside the band 0.8 to 1.2 changed the height error by -0.016 (SE 0.064) against the plain blend on the 15 targets, so it did not work. The form that is better on a target follows whether the model alone is too tall there, which needs the truth. On the 51 blind targets (all paired-end; our own predictions only) the model's core mean is low, not high (median 0.85; 1 above 1.2; 14 below 0.8), so the failure signature of the fold is absent. The ridge level is lower than on validation on H3K27ac, H3K4me3 and H3K4me1 (median 0.44 to 0.54), and there the plain blend will lower the rendering most.
