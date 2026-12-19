---
title: paired-end fold model, a measurement of the blend on paired-end and mixed targets
status: registered before scoring; no score exists yet
date: 2026-12-19
---

# Is the mean-matched blend safe on paired-end targets? A fold model that leaves out paired-end training libraries

Status on 2026-12-19: sections 0 and 1 were written and committed before any job of this lead was submitted. Sections 2 to 7 are empty until the scores exist.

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

Not yet available.

## 3. Tables

Not yet available.

## 4. ATAC-seq

Not yet available.

## 5. Checks, failures, compute

Not yet available. Reserved before the first submit: 120.25 CPU-h of the cap of 140 (`JOBS.tsv`).

## 6. Not determined

Not yet available.
