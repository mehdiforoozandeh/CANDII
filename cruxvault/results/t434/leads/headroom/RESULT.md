# Headroom on the broad and repressive histone marks (2026-12-18)

Scope: 43 of the 45 validation experiments, pilot chromosomes chr1, chr8 and chr21, no training.
The two missing experiments are DNase-seq experiments that have no row in the target table.
Every number below comes from `headline.tsv`, `per_assay.tsv`, `per_group.tsv` or
`board_check_by_assay.tsv` in this folder (scripts: `headroom.py`, `analyze.py`, `check_board.py`,
`summary.py`).

## 1. The answer

Read noise does not set the limit on any of the five marks: the noise ceiling (that is, the score
that a noise-free prediction would get) is 0.71 to 0.91 in Pearson correlation at 25 bp and 0.96 to
0.99 at 5 kb, and our model scores 0.27 to 0.72 at 25 bp and 0.54 to 0.88 at 5 kb. Pooling to
domain scale does not close the gap: on H3K9me3, H3K27me3, H3K36me3 and H4K20me1 the model stays
level with the plain average over training cell types at every scale, so it predicts the part that
all cell types share and almost none of the cell-type-specific part. The best of the 10 other board
entries also covers only 8% to 25% of the distance from the plain average to the ceiling on these
marks, so the limit is the predictor (ours and every rival), and a retrain aimed at these marks is
not ruled out by the data.

## 2. Terms and method

- **Noise ceiling.** The store holds two pseudoreplicate halves of the reads of every validation
  experiment (a pseudoreplicate half is a random half of the reads of one experiment). No replicate
  track exists in the challenge data: the validation folder has one signal file per experiment.
  Each half was scaled to the full read count and rendered to the signal track with the frozen
  conversion and the experiment's own control. The ceiling for a correlation is the square root of
  the Spearman-Brown projection 2r/(1+r) of the half-against-half correlation r. The floor for the
  squared error is the mean squared difference of the halves divided by 4.
- **Three bounds.** The ceiling above counts read noise only, and both halves share one control
  track, so it is generous. Two lower bounds stand beside it: (1) the ceiling multiplied by the
  agreement of our processing of all the reads with the organizers' track, and (2) the raw
  half-against-half correlation with no projection.
- **Model** is the three-seed model alone, rendered as on the board. **Blend** is the blend with
  the neighbor-cell ridge regression at model share 0.25. **Plain average** is the per-bin mean of
  the training signal files of the same assay, which is the challenge's Average baseline.
- **Gap share** = (ceiling - our score) / (ceiling - plain average). 0 means at the ceiling. 1 means
  no better than the plain average. Above 1 means worse than the plain average.
- **Spread.** Each mark has 3 validation experiments. The range in brackets is the lowest and
  highest per-experiment value. One model run of 3 seeds was scored; no noise over seeds exists.

## 3. Comparison table (Pearson correlation against the organizers' track)

| mark | scale | ceiling | ceiling with processing | raw half against half | model | blend | plain average | gap (ceiling - model) | gap share, model | gap share, blend |
|---|---|---|---|---|---|---|---|---|---|---|
| H3K9me3 | 25 bp | 0.706 | 0.475 | 0.389 | 0.265 | 0.301 | 0.291 | 0.440 | 1.06 [1.00, 1.11] | 0.98 [0.90, 1.04] |
| H3K9me3 | 1 kb | 0.881 | 0.747 | 0.674 | 0.466 | 0.519 | 0.487 | 0.415 | 1.05 [1.03, 1.09] | 0.92 [0.75, 1.11] |
| H3K9me3 | 5 kb | 0.957 | 0.867 | 0.852 | 0.543 | 0.601 | 0.574 | 0.413 | 1.08 [1.01, 1.12] | 0.93 [0.73, 1.20] |
| H3K27me3 | 25 bp | 0.767 | 0.697 | 0.470 | 0.305 | 0.335 | 0.330 | 0.462 | 1.06 [0.93, 1.12] | 0.99 [0.89, 1.08] |
| H3K27me3 | 1 kb | 0.924 | 0.901 | 0.756 | 0.448 | 0.489 | 0.447 | 0.476 | 1.00 [0.84, 1.13] | 0.91 [0.70, 1.06] |
| H3K27me3 | 5 kb | 0.976 | 0.965 | 0.911 | 0.530 | 0.565 | 0.509 | 0.446 | 0.95 [0.76, 1.12] | 0.88 [0.63, 1.06] |
| H3K36me3 | 25 bp | 0.912 | 0.858 | 0.723 | 0.718 | 0.713 | 0.707 | 0.194 | 0.95 [0.84, 1.03] | 0.97 [0.90, 1.05] |
| H3K36me3 | 1 kb | 0.978 | 0.966 | 0.918 | 0.832 | 0.832 | 0.818 | 0.146 | 0.91 [0.84, 1.02] | 0.92 [0.81, 1.02] |
| H3K36me3 | 5 kb | 0.994 | 0.990 | 0.976 | 0.877 | 0.876 | 0.861 | 0.116 | 0.88 [0.77, 1.02] | 0.88 [0.76, 1.02] |
| H4K20me1 | 25 bp | 0.847 | 0.694 | 0.573 | 0.388 | 0.493 | 0.401 | 0.458 | 1.03 [0.99, 1.06] | 0.79 [0.71, 0.86] |
| H4K20me1 | 1 kb | 0.954 | 0.894 | 0.839 | 0.519 | 0.658 | 0.592 | 0.434 | 1.20 [1.14, 1.28] | 0.82 [0.56, 1.04] |
| H4K20me1 | 5 kb | 0.986 | 0.954 | 0.946 | 0.589 | 0.731 | 0.674 | 0.396 | 1.27 [1.24, 1.35] | 0.82 [0.45, 1.08] |
| H3K4me1 | 25 bp | 0.841 | 0.712 | 0.622 | 0.457 | 0.399 | 0.345 | 0.384 | 0.77 [0.63, 0.89] | 0.89 [0.73, 1.01] |
| H3K4me1 | 1 kb | 0.950 | 0.896 | 0.841 | 0.613 | 0.536 | 0.458 | 0.337 | 0.69 [0.57, 0.80] | 0.84 [0.61, 0.97] |
| H3K4me1 | 5 kb | 0.981 | 0.950 | 0.930 | 0.716 | 0.642 | 0.533 | 0.265 | 0.59 [0.48, 0.72] | 0.76 [0.49, 0.94] |
| sharp active marks (12 experiments) | 25 bp | 0.944 | 0.890 | 0.832 | 0.720 | 0.730 | 0.650 | 0.224 | 0.76 [0.57, 0.96] | 0.73 [0.49, 1.03] |
| sharp active marks | 5 kb | 0.992 | 0.978 | 0.971 | 0.829 | 0.840 | 0.736 | 0.164 | 0.64 [0.44, 0.90] | 0.60 [0.35, 1.28] |
| accessibility (1 experiment) | 25 bp | 0.967 | 0.865 | 0.877 | 0.663 | 0.747 | 0.521 | 0.304 | 0.68 | 0.49 |
| accessibility | 5 kb | 0.991 | 0.930 | 0.966 | 0.853 | 0.865 | 0.516 | 0.138 | 0.29 | 0.27 |

Readings.
- On the four marks H3K9me3, H3K27me3, H3K36me3 and H4K20me1, the model alone is inside the spread
  of the plain average (gap share about 1) at every scale. That is a tie with the plain average.
- The model is below even the most conservative bound, the raw half-against-half correlation, on
  all five marks at every scale. The single near-tie is H3K36me3 at 25 bp (0.718 against 0.723).
- The model's correlation rises with pooling, and the plain average rises by the same amount. The
  absolute gap to the ceiling stays near 0.41 to 0.48 for H3K9me3, H3K27me3 and H4K20me1.
- H3K4me1 is the one mark of the five where the model beats the plain average at every scale. The
  blend lowers it (0.399 against 0.457 at 25 bp).
- The blend helps H4K20me1 clearly (0.493 against 0.388 at 25 bp) and the two repressive marks by
  0.03 to 0.06, which is inside the per-experiment spread.

### Rank correlation and squared error at 25 bp and 5 kb

| mark | scale | rank correlation: ceiling / model / blend / plain average | squared error: floor / model / blend / plain average |
|---|---|---|---|
| H3K9me3 | 25 bp | 0.795 / 0.144 / 0.188 / 0.079 | 0.211 / 0.370 / 0.390 / 0.349 |
| H3K9me3 | 5 kb | 0.923 / 0.469 / 0.583 / 0.524 | 0.012 / 0.088 / 0.112 / 0.067 |
| H3K27me3 | 25 bp | 0.774 / 0.209 / 0.262 / 0.250 | 0.433 / 2.489 / 2.593 / 2.363 |
| H3K27me3 | 5 kb | 0.964 / 0.663 / 0.707 / 0.704 | 0.028 / 1.222 / 1.315 / 1.113 |
| H3K36me3 | 25 bp | 0.766 / 0.268 / 0.291 / 0.294 | 0.470 / 1.267 / 1.444 / 1.075 |
| H3K36me3 | 5 kb | 0.939 / 0.720 / 0.748 / 0.706 | 0.024 / 0.539 / 0.714 / 0.409 |
| H4K20me1 | 25 bp | 0.777 / 0.226 / 0.258 / 0.220 | 0.286 / 0.643 / 0.477 / 0.495 |
| H4K20me1 | 5 kb | 0.962 / 0.547 / 0.665 / 0.659 | 0.015 / 0.223 / 0.153 / 0.128 |
| H3K4me1 | 25 bp | 0.832 / 0.187 / 0.209 / 0.177 | 0.427 / 2.182 / 2.367 / 2.468 |
| H3K4me1 | 5 kb | 0.944 / 0.559 / 0.554 / 0.624 | 0.019 / 0.950 / 1.081 / 1.090 |
| sharp active marks | 25 bp | 0.698 / 0.146 / 0.187 / 0.092 | 0.883 / 4.059 / 4.410 / 11.815 |
| accessibility | 25 bp | 0.690 / 0.497 / 0.472 / 0.433 | 0.406 / 22.87 / 22.98 / 481.3 |

The squared error of the model is above that of the plain average on H3K9me3, H3K27me3, H3K36me3
and H4K20me1 at every scale (gap share 1.07 to 1.84 in `per_assay.tsv`). The H3K27me3 mean is
dominated by one experiment with a large signal variance.

### Share of the organizers' track variance that is read noise

Squared-error floor divided by the variance of the organizers' track (ratio of the means over the
mark's experiments, `per_assay.tsv`): H3K9me3 0.59 at 25 bp and 0.17 at 5 kb; H4K20me1 0.50 and
0.07; H3K36me3 0.25 and 0.02; H3K27me3 0.17 and 0.02; H3K4me1 0.16 and 0.01; sharp active marks
0.13 and 0.02; accessibility 0.01 and 0.01. This is an independent estimate of the same ceiling:
0.59 noise for H3K9me3 gives a ceiling of sqrt(1 - 0.59) = 0.64, against 0.706 from the projection.

### The literature figure of 0.037

The reported rank correlation of 0.037 between two processings of one repressive-mark experiment
does not hold for this data. Our processing of all the reads against the organizers' track gives a
rank correlation at 25 bp of 0.50 for H3K9me3, 0.75 for H3K27me3, 0.71 for H3K36me3, 0.67 for
H4K20me1 and 0.67 for H3K4me1 (Pearson 0.65, 0.90, 0.94, 0.82, 0.85), and 0.82 to 0.96 at 5 kb.

### Where a read-noise-limited prediction would stand among the 11 entries

The frozen scorer accepts only the organizers' track as the reference, so it cannot score half
against half, and a half scored against the organizers' track shares reads with it. The
replacement is approximate: the pilot ceiling against the best of the 10 other entries on the
genome-wide board (`board_check.tsv`). The ceiling is above the best other entry on 43 of 43
experiments for Pearson correlation, 43 of 43 for rank correlation, and the floor is below the best
squared error on 38 of 43. A read-noise-limited prediction would therefore rank first on the
correlation measures on every experiment. On the five marks the best other entry at 25 bp reaches
Pearson 0.39 (H3K9me3), 0.42 (H3K27me3), 0.75 (H3K36me3), 0.44 (H4K20me1) and 0.45 (H3K4me1). Its
gap share is 0.76 to 0.92, so no entry is near the ceiling.

## 4. Verdict per mark

| mark | limit | reason |
|---|---|---|
| H3K9me3 | the model at domain scale; the data in part at 25 bp | 59% of the track variance at 25 bp is read noise, the largest of all marks, and the ceiling is the lowest (0.71). At 5 kb the noise share is 17%, the ceiling is 0.96, and the model is at 0.54, level with the plain average. |
| H3K27me3 | the model | The noise share is 17% at 25 bp and 2% at 5 kb. The model is at 0.31 and 0.53 against ceilings of 0.77 and 0.98, level with the plain average. |
| H3K36me3 | the model, with the smallest room | The plain average already reaches 0.71 at 25 bp and 0.86 at 5 kb, so most of this mark is shared across cell types. The model adds 0.01 to 0.02. The room to the ceiling is 0.19 at 25 bp and 0.12 at 5 kb. |
| H4K20me1 | the model | Half of the 25 bp variance is read noise, yet at 5 kb (noise share 7%) the model is at 0.59, below the plain average at 0.67. The blend recovers this (0.73). |
| H3K4me1 | the model | The noise share is 16% at 25 bp. The model beats the plain average (gap share 0.59 to 0.77) and leaves 0.27 to 0.38 of correlation to the ceiling. The blend is worse than the model alone. |

"The model" here means "not read noise". This measurement cannot separate a weak model from
information that the inputs do not hold. The best rival entry closes at most 25% of the distance
on these marks, which is evidence that the information is hard to obtain for every method.

## 5. Proposal

No change to the frozen recipe. For the model: (1) a retrain aimed at the broad and repressive
marks is justified by the data, and its success measure should be the 1 kb and 5 kb correlation
against the plain average, because the 25 bp correlation of H3K9me3 and H4K20me1 carries 50% to 59%
read noise; (2) the realistic first target is the best rival level, which is 0.10 to 0.13 of
Pearson correlation above the model alone on the two repressive marks and 0.05 on H4K20me1 at
25 bp; (3) the blend share should not be uniform across marks in a later recipe, because the blend
helps H4K20me1 and hurts H3K4me1. Point (3) is a direction from one model run and 3 experiments per
mark.

## 6. Next steps, ranked

1. Add the pooled measures (1 kb and 5 kb correlation, with the plain average beside them) to the
   pilot scoring of every broad-mark retrain. Cost: the code exists in `headroom.py`; about 0.25
   CPU-h per experiment.
2. Test where the cell-type-specific signal of the two repressive marks can come from: score the
   training cell type that is nearest to each validation cell type as a "prediction" at 5 kb. If it
   beats the plain average, the information exists in the training data. Cost: about 5 CPU-h, no
   training.
3. One seed of a retrain with a domain-scale loss term on the five marks, scored on the pilot
   chromosomes beside the unchanged model. Cost: about 110 CPU-h.
4. Per-mark blend share fitted on training cell types only. Cost: about 10 CPU-h.

## 7. Second route and what is not determined

Second route: the genome-wide board files, which come from the frozen scorer
(`board_check_agreement.tsv`). Over the 43 experiments, the pilot values of the model at 25 bp agree
with the genome-wide board values: correlation across experiments 0.998 for Pearson, 0.997 for rank
correlation, 0.998 for the logarithm of the squared error; median absolute difference 0.007 for both
correlations. The headline (model far below the ceiling, level with the plain average) therefore
does not depend on the track rebuild in `headroom.py` or on the choice of chromosomes.

Not determined:
- The ceiling counts read sampling noise only. A ceiling from biological replicates would be lower.
  The challenge data holds no replicate-level track for the validation experiments. Looked in: the
  validation signal folder (one file per experiment) and the extension-count store on Fir (all
  reads, two pseudoreplicate halves, one control per experiment).
- The Spearman-Brown projection is exact for additive noise and approximate for the -log10 p signal.
  The two lower bounds in the table do not depend on it.
- The exact frozen-scorer rank of a half-against-half prediction (see section 3).
- For one H3K4me2 experiment the blend track on the pilot chromosomes disagrees with the board
  (Pearson 0.646 against 0.499, squared error 10.8 against 3.3). The model-alone track of the same
  experiment agrees. The cause is not known. It does not touch the five marks.
- The accessibility row is one experiment. Two DNase-seq validation experiments have no target row.
- The four array tasks ended with state FAILED because a provenance record written after each table
  raised an error. All 43 tables were complete before that line. The provenance records (half scale
  factors, list of averaged training files) do not exist.
- The squared-error floor is in our rendering of the reads. On sharp marks and DNase-seq our
  rendering misses the organizers' scale (our full track has a larger squared error against the
  organizers' track than the model has), so the floor there is indicative only.

Compute: 14.17 CPU-h reserved of 15 (`JOBS.tsv`), 8.40 CPU-h used (`sacct`, 2026-12-18). No job
is running.

Follow-up: the nearest-training-cell-type test (next step 2) is in `NEAREST.md`.

**TL;DR:** Read noise is not the limit on H3K9me3, H3K27me3, H3K36me3, H4K20me1 or H3K4me1. The
ceilings are 0.71 to 0.91 (Pearson, 25 bp) and 0.96 to 0.99 (5 kb); the model is at 0.27 to 0.72 and
0.54 to 0.88, level with the plain average over training cell types on four of the five marks, and
pooling to domain scale does not close the gap. Only H3K9me3 and H4K20me1 at 25 bp are strongly
noise-limited (50% to 59% of the variance). Retrains aimed at these marks can pay in principle, and
they should be judged at 1 kb and 5 kb against the plain average.
