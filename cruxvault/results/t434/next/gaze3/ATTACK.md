# Attack plan for the third data gaze, written before the confirmation chromosomes were opened

Date: 2026-12-25. At the time of this commit, no statistic was computed on chr10 or chr19. The cache
job copied their arrays, and the model prediction job wrote predictions for them. No script read them
for a summary.

Discovery used chr1 (all fits) and chr8 + chr21 (all tests). Confirmation uses the same fits from chr1
and tests on chr10 + chr19. chr19 is rich in GC and in genes. I expect larger GC effects there.

## Leads that go to confirmation, each with the result that would kill it

**Lead 1. Lab-specific GC bias with opposite sign in the two largest labs.**
Statistic: Pearson correlation between GC content and the part of a track that the average of other
cell types does not explain (track minus affine fit of that average), in 10 kb blocks.
Discovery: Ren lab +0.33 (114 experiments, 9 cell types, all 9 positive). Bernstein lab -0.32
(81 experiments, 17 cell types, 0 positive). Control experiments show the same signs.
The lead fails on confirmation if any of these is false:
(1) Ren mean > +0.15 and at least 75% of experiments positive;
(2) Bernstein mean < -0.15 and at most 25% of experiments positive;
(3) control experiments keep the two signs;
(4) a sequence model fit on other cell types of the same lab transfers with r > +0.10, and from other labs with r < -0.10;
(5) GC content added to the cross-cell average raises R2 at 1 kb by at least 0.04, in at least 85% of experiments.
Artifacts checked on discovery before this file: sequencing depth (lab coefficient 0.63 with depth in
the fit), read length (same lab and other read length still transfers), assay mix (both assay classes
show it in each lab), cell type identity (the two cell types measured by both labs show both signs).
Not checked: the lab and the cell-type set are confounded for all other cell types.

**Lead 2. Sequence adds almost nothing once the other tracks of the same cell are known.**
Discovery: sequence features explain a median 0.48 of track variance at 10 kb, and 0.02 of the
variance of the linear-baseline residual. The pilot model's median error change with DNA removed is
-0.002 (45 validation experiments).
Fails if: median R2 on the linear-baseline residual at 10 kb is above 0.05, or the median R2 on the
track is below 0.35, or the median relative error change with DNA removed is outside -0.05 to +0.05.

**Lead 3. Excess error at CpG islands is a property of the target, not of the model.**
Discovery: at equal predicted signal level, excess squared error in CpG islands is 2.07 times (model)
and 2.02 times (linear baseline) that of bins away from promoters; the paired ratio is 1.02.
Fails if: either level-matched ratio has a 95% interval that includes 1, or the paired model-to-baseline
ratio is outside 0.80 to 1.25.

**Lead 4. Cross-track mixing weights differ by sequence class.**
Discovery: weights fit per class lower the linear-baseline error by 0.8% (CpG island), 1.1%
(TSS distance) and 1.6% (GC class) of total error, 30 of 30 experiments each; random classes of the
same size give 0.0%.
Fails if: fewer than 90% of experiments gain for CpG island and TSS classes, or the random classes
gain more than 0.1%, or the gain inside CpG islands is below 3% of the error there.

**Lead 5. No sequence-tied artifact class is left after the mapping-quality filter and the blacklist.**
Discovery: blocks with low mappability or segmental duplication hold 5.9% of blocks and 1.3% to 1.6%
of each track's top-1% signal blocks.
Fails if: the median share of top-1% blocks outside clean blocks is above the block share outside clean blocks.

## Second wave (appended before its confirmation job was submitted)

**Input-thinning test: not taken to confirmation.** On the discovery chromosomes the lab difference in the GC tilt of the pilot model with
no same-cell inputs was -0.29 +/- 0.32 with DNA and +0.51 +/- 0.31 without DNA (11 and 6 experiments). This is inconclusive. No confirmation job runs.

**Lead 6. Sequence predicts a part of the pilot model's error that its own calibration curve does not, and more than for the linear baseline.**
Statistic: R2 gain on the squared-error-relevant residual when sequence features are added to a flexible function of the predictor's own
prediction (fit on one chromosome, test on another; model windows).
Discovery (fit chr8, test chr21; 35 validation experiments at the time of writing): median gain 0.027 for the pilot model and 0.009 for the
linear baseline; the model's gain is larger in 30 of 35.
Fails on confirmation (fit chr10, test chr19) if: the model's gain is larger than the baseline's in fewer than 70% of experiments,
or the model's median gain is below 0.01.

## Third wave (appended before its confirmation job was submitted)

**Lead 7. The input-thinning test, reopened.** The decision above ("not taken to confirmation") used a partial discovery run of 17 experiments
from the two labs. The complete discovery run (45 validation experiments; 23 Ren, 12 Bernstein) gave a clear result, so the decision is reversed here,
in the open. No statistic of this test was computed on chr10 or chr19 before this text was committed.
Discovery (chr8 + chr21), pilot model with no same-cell inputs, GC tilt = log(observed counts / predicted counts) in high-GC bins minus low-GC bins:
with DNA, Ren minus Bernstein = -0.19 +/- 0.19; with DNA replaced by N, Ren +0.58 +/- 0.14, Bernstein -0.40 +/- 0.15, difference +0.98 +/- 0.21.
With no same-cell inputs, removing DNA raises the error by a median of 4.4% (worse in 31 of 45).
Reading: when the cell's own tracks are absent, the pilot model uses its DNA input to remove the lab-specific GC response of lead 1.
Fails on confirmation (chr10 + chr19) if any of these is false:
(1) without DNA, Ren minus Bernstein is above +0.4 and its 95% interval excludes 0;
(2) with DNA, the 95% interval of Ren minus Bernstein includes 0, or the difference is below half of the value without DNA;
(3) removing DNA raises the error in at least 60% of the 45 experiments.

## Correction for the number of looks

`leads.tsv` lists every look. A lead counts as confirmed only if all of its stated conditions hold. For
tests with a p-value, the threshold is 0.05 divided by the number of looks in `leads.tsv`.

## Results on the confirmation chromosomes (added after the jobs finished)

| lead | conditions | result |
|---|---|---|
| 1. lab-specific GC response | (1) Ren +0.31, 93 of 114 positive; (2) Bernstein -0.29, 8 of 81 positive; (3) controls +0.37 and -0.39; (4) transfer +0.20 and -0.20; (5) +0.078 R2, 166 of 174 gain | all held |
| 2. sequence redundant with same-cell tracks | R2 0.035 on the baseline residual; 0.477 on the track; DNA removed, median error change +0.0% | all held |
| 3. CpG-island excess error not model-specific | model 1.86 [1.55, 2.24]; baseline 1.89 [1.62, 2.20]; paired ratio 0.99 | all held |
| 4. class-specific mixing weights | CpG island 45 of 45 gain, TSS 44 of 45; random classes lose; 7.2% inside islands | all held |
| 5. no artifact class left | 2.0% of top blocks outside clean blocks, against 8.0% of blocks | held (a null) |
| 6. sequence predicts model error beyond calibration | model gain larger in 39 of 45; median model gain 0.026 | held; small in absolute terms |
| 7. DNA removes the lab GC response when inputs are absent | (1) +0.85, interval +0.50 to +1.20; (2) with DNA -0.23 +/- 0.17; (3) 27 of 45 = 60% | held; (3) exactly at its threshold |

No lead failed its stated conditions. Two deviations from the plan are on record: the confirmation ran in three waves, not one, and the third wave reversed
a decision of the second. For a short interval of under one minute, 22 CPUs were allocated at once (the limit was 20).
