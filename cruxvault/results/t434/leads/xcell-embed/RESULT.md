# Cell-type embedding probe: result (2026-12-19)

Terms. The **embedding arm** is the baseline configuration plus one learned vector per training
cell type (51 rows) and one **unknown row** that training uses for 10% of windows. The vector sets
a scale and a shift of the model's covariate embedding (the encoding of read depth, run type and
the other experimental descriptors), on the input side and on the output side. **Own row** means
that each experiment is predicted with the row of its own cell type; **unknown row** means that the
same weights are used with the unknown row forced. The **core** is the model's predicted read
density relative to a uniform library; **rendering** turns it into a signal track at the
experiment's recorded processing. A **rich cell type** has more than 12 training assays. The
**seed noise** of a statistic is its largest absolute value between two seeds of the unchanged
model (seeds 0, 1 and 2 give three pairs). The **scale** is the six-step scale of the programme
brief, from step 0 (fully cell-type agnostic) to step 5 (fully cell-type dependent).

Design. One run, seed 0, 20,000 steps, the full training tables. It starts with the weights and
the batches of baseline seed 0 (the loss of step 1 is equal to the last digit), so the difference
"arm minus baseline seed 0" is paired. All 43 validation experiments, model alone (no ridge, no
blend), chr8 and chr21 (7.67 million bins an experiment; chr1 was left out to stay in the compute
cap). The baseline seeds come from their stored cores, which the same code reproduces exactly.
The rule was written before any result (`DECISIONS.md`, entry 1): a gain counts when the mean
paired difference is above 2 SE over experiments and above the seed noise.

## 1. The answer in three sentences

The cell-type embedding gave no gain on the validation yardstick: on all 43 experiments and on the
21 experiments in rich cell types, correlation and squared error are ties with the unchanged model.
The own row adds nothing over the unknown row (correlation +0.0001, SE 0.0015, on all 43), so the
model with an embedding is as good zero-shot as with the lookup, and the zero-shot price is zero
inside the noise. By the written rule this prunes the cell-type dependent half of the scale (steps
3 to 5), under the one assumption stated in section 4.

## 2. The comparison

Source: `v_summary.tsv`, `v_verdict.tsv`, `v_by_experiment.tsv` (built by `analyze.py` from the 43
files in `score/`). Correlation: higher is better. Log of squared error over variance: lower is
better. Each difference is a mean over experiments, with its SE in brackets.

| Experiments | Measure | Baseline seed 0 | Own row | Unknown row | Own minus baseline | Unknown minus baseline | Own minus unknown | Seed noise | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| All 43 | Correlation | 0.560 | 0.567 | 0.567 | +0.0066 (0.0055) | +0.0065 (0.0053) | +0.0001 (0.0015) | 0.0052 | tie |
| All 43 | Log squared error over variance | -0.038 | +0.167 | +0.201 | +0.205 (0.061) | +0.239 (0.062) | -0.034 (0.018) | 0.247 | tie |
| 21 in rich cell types | Correlation | 0.583 | 0.577 | 0.579 | -0.0065 (0.0045) | -0.0043 (0.0048) | -0.0022 (0.0027) | 0.0080 | tie |
| 21 in rich cell types | Log squared error over variance | -0.142 | +0.011 | +0.031 | +0.153 (0.079) | +0.173 (0.075) | -0.020 (0.017) | 0.226 | tie |

The three seed pairs behind the seed noise, all 43: correlation -0.0013, +0.0039, +0.0052; log
squared error over variance +0.247, +0.034, -0.213.

Readings.

1. **No gain on either named set.** The correlation difference is 1.2 SE on all 43 and has the
   wrong sign on the rich cell types, where a cell-type lookup should help most.
2. **The squared error is worse by 0.21 log units, and this is height, inside the seed noise.**
   The difference is 3.3 SE over experiments, but baseline seed 1 is worse than baseline seed 0 by
   0.25 on the same measure. The arm's peaks are taller: the mean of the top 1% of core values is
   36% above baseline seed 0 (median over experiments), and the median best slope (the multiplier
   of the rendering that fits the truth; 1 is the right height) is 0.67, against 1.01, 0.77 and
   0.93 for baseline seeds 0, 1 and 2. The unknown row shows the same shift (0.65), so the shift
   belongs to the run, not to the cell-type row.
3. **The row is trained and used, and its mean effect is zero.** The audit passed (every row
   trained). Own row against unknown row changes the correlation of single experiments (SD 0.010;
   12 of 43 move by more than 0.01), but the mean is +0.0001.
4. **The zero-shot price.** Unknown row against own row: correlation -0.0001 (SE 0.0015); squared
   error 3.4% higher (0.034 log units, SE 0.018, 1.9 SE). Unknown row against the unchanged
   baseline: correlation +0.0065 (tie), squared error +0.239 (inside the seed noise of 0.247).
   So an embedding model with the unknown row is not measurably worse than the agnostic model.
5. **Count-level measure.** The held-out loss of training (negative log-likelihood of counts on
   128 held-out windows, `run_cellemb_s0.json`) is 1.2495 for the arm and 1.2511, 1.2501 and 1.2498
   for baseline seeds 0, 1 and 2. This is a tie. No other calibration measure was computed.

Second route for the headline. The scorer also computed measures that do not share the headline's
path: the correlation of the unrendered core with the truth (no rendering code), a rank
correlation, and each chromosome apart. Own minus unknown is -0.0013 (SE 0.0013), -0.0000
(SE 0.0039), -0.0001 on chr8 and +0.0003 on chr21. All four agree that the row carries no gain.
On the unrendered core the arm is above baseline seed 0 by +0.022 (SE 0.0055; seed noise 0.0024),
with the own row and equally with the unknown row (+0.023). This agrees with reading 2: it is a
change of peak height that does not come from the cell-type row.

## 3. Breakdown by mark group (exploratory)

The rule names two sets. The rows below are 84 further tests and are for direction only.

| Group (n) | Correlation: own minus baseline | Unknown minus baseline | Own minus unknown | Seed noise | Squared error (log): own minus baseline | Seed noise |
|---|---|---|---|---|---|---|
| Sharp active (12) | -0.006 (0.005) | -0.004 (0.005) | -0.003 (0.001) | 0.003 | +0.370 (0.101) | 0.142 |
| Broad active (13) | +0.013 (0.010) | +0.006 (0.010) | +0.007 (0.003) | 0.006 | +0.281 (0.150) | 0.774 |
| Other acetylation marks and H2A.Z (11, all rich) | -0.011 (0.007) | -0.005 (0.005) | -0.006 (0.003) | 0.009 | -0.007 (0.028) | 0.049 |
| Repressive (6) | +0.057 (0.019) | +0.056 (0.019) | +0.001 (0.002) | 0.048 | +0.141 (0.170) | 0.019 |
| Accessibility (1) | -0.027 | -0.026 | -0.001 | 0.210 | -0.055 | 0.089 |
| 22 in cell types with 12 or fewer assays | +0.019 (0.009) | +0.017 (0.009) | +0.002 (0.001) | 0.004 | +0.254 (0.094) | 0.266 |

- Repressive marks pass the rule as a gain (+0.057), and the gain stays with the unknown row
  (+0.056). By the rule it is not cell-type information. Baseline seeds 1 and 2 are above seed 0
  by +0.048 and +0.043 on the same 6 experiments, so seed 0 is the low seed there.
- Sharp active marks pass the rule as a loss in squared error (+0.37), with both rows. This is the
  taller peaks of reading 2.
- In the 22 experiments of the other cell types, the own row passes the rule in correlation
  (+0.019, 2.1 SE) and the unknown row misses it (+0.017, 1.9 SE). The direct contrast of the two
  rows is +0.002 (SE 0.001), so the row gives about a tenth of that difference.
- Broad active marks are the one group where the own row beats the unknown row above the seed
  noise (+0.007, SE 0.003, 10 of 13 experiments). The size is small, and against the baseline it is
  a tie.
- The acetylation marks of rich cell types, where Avocado leads and where the ridge's shape gain
  sits, show no gain (-0.011) and the own row is worse than the unknown row there.
- The one paired-end experiment (H3K9ac): correlation 0.766 baseline, 0.748 own row, 0.746 unknown.

## 4. What this means for the recipe and the model (proposal)

- **Verdict on the scale.** No gain at step 5 on the lookup's own cell types. By the written rule,
  steps 3 to 5 are pruned, and the search stays in steps 0 to 2. The one assumption behind the
  pruning: an inferred or fitted cell-type representation (steps 3 and 4) cannot beat a jointly
  trained lookup on the lookup's own cell types. A second limit that I state: this lookup only
  scales and shifts the covariate embedding. A lookup with a different entry point (for example
  one that gates the cross-cell average input) is not tested by this run.
- **On the PI's question.** This run is evidence that the gap to Avocado on the validation board
  is not a missing per-cell-type representation in this form. It agrees with the design round's
  fact that the model's donor code, which is close to a cell-type lookup, carries no information on
  validation.
- **Comparison in kind with the mean-matched blend (the current candidate, 0.2415 on the
  genome-wide validation board).** That blend takes the mean height from the model and gains
  through the ridge's rank order and value distribution. The embedding gives no shape gain
  (rendered correlation is a tie; the acetylation marks of rich cell types, where the ridge's shape
  gain sits, are slightly worse). The only change it shows is height, in the wrong direction for
  squared error and inside the seed noise. So the embedding neither replaces nor adds to the blend.
- **No recipe change is proposed.** The embedding flag stays off.
- **For zero-shot.** The result is favorable to the PI's preference: nothing was lost by staying
  cell-type agnostic.

## 5. Next steps, ranked, with cost

1. Drop the upper-half arm of the design's round 2 (embedding on the cell-type holdout with a
   fitted row, about 170 CPU-h). The rule does not call for it.
2. Keep the design's lower half: the processing test of the ridge (about 25 CPU-h) and the ridge
   prediction as an input channel (about 300 CPU-h), now compared with the mean-matched blend.
3. Optional, only if the PI wants the pruning without the assumption on the entry point: one run
   with the embedding gating the cross-cell average input (new code behind a flag; about 110 CPU-h
   for training and scoring on this path). My estimate of the chance of a gain is low, given
   readings 1 and 3.
4. Not proposed: more seeds of this arm (about 105 CPU-h each). A tie with a zero row effect
   (SE 0.0015) does not need them.

## 6. What I could not determine

- One seed. The comparison with baseline seed 0 is paired in initial weights and batches, but the
  height shift of this run (reading 2) cannot be told from seed noise with one run.
- chr1 was not scored, and nothing here is genome-wide or on the frozen scorer's board. The
  per-chromosome results agree with each other (chr8 +0.008, chr21 +0.005 for own minus baseline).
- The arm has 1,009,423 parameters, 1.6% above the baseline (993,615) and above the 1,000,000
  budget of the configuration, which is checked before the embedding is built.
- Whether a fitted row for a new cell type would behave differently. No cell type was left out.
- Processing: 42 of the 43 experiments are single-end; the one paired-end experiment is one point.
- Count-level calibration beyond the held-out loss.

Compute: 168.4 CPU-h reserved of the cap of 175 (`JOBS.tsv`); about 112 used. No job is running.
Files on Fir are under `/scratch/mforooz/t434/leads/xcell-embed/` only (run folder, cores, score).

**TL;DR:** One full run of the existing cell-type embedding, paired with baseline seed 0 and
scored on the 43 validation experiments, gave no gain: correlation +0.007 (SE 0.006, seed noise
0.005) on all 43 and -0.007 (SE 0.005) on the 21 rich-cell experiments, and squared error worse by
0.21 log units, which is a peak-height shift inside the seed noise (0.25). Forcing the unknown row
changes nothing on average (+0.0001, SE 0.0015), so the cell-type row carries no information that
the model does not already get from its inputs, and the zero-shot price of an embedding model is
zero inside the noise. By the written rule the cell-type dependent half of the scale (steps 3 to 5)
is pruned, on the assumption that an inferred or fitted representation cannot beat a jointly
trained lookup on its own cell types. The embedding adds neither shape nor a useful height to the
mean-matched blend, so the next work stays in the agnostic half: the processing-safe cross-cell
step and the ridge as an input.
