# A loss term at coarse genomic scale: two runs, one seed each (final, 2026-12-19)

Scope: two training runs of the base configuration with a coarse-scale loss term (seed 0 each),
beside seeds 0, 1 and 2 of the unchanged model on the same code path, 43 of the 45 validation
experiments, no cross-cell blend. The first run had a defective term and was scored on chr21
(sections 3 and 4). The second run has the corrected term and was scored on chr1, chr8 and chr21
(section 10, the final reading). Scripts and tables are in this folder; every number names its
file.

## 1. The answer

The corrected coarse-scale term does not change the board: the projected board score (the
organizers' combined rank, lower is better) is 0.279 against 0.280 for the mean of three seeds of
the unchanged model, with a seed standard deviation of 0.019. It raises the Pearson correlation
of the broad active marks by about 0.02 at 25 bp, 1 kb and 5 kb (12 of 13 experiments at 25 bp),
does nothing for the repressive marks at any scale, and raises the squared errors of the sharp
active marks by 31% to 42% at unchanged correlation. Under the rule fixed before the result, the
verdict is "the term trades sharp-mark squared error for broad-mark correlation": no further
seeds, and no change to the recipe or the model.

## 2. Terms and method

- **Coarse-scale term.** For block sizes of 8, 40 and 200 bins (200 bp, 1 kb, 5 kb), the mean
  Negative Binomial negative log-likelihood of the observed counts summed over each block, under
  the summed predicted means. The code is the existing `loss_multiscale` key of
  `tools/minicandi/losses.py`, which was off in the base run, plus two new keys that are off by
  default: a weight, and a switch that stops the gradient into the per-bin size.
- **Dispersion of a sum.** The block sum gets the size n_pool = S^2 / sum(mu_i^2 / n_i), where S
  is the summed mean, mu_i the per-bin mean and n_i the per-bin size. This matches the variance of
  a sum of independent bins. The per-bin sizes had the gradient stopped. Section 4 explains why
  this was not enough.
- **Weight 0.05.** The weight that makes the three coarse terms together equal the per-bin term
  in value at the trained unchanged model, on 16 training batches (`probe.json`: per-bin 1.141;
  coarse 3.607 + 6.539 + 11.040 = 21.185; 1.141 / 21.185 = 0.054). No validation score was used.
  At this weight the gradient of the 5 kb term is about 10 times the gradient of the per-bin
  term at that checkpoint (89.6 x 0.05 = 4.5 against 0.45). This is a strong dose.
- **Scoring.** Stored prediction of one seed, the frozen recipe's renderer with no blend and no
  ceiling, the frozen scorer, chr21. The unchanged model was rendered again on chr21 alone, seeds
  0, 1 and 2, so that all four arms share one code path (`chr21_scores.tsv`).
- **Why chr21 only.** The training job ran at 1.5 s per step against 0.34 to 0.95 s for the base
  runs, hit its time limit, and needed one exact resume. The cap then held chr21 only
  (`DECISIONS.md`, entry 11). chr21 has 1.87 million scored bins; chr1, chr8 and chr21 together
  have 17.6 million.
- **Statistic.** `effect` = the coarse arm minus the mean of the three seeds of the unchanged
  model, averaged over the experiments of a group. For an error measure it is the mean log ratio
  in percent (negative is better). For a correlation it is a difference (positive is better).
  `seed sd` = the standard deviation of the same group mean over the three seeds. `z` = effect /
  (seed sd x sqrt(4/3)), the effect in units of the noise of one seed against a mean of three.
  |z| below 2 is a tie. Three seeds give a rough standard deviation, so a z near 2 is weak
  evidence.

## 3. Comparison tables

### Projected genome-wide board score (`chr21_board.tsv`)

Each genome-wide value of the three-seed model alone is scaled by the chr21 ratio of the arm to
the three-seed mean, then ranked among the ten published entries (the method of
`../../xcell_attn/analyze.py`).

| set | experiments | model alone, true | three seeds, projected | seed sd | coarse arm, projected | effect | z |
|---|---|---|---|---|---|---|---|
| all 45 (2 fills unchanged) | 45 | 0.296 | 0.285 | 0.015 | 0.408 | +0.123 | 6.9 |
| sharp active | 12 | 0.208 | 0.212 | 0.007 | 0.373 | +0.161 | 20.0 |
| broad active | 13 | 0.383 | 0.341 | 0.047 | 0.491 | +0.151 | 2.8 |
| repressive | 6 | 0.336 | 0.337 | 0.008 | 0.489 | +0.152 | 16.5 |
| accessibility | 1 | 0.183 | 0.183 | 0.000 | 0.258 | +0.075 | not defined |
| other acetylation and H2A.Z | 11 | 0.245 | 0.245 | 0.038 | 0.305 | +0.060 | 1.4 |

The coarse arm is worse on the board in every group. The board measures are all at 25 bp.

### Nine board measures at 25 bp, all 43 experiments (`chr21_measures.tsv`)

| measure | effect | seed sd | z | experiments better / worse |
|---|---|---|---|---|
| squared error, genome | +52.3% | 8.8% | 5.1 | 7 / 36 |
| Pearson correlation | -0.173 | 0.003 | -49 | 1 / 42 |
| rank correlation | -0.000 | 0.014 | -0.0 | 23 / 20 |
| squared error, promoters | +51.9% | 14.4% | 3.1 | 10 / 33 |
| squared error, gene bodies | +53.7% | 9.1% | 5.1 | 7 / 36 |
| squared error, enhancers | +62.0% | 9.5% | 5.7 | 7 / 36 |
| squared error weighted by variance across cell types | not returned by the scorer on this path, for any arm | | | |
| squared error, top 1% of observed bins | +24.9% | 7.4% | 2.9 | 19 / 24 |
| squared error, top 1% of predicted bins | +70.1% | 16.4% | 3.7 | 14 / 29 |

The rank correlation at 25 bp did not move. The loss is in the measures that large values drive.

### Pearson correlation by scale and mark group (`chr21_pooled.tsv`)

Prediction and truth were averaged over blocks of 40 and 200 scored bins before the correlation.

| group | scale | three seeds | coarse arm | effect | seed sd | z | better / worse |
|---|---|---|---|---|---|---|---|
| sharp active (12) | 25 bp | 0.704 | 0.598 | -0.106 | 0.001 | -102 | 0 / 12 |
| sharp active | 1 kb | 0.796 | 0.774 | -0.022 | 0.002 | -8.7 | 2 / 10 |
| sharp active | 5 kb | 0.831 | 0.811 | -0.020 | 0.001 | -12 | 3 / 9 |
| broad active (13) | 25 bp | 0.538 | 0.291 | -0.247 | 0.005 | -46 | 0 / 13 |
| broad active | 1 kb | 0.663 | 0.659 | -0.004 | 0.009 | -0.4 | 5 / 8 |
| broad active | 5 kb | 0.730 | 0.743 | +0.014 | 0.010 | 1.2 | 7 / 6 |
| repressive (6) | 25 bp | 0.327 | 0.104 | -0.223 | 0.022 | -9.0 | 0 / 6 |
| repressive | 1 kb | 0.504 | 0.535 | +0.031 | 0.028 | 1.0 | 4 / 2 |
| repressive | 5 kb | 0.582 | 0.647 | +0.065 | 0.027 | 2.0 | 5 / 1 |
| accessibility (1) | 5 kb | 0.801 | 0.747 | -0.054 | 0.013 | -3.6 | 0 / 1 |
| other acetylation and H2A.Z (11) | 5 kb | 0.841 | 0.851 | +0.010 | 0.004 | 2.3 | 5 / 6 |
| all (43) | 5 kb | 0.767 | 0.776 | +0.009 | 0.005 | 1.5 | 20 / 23 |

The rank correlation at 5 kb moved the same way: repressive 0.575 to 0.650 (z 1.7), broad active
0.666 to 0.697 (z 1.0), sharp active 0.576 to 0.569 (z -0.4).

### Pearson correlation by mark, broad and repressive (`chr21_by_assay.tsv`)

| mark (experiments) | scale | seed 0 | seed 1 | seed 2 | coarse arm | effect | z |
|---|---|---|---|---|---|---|---|
| H3K27me3 (3) | 1 kb | 0.414 | 0.511 | 0.485 | 0.530 | +0.060 | 1.0 |
| H3K27me3 | 5 kb | 0.499 | 0.593 | 0.566 | 0.664 | +0.111 | 2.0 |
| H3K9me3 (3) | 1 kb | 0.530 | 0.542 | 0.542 | 0.541 | +0.002 | 0.3 |
| H3K9me3 | 5 kb | 0.605 | 0.616 | 0.614 | 0.629 | +0.018 | 2.6 |
| H4K20me1 (3) | 1 kb | 0.568 | 0.523 | 0.624 | 0.600 | +0.029 | 0.5 |
| H4K20me1 | 5 kb | 0.637 | 0.603 | 0.695 | 0.702 | +0.058 | 1.1 |
| H3K36me3 (3) | 1 kb | 0.819 | 0.848 | 0.828 | 0.806 | -0.026 | -1.5 |
| H3K36me3 | 5 kb | 0.866 | 0.892 | 0.876 | 0.868 | -0.010 | -0.7 |
| H3K4me1 (3) | 1 kb | 0.568 | 0.578 | 0.588 | 0.538 | -0.040 | -3.4 |
| H3K4me1 | 5 kb | 0.662 | 0.681 | 0.693 | 0.667 | -0.012 | -0.7 |
| H3K79me2 (3) | 5 kb | 0.794 | 0.782 | 0.786 | 0.799 | +0.012 | 1.7 |
| H3K79me1 (1) | 5 kb | 0.553 | 0.526 | 0.479 | 0.554 | +0.035 | 0.8 |

At 5 kb the coarse arm is above all three seeds of the unchanged model on H3K27me3, H3K9me3,
H4K20me1, H3K79me2 and H3K79me1, and inside the seed range on H3K36me3 and H3K4me1. On H3K27me3
it is above all three seeds in each of the 3 experiments. One seed gives a direction, not a
measured gain.

### Beside the ceiling and the plain average (cited, not measured here)

The headroom lead (`origin/exp/t434-lead-headroom`,
`cruxvault/results/t434/leads/headroom/RESULT.md`) measured, on chr1, chr8 and chr21, the Pearson
correlation at 5 kb of the read-noise ceiling and of the plain average over training cell types:
H3K27me3 0.976 and 0.509; H3K9me3 0.957 and 0.574; H4K20me1 0.986 and 0.674; H3K36me3 0.994 and
0.861; H3K4me1 0.981 and 0.533. It also found 50% to 59% read noise at 25 bp on H3K9me3 and
H4K20me1, so the 1 kb and 5 kb rows above are the ones to read for these marks. Its values are
on three chromosomes and mine on chr21, so the two sets are not on the same bins. With that
caveat: the coarse arm's 0.664 on H3K27me3 and 0.702 on H4K20me1 would be above the plain
average, where the unchanged model is level with it; the distance to the ceiling stays above 0.28.

### Seed noise on the full pilot (`pilot_board.tsv`, `pilot_by_assay.tsv`)

Seeds 0, 1 and 2 of the unchanged model on chr1, chr8 and chr21: the projected board score is
0.272, 0.302 and 0.266 (standard deviation 0.019); on broad active marks 0.315, 0.371 and 0.278
(0.047). A single seed cannot show a board gain below about 0.04.

## 4. Why the 25 bp prediction broke (`diag_shape.tsv`)

Stored chr21 predictions of four targets, the coarse run against the unchanged model, seed 0:

| target | lag-1 autocorrelation, unchanged / coarse | share of variance below 1 kb, unchanged / coarse | variation of the mean with position inside an 8-bin block, unchanged / coarse | agreement of the two runs, 25 bp / 1 kb |
|---|---|---|---|---|
| H3K36me3 | 0.996 / 0.037 | 0.09 / 0.92 | 0.0006 / 0.44 | 0.24 / 0.92 |
| H3K27me3 | 0.996 / -0.001 | 0.09 / 0.96 | 0.0002 / 0.47 | 0.14 / 0.82 |
| H3K4me3 | 0.996 / 0.266 | 0.19 / 0.74 | 0.0003 / 0.35 | 0.51 / 0.97 |
| DNase-seq | 0.994 / 0.223 | 0.23 / 0.81 | 0.0005 / 0.35 | 0.45 / 0.94 |

The coarse run's prediction is a comb: neighboring bins are almost uncorrelated, and the mean
depends on the position of the bin inside the 8-bin block. After averaging to 1 kb the two runs
agree at 0.82 to 0.97. The predicted size is smooth in both runs (lag-1 autocorrelation 0.92 to
0.95 in the coarse run).

Two candidate causes. The gradient check of section 8 measured both; it does not say which one
made the comb.

1. **A loophole in the pooled size.** n_pool = S^2 / sum(mu_i^2 / n_i) depends on how the mean is
   spread inside a block, and the gradient was stopped only on n_i. The coarse term therefore
   has a gradient on the shape of the mean inside a block: 0.6% to 1.8% of its squared gradient
   at the unchanged model, and 1.6% to 18% at the coarse run (`gradcheck_*.tsv`, column
   `within_block_share`). Through it the model can set the dispersion of each block sum by the
   shape of the mean. The simple form of this story is wrong: moving the whole mean of every
   block onto one bin raises the term a little on average (by 0.4% to 3.5% of its value at the
   unchanged model), so a spike does not pay everywhere.
2. **Dominance of a term that is blind to the shape inside a block.** At weight 0.05 the coarse
   gradient was about 10 times the per-bin gradient, and most of it (98% to 99% at the unchanged
   model) is the same for every bin of a block. Only the per-bin term holds the 25 bp shape, and
   it had a tenth of the say. The comb has a period of 8 bins, the smallest block size.

The training log shows the trade: over the last 100 logged steps the per-bin loss was 1.159
against 1.126 for the unchanged run on the same batches, and the 5 kb term fell from 11.0 at the
unchanged model to 5.7.

So this run tests a coarse term with a defect and a tenfold dose, not the coarse term. Whether
the 5 kb gain on the repressive marks survives a clean term is not known.

## 5. What this means: proposal

1. Do not add this term to the recipe or the model in its present form.
2. Fix the term before any further test: compute n_pool from stopped means and stopped sizes, so
   that the coarse term acts on the block mean only. This is now implemented and checked
   (section 8).
3. Lower the dose with the fix: one weight per scale equal to 1 / block size. The probe shows
   that this makes the gradient of every scale equal to the gradient of the per-bin term (ratios
   0.48, 0.47, 0.45 against 0.45 in `probe.json`). The weight of 0.05 gave the 5 kb term 10 times
   that.
4. Judge the retrain on the 1 kb and 5 kb correlation of the repressive and broad marks against
   three seeds of the unchanged model, and require the 25 bp measures of the sharp marks to tie.

## 6. Next steps, ranked

1. **Fixed term, weight 1 / block size, one seed, full pilot.** The design and the decision rule
   are in section 8. This is the clean test of the lead. The repressive direction at 5 kb is
   the reason to run it.
2. **The no-training gradient check.** Done (section 8).
3. **Score the present run on chr1 and chr8: about 40 CPU-h.** Low value: it would sharpen
   numbers of a run that has the loophole.
4. **A second and third seed of the fixed term: 115 CPU-h each**, only if step 1 shows a 5 kb
   gain above 2 seed standard deviations with no 25 bp loss.

## 7. What I could not determine

1. Whether a coarse-scale term without the loophole helps the broad and repressive marks. This
   run cannot say.
2. Whether the 5 kb gain on the repressive marks is real. It is 2.0 times a seed noise estimated
   from three seeds, on one chromosome, with 6 experiments.
3. The sharp-mark loss at 1 kb and 5 kb (0.020) has a z of 9 to 12, but the seed standard deviation
   there (0.001 to 0.002) comes from three seeds on chr21 and may be too small.
4. The scores on chr1 and chr8. The cap did not hold them.
5. The projected board score rests on chr21 ratios. The agreement of a chr21 projection with the
   genome-wide board was not measured; for the three pilot chromosomes the same method agreed to
   0.0002 on known boards (`../../xcell_attn/pilot_agreement.tsv` on the main branch).
6. Why the first training job ran at 1.5 s per step. The continuation ran at 0.6 s per step on
   another node, so the node or its file system is the likely cause; this was not tested.
7. The squared error weighted by variance across cell types. The scorer returned no value for it
   on this code path, for the unchanged model as well.
8. The height correction of the renderer was fitted for the unchanged model with the blend. Its
   effect on the coarse arm's squared errors was not separated; the correlations do not depend
   on it.

## Verification by a second route

The frozen scorer's squared error, Pearson correlation and rank correlation agree with this
lead's own numpy computation at block size 1 to 1e-16 on all four arms and 43 experiments
(`chr21_second_route.tsv`). The headline (the 25 bp collapse with the 5 kb correlation intact) was
checked a second way on the stored predictions themselves, before rendering and scoring
(`diag_shape.tsv`): the two runs agree at 0.14 to 0.51 at 25 bp and at 0.82 to 0.97 at 1 kb.

## 8. The fix, its check, and the retrain design (added after the first report)

### The fix (implemented, off by default)

- `loss_multiscale_fixed_size = true`: the pooled size is a constant, computed from stopped means
  and stopped sizes. Each block term then depends on the prediction through the block sum only.
  Chosen over a Poisson likelihood of the sum: both are unbiased for the block mean, but the
  Negative Binomial form keeps the weighting of the per-bin term (a high-count block counts
  less), and it keeps the logged values comparable with the first run.
- `loss_multiscale_weight` accepts a list, one weight per block size.
- Defaults are bit-exact. Tests: `tests/test_minicandi_multiscale_weight.py` (7 tests; 23 pass
  with the existing loss tests). One test proves the property on synthetic tensors: with the
  fixed size, the gradient is the same for every bin of a block, the size gets no gradient, and
  the derivative along any move of the mean inside the blocks at fixed sums is zero.

### The gradient check on the real model (no training; `gradcheck_unchanged.tsv`, `gradcheck_coarse.tsv`)

16 training batches of 8 windows. `within-block share` = the share of the term's squared
gradient, with respect to the predicted mean, that varies inside a block. `comb derivative` =
the first-order relative change of the term when the whole mean of every block moves onto its
first bin at a fixed block sum.

At the trained unchanged model (seed 0):

| term | value | gradient norm | gradient norm / block size | within-block share | comb derivative |
|---|---|---|---|---|---|
| per-bin | 1.141 | 0.452 | | 0.476 | -0.8% |
| 200 bp, first run's form | 3.607 | 3.82 | 0.478 | 0.0060 | +0.4% |
| 200 bp, fixed | 3.607 | 3.80 | 0.475 | 0 | 0 (1e-18) |
| 1 kb, first run's form | 6.539 | 18.95 | 0.474 | 0.0080 | +2.6% |
| 1 kb, fixed | 6.539 | 18.72 | 0.468 | 0 | 0 (1e-18) |
| 5 kb, first run's form | 11.040 | 89.59 | 0.448 | 0.0182 | +3.5% |
| 5 kb, fixed | 11.040 | 88.30 | 0.441 | 0 | 0 (1e-18) |

Readings.
- **No gradient on the shape inside a block.** The fixed term's gradient is exactly flat inside
  every block (share 0), and its derivative along the comb is zero to rounding. It can neither
  reward nor punish a spiky mean. The same holds at the coarse run's checkpoint.
- **Comparable gradient norms.** With one weight per scale equal to 1 / block size (0.125, 0.025,
  0.005), the three fixed terms give gradient norms of 0.475, 0.468 and 0.441, against 0.452 for
  the per-bin term. The first run gave the 5 kb term 4.5.
- **The per-bin term is not a first-order guard.** Its derivative along the comb is -0.8% of its
  value at the unchanged model, close to zero, as expected at its own optimum. Its hold on the
  25 bp shape is a curvature effect, which this check does not measure.
- **Residual risk.** The fixed term is blind to the shape inside a block. If the comb of the
  first run came from dominance (candidate 2 of section 4), the fix removes the tenfold dose but
  not the blindness. The retrain design therefore has an early shape gate.

### Retrain design (NOT started; the PI rules)

- **Config.** `tools/minicandi/configs/t434/base_mm_nd_trainonly_coarse_fixed.json`: the base
  configuration plus block sizes 8, 40 and 200 bins, weights 0.125, 0.025 and 0.005, fixed pooled
  size. Seed 0, 12 CPUs, 160,000 windows, as the base run.
- **Steps and cost (reserved).** Training: 12 CPUs x 6:30 = 78 CPU-h (the base runs used 25 to
  66; a slow node can need one exact resume). Shape gate on chr21: 43 tasks x 2 CPUs x 0:10 =
  14.3 CPU-h, plus the diagnostic, 0.25. Prediction and scoring on chr1 and chr8 added: 43 x 2 x
  0:36 = 51.6 CPU-h. Total 144 CPU-h reserved, about 100 expected. The three seeds of the
  unchanged model are already scored on the full pilot and on chr21 (`pilot_scores.tsv`,
  `chr21_scores.tsv`), so no baseline job is needed.
- **Shape gate, before the full scoring.** The lag-1 autocorrelation of the stored chr21
  prediction of the four diagnostic targets must be at least 0.9 (unchanged model 0.994 to 0.996;
  first coarse run 0.00 to 0.27). If it fails, stop: the comb is back, the cause is candidate 2,
  and the remaining 52 CPU-h are saved.
- **Decision rule, fixed now.** All on chr1, chr8 and chr21, the coarse arm (one seed) against
  the mean of seeds 0, 1 and 2 of the unchanged model. Seed standard deviations are from
  `pilot_pooled.tsv` and `pilot_measures.tsv`; a threshold is 2 x seed sd x sqrt(4/3).
  1. Gain: the mean Pearson correlation at 5 kb rises by more than 0.076 on the 6 repressive
     experiments (seed sd 0.033), or by more than 0.018 on the 13 broad active experiments (seed
     sd 0.008).
  2. No loss at coarse scale: neither group falls by more than its threshold at 1 kb (0.074 and
     0.017) or at 5 kb.
  3. Sharp marks tie at 25 bp: on the 12 sharp active experiments, each of the eight board
     measures stays within 2 x seed sd x sqrt(4/3) of the three-seed mean, with a floor on the
     band of 0.005 for the two correlations and 5% for the six squared errors. The floor is
     needed because the three seeds agree to 0.0002 on the sharp-mark Pearson correlation, and
     0.005 is the chromosome-resampling noise of the board.
  - All three hold: a direction worth two more seeds (about 100 CPU-h each) before any recipe
    proposal. One seed never changes the recipe.
  - 1 holds and 3 fails: the term trades sharp marks for broad ones; propose a halved weight, not
    more seeds.
  - 1 fails: drop the lead. The headroom result then points to the missing cell-type-specific
    signal, not to the scale of the loss.

## 9. The retrain with the corrected term: chr21 reading (interim, 2026-12-19)

The retrain finished (20,000 steps, one exact resume). This section is the chr21 reading only.
The decision rule of section 8 applies to chr1, chr8 and chr21 together; that scoring is
submitted and not yet read. Tables: `chr21fixed_*.tsv`, `diag_shape_fixed.tsv`.

- **Shape gate, finished model: passed.** Lag-1 autocorrelation of the stored chr21 prediction
  0.996 (H3K36me3), 0.993 (H3K27me3), 0.995 (H3K4me3), 0.992 (DNase-seq); the gate was 0.9. The
  spiky prediction of the first run is gone.
- **Projected board score:** 0.275 against 0.285 for the three seeds (seed sd 0.015, z -0.6): a tie.
- **Broad active marks (13):** Pearson correlation up at every scale: +0.019 at 25 bp (z 3.5,
  11 of 13 experiments better), +0.022 at 1 kb (z 2.2, 11 of 13), +0.016 at 5 kb (z 1.5, 9 of
  13). The rank correlation and the squared errors tie.
- **Repressive marks (6):** a tie at every scale (5 kb Pearson -0.001, z -0.0). The gain of 0.065
  that the first run showed at 5 kb did not come back; it belonged to that run's defect or dose.
- **Sharp active marks (12):** the two correlations tie or rise slightly (Pearson +0.003), but
  the six squared errors rise by 27% to 36% (z 4 to 8; 3 to 5 of 12 experiments better). On
  chr21 this fails the tie condition of the rule (band 5%). A rise of the squared error with an
  unchanged correlation points to the height of the peaks, and the renderer's height correction
  was fitted for the unchanged model; this is not separated here.

## 10. Final reading: the corrected term on chr1, chr8 and chr21 (2026-12-19)

One seed of the corrected term (block sizes 200 bp, 1 kb, 5 kb; weights 0.125, 0.025, 0.005; fixed
pooled size) against the mean of seeds 0, 1 and 2 of the unchanged model. All four are rendered
and scored on the same three-chromosome path, 43 experiments. Tables: `pilotfixed_*.tsv`; scores:
`pilotfixed_scores.tsv`. The shape gate passed on the finished model (section 9).

### Projected genome-wide board score (`pilotfixed_board.tsv`)

| set | experiments | three seeds | seed sd | corrected term | effect | z |
|---|---|---|---|---|---|---|
| all 45 (2 fills unchanged) | 45 | 0.280 | 0.019 | 0.279 | -0.001 | -0.0 |
| sharp active | 12 | 0.212 | 0.008 | 0.259 | +0.048 | 5.4 |
| broad active | 13 | 0.321 | 0.047 | 0.294 | -0.027 | -0.5 |
| repressive | 6 | 0.337 | 0.008 | 0.346 | +0.009 | 1.0 |
| accessibility | 1 | 0.183 | 0.000 | 0.175 | -0.008 | not defined |
| other acetylation and H2A.Z | 11 | 0.248 | 0.039 | 0.219 | -0.029 | -0.6 |

### Pearson correlation by scale (`pilotfixed_pooled.tsv`)

| group | scale | three seeds | corrected term | effect | seed sd | z | better / worse |
|---|---|---|---|---|---|---|---|
| broad active (13) | 25 bp | 0.534 | 0.556 | +0.022 | 0.004 | 4.5 | 12 / 1 |
| broad active | 1 kb | 0.660 | 0.685 | +0.026 | 0.007 | 3.0 | 10 / 3 |
| broad active | 5 kb | 0.726 | 0.745 | +0.019 | 0.008 | 2.2 | 10 / 3 |
| repressive (6) | 25 bp | 0.279 | 0.282 | +0.003 | 0.025 | 0.1 | 4 / 2 |
| repressive | 1 kb | 0.449 | 0.448 | -0.000 | 0.032 | -0.0 | 3 / 3 |
| repressive | 5 kb | 0.529 | 0.521 | -0.008 | 0.033 | -0.2 | 3 / 3 |
| sharp active (12) | 25 bp | 0.716 | 0.719 | +0.003 | 0.000 | 9.6 | 6 / 6 |
| sharp active | 5 kb | 0.827 | 0.830 | +0.003 | 0.001 | 3.8 | 6 / 6 |
| other acetylation and H2A.Z (11) | 25 bp | 0.620 | 0.605 | -0.014 | 0.004 | -3.1 | 3 / 8 |
| all (43) | 25 bp | 0.574 | 0.580 | +0.007 | 0.003 | 1.8 | 26 / 17 |
| all | 5 kb | 0.754 | 0.757 | +0.003 | 0.007 | 0.3 | 25 / 18 |

By mark at 5 kb (`pilotfixed_by_assay.tsv`, effect and z): H3K79me1 +0.098 (2.1, one experiment),
H4K20me1 +0.032 (0.6, 3 of 3 experiments better), H3K4me1 +0.014 (0.8), H3K79me2 +0.006 (0.9),
H3K36me3 -0.001 (-0.0), H3K27me3 +0.001 (0.0), H3K9me3 -0.017 (-1.3).

### Nine board measures at 25 bp (`pilotfixed_measures.tsv`)

| measure | all 43: effect (z) | sharp active: effect (z) | broad active: effect (z) | repressive: effect (z) |
|---|---|---|---|---|
| squared error, genome | +10.8% (0.9) | +34.2% (10.1) | +1.7% (0.0) | +6.6% (26) |
| Pearson correlation | +0.007 (1.8) | +0.003 (9.6) | +0.022 (4.5) | +0.003 (0.1) |
| rank correlation | +0.010 (0.6) | +0.011 (1.1) | +0.003 (0.1) | +0.004 (0.1) |
| squared error, promoters | +14.0% (0.8) | +37.7% (11.0) | -0.6% (-0.0) | +4.9% (13) |
| squared error, gene bodies | +10.7% (0.9) | +33.7% (10.9) | +1.2% (0.0) | +5.2% (28) |
| squared error, enhancers | +16.6% (1.0) | +41.7% (6.9) | +6.4% (0.1) | +3.0% (9.4) |
| squared error weighted by variance across cell types | not returned by the scorer on this path, for any arm | | | |
| squared error, top 1% of observed bins | +1.5% (0.2) | +31.1% (9.8) | -10.9% (-0.4) | -4.5% (-8.2) |
| squared error, top 1% of predicted bins | +21.3% (1.0) | +35.9% (10.4) | +7.5% (0.1) | +26.6% (1.3) |

The large z values of the repressive squared errors come from a seed standard deviation of 0.2%
to 0.5% over three seeds; the effects themselves are 3% to 7%.

### Verdict under the rule fixed before the result (section 8)

1. **Gain at 5 kb: met, narrowly, on one group.** Broad active +0.0194 against a threshold of
   0.018. Repressive -0.008 against a threshold of +0.076: not met.
2. **No loss at coarse scale: met.** No group falls by more than its threshold at 1 kb or 5 kb.
3. **Sharp marks tie at 25 bp: failed.** All six squared errors rise by 31% to 42%, against bands
   of 5% to 12%. The two correlations stay inside their bands.

Conditions 1 holds and 3 fails. The rule's outcome for this case: the term trades sharp marks
for broad ones; a halved weight is the candidate, not more seeds.

### Reading beyond the rule (my judgment)

- The lead's prediction was a gain on broad active and repressive marks without a loss on sharp
  active marks. The broad active half holds as a small, consistent Pearson gain. The repressive
  half fails. The sharp-mark half fails on squared error and holds on correlation.
- The gain does not grow with scale (0.022 at 25 bp, 0.019 at 5 kb). A term that works by
  teaching domain structure would gain more at coarse scale. This looks more like a general
  small improvement of the broad active marks than a scale effect.
- The board does not move, and the frozen recipe blends the model with the neighbor-cell
  regression at model share 0.25, which shrinks any model-side effect further.
- This agrees with the headroom lead's finding: on H3K9me3, H3K27me3, H3K36me3 and H4K20me1 the
  model is level with the plain average over training cell types at every scale, so the missing
  part is the cell-type-specific signal. A loss at coarse scale does not supply it.

### Proposal

1. No change to the recipe or the model. Do not train more seeds of this term.
2. A halved-weight retrain (about 115 to 150 CPU-h) is what the rule names. I rate it low
   value: the board is tied, and the repressive marks, where the headroom is, did not move.
3. If the lead is kept open at all, first settle the sharp-mark squared error for about
   3 CPU-h: render the corrected run's stored sharp-mark predictions with a sweep of the height
   correction and rescore. If the rise disappears at another height, it is a rendering mismatch
   (the correction was fitted for the unchanged model) and condition 3 would pass; if it stays,
   the model itself predicts the wrong peak height.
4. The code is safe to keep: the three keys are off by default and bit-exact (23 loss tests).

### What I could not determine (final)

1. Whether the sharp-mark squared error rise comes from the model or from the height correction.
2. The size of the broad active gain with more than one seed. One seed gives a direction.
3. Whether a halved weight removes the sharp-mark cost and keeps the broad active gain.
4. The effect inside the frozen recipe's blend. Both arms were scored as the model alone.
5. The squared error weighted by variance across cell types (not returned on this path).
6. Why training ran two to five times slower on some nodes. CPU use was the same on fast and
   slow nodes, so the job was not waiting on files; the cause is not proven.

## Compute

Lead total: 362 CPU-h reserved of 371 allowed (130, plus 10 for the fix and its check, plus 231
for the retrain; `JOBS.tsv`). Used about 252 CPU-h (elapsed time x CPUs from `sacct`): the first
run 98, the corrected run 154 (training 96.0 + 6.4, three-chromosome prediction and scoring 45.6,
chr21 prediction and scoring 5.4, checks 0.4). No job is running.

## 11. Reopened under the narrowed height-matching rule (2026-12-20)

This section was written after the lead closed. It uses only data already on disk. No job was
submitted for it.

### Why the result was reopened

A control retrain of the unchanged configuration at seed 0 finished on 2026-12-19. It trained for
seven hours from scratch, on a different node and with a different code kit, and produced a
checkpoint byte-identical to the stored seed 0 checkpoint. I verified both files myself: md5
`bf0a08290e10e916ca760afd4ad13a74` for
`fir:/scratch/mforooz/t434/leads/height-shift/ctrl/runs/base_mm_nd_trainonly_ctrl/seed0/ckpt.pt`
and for `fir:/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0/ckpt.pt`. The
control's height ratio to stored seed 0 is 1.000 on chr8 and on chr21, with no experiment taller
(`fir:/scratch/mforooz/t434/leads/height-shift/ctrl/ctrl_reading.tsv`). Training is deterministic
at a fixed seed.

The PI ruled on 2026-12-20 that the height-matching rule of
`../height-shift/DIAGNOSIS.md` is narrowed to comparisons across different seeds. Same-seed
comparisons are read as trained, because the runs are identical by construction. The three stored
baseline seeds genuinely differ, so comparisons across them still need the correction.

### The seed, from the run records

The corrected coarse run is a same-seed run with baseline seed 0.

- `fir:/scratch/mforooz/t434/leads/coarse-loss/runs/base_mm_nd_trainonly_coarse_fixed/seed0/run.json`
  records `seed = 0`, `heldout.seed = 20261115` and
  `tables_sha256 = 8a1b1b32bed6cd00b6713bd9e12222d1abc080813e37d2b05fb732feaf58e068`. The three
  baselines at `fir:/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed{0,1,2}/run.json`
  carry seeds 0, 1 and 2 and the identical `tables_sha256`.
- At step 1 the corrected coarse run logs `parts.main = 1.1745712757110596`, which is exactly
  baseline seed 0's step-1 `loss`. Baseline seed 1 logs 1.4441728591918945 at the same step. The
  initial weights and the batch order are those of baseline seed 0.

So the contrast "corrected coarse run minus baseline seed 0" carries no run-to-run noise. Every
difference in it was caused by the coarse-scale term.

One complication follows. The comparator of sections 9 and 10 is the mean of seeds 0, 1 and 2,
which is one third same-seed and two thirds across-seed. The narrowed rule names height matching
for the across-seed part, and no height-matched mean-of-three figure exists: the swap was run
against baseline seed 0 only (`../height-shift/DIAGNOSIS.md`, section 4, item 5). The reading the
narrowed rule fully licenses is therefore the same-seed one, against baseline seed 0, as trained.
Both readings are given below.

### The as-trained figures, both readings

From `pilotfixed_scores.tsv`, rows with `chrom_set = pooled` (chr1, chr8 and chr21; frozen scorer;
43 experiments). The "vs mean of 3" column reproduces the tables of section 10, including their
convention of averaging log ratios over seeds. Standard errors are paired over the experiments of
a group. The same-seed column has no seed noise, so its standard error is sampling noise over
experiments only.

Pearson correlation, effect in correlation units:

| group | n | scale | vs mean of 3 seeds | vs seed 0, as trained | paired SE | better / worse vs seed 0 |
|---|---|---|---|---|---|---|
| broad active | 13 | 25 bp | +0.0219 | +0.0192 | 0.0047 | 11 / 2 |
| broad active | 13 | 1 kb | +0.0255 | +0.0233 | 0.0067 | 11 / 2 |
| broad active | 13 | 5 kb | +0.0194 | +0.0218 | 0.0072 | 10 / 3 |
| repressive | 6 | 25 bp | +0.0032 | +0.0319 | 0.0142 | 5 / 1 |
| repressive | 6 | 1 kb | -0.0004 | +0.0365 | 0.0224 | 5 / 1 |
| repressive | 6 | 5 kb | -0.0078 | +0.0300 | 0.0247 | 5 / 1 |
| sharp active | 12 | 25 bp | +0.0025 | +0.0028 | 0.0060 | 6 / 6 |
| sharp active | 12 | 5 kb | +0.0031 | +0.0027 | 0.0061 | 7 / 5 |
| other acetylation and H2A.Z | 11 | 25 bp | -0.0142 | -0.0141 | 0.0072 | 3 / 8 |
| other acetylation and H2A.Z | 11 | 5 kb | -0.0126 | -0.0098 | 0.0056 | 3 / 8 |
| accessibility | 1 | 25 bp | +0.1042 | -0.0044 | not defined | 0 / 1 |
| all | 43 | 25 bp | +0.0066 | +0.0073 | 0.0041 | 25 / 18 |
| all | 43 | 5 kb | +0.0026 | +0.0090 | 0.0049 | 25 / 18 |

Squared error at 25 bp, mean log ratio in percent, positive is worse:

| group | n | vs mean of 3 seeds | vs seed 0, as trained | paired SE |
|---|---|---|---|---|
| sharp active | 12 | +34.2% | +36.7% | 11.2% |
| broad active | 13 | +1.7% | +18.4% | 15.4% |
| repressive | 6 | +6.6% | +6.8% | 10.1% |
| all | 43 | +10.8% | +17.0% | 6.2% |

The five other squared-error measures of the sharp active marks move together. Against seed 0:
promoters +39.8%, gene bodies +35.7%, enhancers +46.1%, top 1% of observed bins +33.4%, top 1% of
predicted bins +38.0%.

Projected board score, from `pilotfixed_per_experiment.tsv`, lower is better: all 45 experiments,
seed 0 alone 0.272, the mean of three seeds 0.280, the coarse arm 0.279. Against seed 0 that is
+0.0066 with a paired SE of 0.0204, a tie. There is no board gain under either reading.

### The figure the narrowed rule names

On the broad active marks the term's effect at seed 0 is **+0.019 at 25 bp, +0.023 at 1 kb and
+0.022 at 5 kb**, over 13 experiments, with paired standard errors of 0.005 to 0.007. The
correction to +0.008 recorded in `../height-shift/DIAGNOSIS.md` is withdrawn for this arm.

The gain is larger than the entire across-seed spread of the baseline. On broad active Pearson
correlation the three baseline seeds differ from each other by at most 0.0148 at any scale, while
the term's same-seed effect is 0.019 to 0.023.

The repressive marks go the other way. Baseline seeds 1 and 2 sit +0.054 and +0.059 above seed 0
at 5 kb, which is about twice the term's same-seed effect of +0.030 there. Seed 0 is a
low-repressive seed, as `../height-shift/DIAGNOSIS.md` section 1.2 already recorded. Against the
mean of three seeds the repressive effect is -0.008 at 5 kb. The term gives no repressive gain
that survives a change of seed.

### The sharp-mark cost is real

The diagnosis called the term's sharp-mark loss "height only". That is correct as a statement of
mechanism and wrong as a dismissal.

I recomputed the swap by mark group from the 43 per-experiment files at
`fir:/scratch/mforooz/t434/leads/height-shift/swap/*.json` (chr8 and chr21, that lead's own
scorer, so not the same bins or the same scorer as the tables above). The committed
`../height-shift/swap_summary.tsv` aggregates only "all" and "sharp active", so the broad active
figures quoted in that lead's prose are in no tracked table. The recomputation confirms them.

| group | variant | n | rendered Pearson vs seed 0 | SE | squared error, log ratio |
|---|---|---|---|---|---|
| broad active | as trained | 13 | +0.0199 | 0.0049 | +35.7% |
| broad active | order of the coarse run, heights of seed 0 | 13 | +0.0083 | 0.0033 | -0.4% |
| broad active | order of seed 0, heights of the coarse run | 13 | +0.0109 | 0.0046 | +36.4% |
| sharp active | as trained | 12 | +0.0023 | 0.0063 | +54.7% |
| sharp active | order of the coarse run, heights of seed 0 | 12 | +0.0045 | 0.0038 | -1.8% |

The sharp-mark squared error is carried entirely by the value distribution of the core. The coarse
run's peaks are 1.34 to 1.35 times taller than baseline seed 0's
(`../height-shift/DIAGNOSIS.md`, section 1.3). Under determinism the coarse term produced that
height shift and nothing else could have. A real change that the term makes to the model's output
is not an artefact to remove. The cost of +34% to +46% in squared error on the 12 sharp active
experiments stays on the ledger.

The narrowing also settles the diagnosis's own open question. Its candidate 2, variation between
runs of one global height factor, is falsified by the byte-identical control. Its candidate 1, the
arms themselves, is what remains. Each arm's height shift belongs to that arm.

### What the term does, decomposed

For a same-seed arm the swap is not a correction. It is a decomposition of a real effect into two
parts: the rank order of the bins, which is where the peaks are, and the marginal distribution of
core values, which is how tall they are. Both parts are the term's doing.

On the broad active marks the total effect is +0.0199. The ordering part is +0.0083 and the height
part is +0.0109, and the two sum to +0.0192 against a total of +0.0199, so the decomposition is
close to additive. The term's broad-mark gain is about 43% rank ordering and about 57% height.

That is a sharper description of what a coarse-scale loss term does to this model than "it trades
sharp marks for broad ones". The term makes the model predict taller, better-ordered broad
domains, and the same taller prediction costs squared error where the marks are sharp.

### Verdict after the reopening

**No change to the recipe or the model.** The verdict of sections 1 and 10 stands. The rule change
makes the case stronger, not weaker, and it moved the two halves of the trade in opposite
directions at once:

1. The broad active gain is restored from +0.008 to +0.019 at 25 bp, and it is larger than the
   whole across-seed spread of the baseline.
2. The sharp-mark cost of +34% to +46% in squared error is restored as a real effect of the term,
   where the diagnosis had excused it as height.
3. The board does not move under either reading: 0.279 against 0.280 for the mean of three seeds,
   and against 0.272 for seed 0 alone.

The decision rule of section 8 was fixed before the result and never used height matching, so the
narrowing does not touch it. Its condition 1 is met narrowly on one group and its condition 3
fails, and its named outcome for that case is unchanged.

The trade is now measured on both sides rather than resting on a null.

### What would have to be true for the term to belong in the recipe

All four, in my judgment:

1. The sharp-mark squared error rise is removed without losing the broad gain. The swap shows the
   rise is a pure rescaling of the core, so either a halved weight removes it, or a height
   calibration that comes from the model removes it. A calibration fitted on the target experiment
   is barred (PI, 2026-12-18).
2. The broad active gain holds at a second and a third seed. One seed measures the term's effect
   at seed 0 exactly and says nothing about the next seed. The interaction of seed and arm is
   unmeasured. **This is the binding condition and it is open, not queued.** The PI ruled on
   2026-12-20 that no second seed will be trained: the board does not move under either reading,
   so a second seed could not change the recipe, and the remaining budget is committed to the
   retrain on the rebuilt tables.
3. The gain survives the frozen recipe's blend at model share 0.25, which shrinks any model-side
   effect. Both arms were scored as the model alone.
4. The board moves. At present it does not.

### Scope of the withdrawal, for other leads

The embedding probe and the sequence encoder are same-seed runs at seed 0 as well
(`../height-shift/DIAGNOSIS.md`, section 1.2, the row on training as a second method). Their
height-matched statements are therefore decompositions too, not corrections. Neither verdict turns
on it: both arms were ties as trained and ties height-matched, so the two readings agree. The
verdicts of those two leads are safe as written.

The hyperparameter search is a separate case and is treated in the amendment to
`../height-shift/DIAGNOSIS.md`, section 2.

### What I could not establish

1. A height-matched comparison against the mean of three seeds. It does not exist. The swap files
   hold pairwise swaps against baseline seed 0 only.
2. Whether the broad active gain holds at another seed. One seed exists.
   `fir:/scratch/mforooz/t434/leads/coarse-loss/runs/` holds exactly two coarse runs, both seed 0,
   one with the defective term and one with the corrected term.
3. Whether a height calibration taken from the model removes the sharp-mark cost. Not measured.
4. The effect inside the frozen recipe's blend. Not measured.
5. `pilotfixed_per_experiment.tsv` labels 3 experiments "accessibility" where the tables of
   section 10 say 1. The other 2 are the unchanged fills. This affects the accessibility board row
   only.
