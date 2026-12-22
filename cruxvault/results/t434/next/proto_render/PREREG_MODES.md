# Rendering modes: rule written before any score was read

Written 2026-12-22, before the first job of this follow-up was submitted.

## What recipe v2 does (read from `tools/t434/recipe.py` `render` and `counts`, and from `tools/onion_eval/signal_from_counts.py`)

1. Count mean per 25 bp bin: mu = core x tags x fragment length / 2.7e9, with tags limited by the
   run-type tag cap. For a single-end deduplicated library, mu is multiplied by the kept share of
   the deduplication model. 1e-6 is added.
2. Background rate lambda. ChIP-seq: the MACS2 rule on the control, max(genome background, r x
   control, r x 1 kb mean, r x 10 kb mean), with the "mixed" control (half the predicted control
   core, half the class-average training control). DNase-seq and ATAC-seq: max(genome background,
   10 kb mean of mu).
3. Signal = -log10 P(Poisson(lambda) > floor(mu)). This is the `plug_in` mode: the score of the
   mean. The Negative Binomial size of the core is used only in the deduplication step.

## Variants (all are paths that the renderer already holds; none has a fitted number)

| name | change against recipe v2 |
|---|---|
| `v2` | none (reference) |
| `exp` | mode `expectation`: the mean over k ~ NB(size, mu) of -log10 P(Poisson(lambda) > k) |
| `exp_pois` | the same with the size set to 1e4 (Poisson noise only); 3-seed mean only |
| `nocap` | no run-type tag cap (recorded tags) |
| `nocap_exp` | no tag cap and mode `expectation`; 3-seed mean only |
| `ctl_pred` | control "predicted" (ChIP-seq only) |
| `ctl_none` | control "none": MACS2 without control (ChIP-seq only) |
| `nodedup` | no deduplication step |
| `corrected` | the "corrected" processing with the tag cap |
| `seedmean` | 3-seed mean only: the mean of the three seeds' `v2` signals in place of the signal of the mean core |
| `seedmean_exp` | 3-seed mean only: the mean of the three seeds' `exp` signals (the integral over the predictive distribution, seeds as a mixture) |

Each is rendered for the model alone and for the blend with the 5-neighbor ridge at model share
0.25 (the blended core keeps the model's size). The `expectation` is computed with the renderer's
own function `nb_expected_neglog10p` on mu, lambda and size rounded to 0.5 %, 0.5 % and 1 % steps
on the log scale (tightened from 1 %, 1 %, 5 % before any job ran, because a unit test showed an
error of 6 % at the coarser steps); the job logs the error against the exact function on a sample.

## Reading rule

- Primary score of a variant = mean over the 45 experiments of log(mse of the variant / mse of
  `v2`), same source, same blend. Below 0 is better.
- Noise floor = the larger of (1) 2 x SD over the three seeds of "seed against 3-seed mean" for
  `v2`, and (2) 2 x SD over the three seeds of the variant's primary score. For a variant that
  exists only for the 3-seed mean, floor (1) is used.
- A variant **beats recipe v2** when, in the blend, the 3-seed-mean primary score is below minus
  the floor on all 45 experiments, and neither histone class (narrow, broad) is above plus its own
  floor. The model-alone result is reported beside it and does not decide.
- Peak height is described, not judged: the geometric mean by assay group of (top-1 % mean of the
  rendered signal) / (top-1 % mean of the measured signal), and of the whole-track mean ratio.
  A variant that raises the peak height and does not pass the rule above is not adopted, because
  the boards score squared error.
- Jensen gap = (top-1 % mean of `exp`) / (top-1 % mean of `v2`) and the same for the whole track,
  on the same core. The expectation "closes the gap" when the geometric mean top-1 % signal ratio
  of `exp` on the 45 experiments is inside 0.8 to 1.25.
- Count-against-signal contrast: count space = the core's count mean at the recorded processing
  (no tag cap) against the experiment's own count table; signal space = `v2` against the official
  signal track. Three ratios each: whole track, top 1 % (each side ranked by itself), and model /
  data in the bins that the model ranks in its top 1 % (count space only).
- Nothing is fitted on a validation experiment. No blind experiment is read. Validation is read
  once per variant.
