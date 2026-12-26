# Conjecture 2. With no same-cell inputs, the pilot model uses its DNA input to remove the lab-specific GC response

Status: conjecture. All three conditions of the attack plan held on the confirmation chromosomes. One condition held exactly at its threshold.

## Claim

Conjecture 1 says that the Ren and Bernstein libraries respond to GC content with opposite relative signs. When the pilot model predicts a
validation experiment from no same-cell tracks, its residual shows no such lab difference, as long as the DNA input is intact. With the DNA
replaced by N, the lab difference appears in the residual with the signs of conjecture 1. Proposed mechanism, not tested: the model's experimental
covariates track the lab, and the DNA gives the GC content.
This is the one place where the DNA input was seen to do work.

## Evidence

GC tilt of an experiment = log(observed counts / predicted counts) in bins with 1 kb GC above 0.52, minus the same in bins with GC below 0.40.
Values are means over experiments with standard errors.

| statistic (pilot model, validation experiments) | discovery (chr8 + chr21) | confirmation (chr10 + chr19) |
|---|---|---|
| experiments: all; Ren; Bernstein | 45; 23; 12 | 45; 23; 12 |
| full inputs: GC tilt, Ren minus Bernstein | -0.23 +/- 0.16 | -0.21 +/- 0.14 |
| no same-cell inputs, with DNA: Ren minus Bernstein | -0.19 +/- 0.18 | -0.23 +/- 0.17 |
| no same-cell inputs, DNA replaced by N: Ren | +0.58 +/- 0.14, 17 positive | +0.55 +/- 0.13, 18 positive |
| no same-cell inputs, DNA replaced by N: Bernstein | -0.40 +/- 0.15, 3 positive | -0.30 +/- 0.13, 4 positive |
| no same-cell inputs, DNA replaced by N: Ren minus Bernstein | +0.98 +/- 0.21 | +0.85 +/- 0.18 |
| error change from removing DNA, no same-cell inputs | median +4.4%, mean +16.5% +/- 6.2%, worse in 31 of 45 | median +4.0%, mean +10.9% +/- 5.1%, worse in 27 of 45 |
| error change from removing the same-cell inputs, DNA kept | median +6.3%, worse in 27 of 45 | median +4.4%, worse in 28 of 45 |

## Baseline and noise floor

- With DNA, the lab difference is -0.19 +/- 0.18 (discovery) and -0.23 +/- 0.17 (confirmation): no difference.
- Without DNA the difference is 4.7 standard errors from 0 on each chromosome set. Under a normal approximation this passes the corrected
  threshold (p < 7.9e-6). With 23 and 12 experiments a t-test does not pass it. The two chromosome sets use the same experiments, so they are not two independent tests.
- With full inputs and DNA, the pilot model's residual has no lab difference either (conjecture 1, level-matched: Ren -0.20 +/- 0.12, Bernstein +0.08 +/- 0.10).

## Attack

`ATTACK.md`, lead 7 (third wave). The first decision, taken on a partial run of 17 experiments, was to drop this test. The complete discovery run reversed it;
the text of the reversal and the three conditions were committed before the confirmation job was submitted.
(1) Without DNA the lab difference is above +0.4 and its interval excludes 0: +0.85, interval +0.50 to +1.20. Held.
(2) With DNA the interval includes 0. Held.
(3) Removing DNA raises the error in at least 60% of experiments: 27 of 45, exactly 60%. Held at the threshold.

## Limits

- The GC tilt here is not matched for predicted level. A level effect that differs by lab could contribute.
- The pilot model is weak: removing every same-cell input raises its error by a median of only 4% to 6%. The full model can behave differently.
- The covariates-track-the-lab step was not tested. The test would be to swap the covariates of a Ren experiment for those of a Bernstein experiment.
- Depth and read length differ between the labs, so the correction could be a depth-specific response, not a lab-specific one.

## Design choice this bears on

(1) Judge every change to the DNA pathway on input-thinned validation and on the blind board, where same-cell inputs are few. On dense inputs the DNA input
shows no effect (conjecture 3), and that is not evidence against it.
(2) The work the DNA input does here needs GC content, not motifs. GC content and mappability alone reach 0.40 of the 0.48 R2 that all sequence features reach
on a track at 10 kb. A cheap alternative to test: feed GC, CpG and mappability tracks at 2 or 3 scales in place of, or next to, the convolutional DNA encoder.
(3) Give the decoder the lab directly (conjecture 1), so that the correction does not depend on covariates that happen to track the lab.

## Fairness

Usable. Sequence-derived inputs and recorded experiment metadata only.

## Code and numbers

`code/thin.py` (adapted from `code/dna_abl.py`), `code/collect.py`. `numbers.json`: `discovery.input_thinning`, `confirmation.input_thinning`,
`feature_groups_median_r2`.
