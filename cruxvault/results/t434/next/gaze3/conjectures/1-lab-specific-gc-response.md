# Conjecture 1. The two largest labs have GC responses that differ, and sequence predicts the difference

Status: conjecture. All five conditions of the attack plan held on the confirmation chromosomes.

## Claim

After the fitted cross-cell average of an assay is removed, a track from the Ren lab correlates positively with GC content,
and a track from the Bernstein lab correlates negatively. The difference is present in the control tracks of the same labs.
The statistic is relative: the cross-cell average mixes the labs, so the data identify the difference between the labs, not the bias of each lab.
A model that knows the lab and reads the DNA can predict this component. The cross-cell average cannot.

## Evidence (10 kb blocks unless stated; fits on chr1)

| statistic | discovery (chr8 + chr21) | confirmation (chr10 + chr19) |
|---|---|---|
| correlation with GC content, Ren, 114 experiments | +0.326 +/- 0.026, 97 positive | +0.310 +/- 0.026, 93 positive |
| same, Bernstein, 81 experiments | -0.317 +/- 0.026, 6 positive | -0.285 +/- 0.026, 8 positive |
| same, by cell type: Ren 9 cell types, Bernstein 17 | 9 of 9 positive; 0 of 17 positive | 9 of 9 positive; 1 of 17 positive |
| difference between the labs over cell types (Welch test) | 0.715, t = 8.5, p = 2.2e-7 | 0.662, t = 8.4, p = 3.8e-7 |
| control tracks: Ren 21, Bernstein 17 | +0.39 +/- 0.12; -0.42 +/- 0.08 | +0.37 +/- 0.13; -0.39 +/- 0.08 |
| sequence predictor from other cell types of the same lab, 283 experiments | r = +0.215 +/- 0.016 | +0.204 +/- 0.016 |
| sequence predictor from other labs, 286 experiments | r = -0.216 +/- 0.017 | -0.203 +/- 0.017 |
| R2 gain at 1 kb from GC content added to the cross-cell average, 174 experiments | +0.088 +/- 0.009, 166 gain | +0.078 +/- 0.009, 166 gain |
| R2 gain at 1 kb from the experiment's own control added instead | +0.056 +/- 0.006 | +0.050 +/- 0.005 |

Other labs (Stamatoyannopoulos 55, Costello 28, Snyder 5 experiments) sit between the two: +0.02 to +0.07.
The threshold after correction for 6,299 looks is p < 7.9e-6. The cell-level lab difference passes it on both chromosome sets.

## Baseline and noise floor

- Under no lab effect the transfer correlations are 0. Same lab with another read length still transfers with a positive sign (discovery only; printed by a summary script, not in `numbers.json`).
- The all-lab cross-cell average has R2 0.41 at 1 kb (discovery). GC content adds 0.088. The average of other labs alone loses 0.091.
- With the experiment's own control in the fit, the lab difference is halved: Ren +0.15, Bernstein -0.11.
- With the other tracks of the same cell in the fit (the linear baseline), most of it is gone: same-lab transfer +0.043 +/- 0.012
  over 120 experiments, and +0.009 +/- 0.023 over the 44 validation experiments.
- With same-cell inputs, the pilot model's residual shows no lab-specific GC tilt (Ren -0.20 +/- 0.12, Bernstein +0.08 +/- 0.10; discovery).

## Attack

Written before the confirmation chromosomes were opened: `ATTACK.md`, lead 1. Results:
(1) depth: the lab coefficient is 0.63 +/- 0.04 with log depth in the fit; (2) read length: transfer holds across read lengths;
(3) assay mix: long-domain and narrow marks both show it in each lab; (4) cell type: the two cell types measured by both labs show both signs
(C02: +0.66 and -0.67; C17: +0.23 and -0.13).

## Limits

- Lab and cell-type set are confounded for all cell types except two. The control-track result argues for a library effect, but does not prove it.
- The cause is not identified. Candidates: PCR cycles, fragment size selection, sonication, sequencer model.
- The effect is large against the cross-cell average. It is small once same-cell tracks of the same lab are inputs.
- The test of the sparse-input case on the pilot model was inconclusive (11 and 6 experiments, weak model).

## Design choice this bears on

The model receives four experimental covariates per experiment. The production lab is not one of them.
Proposal: add the lab (or a learned per-experiment GC-response scalar, estimated from the experiment's control or from same-lab tracks)
to the output-side covariates, so that the decoder can apply a lab-specific sequence response. Expected gain: where few same-cell,
same-lab inputs exist (sparse cell types and the blind board). Expected gain near zero for dense cell types.
The first test: the full model on the validation set, input-thinned to 1 or 2 same-cell tracks, with and without the lab covariate;
report the level-matched GC tilt of the residual by lab.

## Fairness

Usable as model input. GC content comes from the hg38 sequence. The lab is recorded metadata of each experiment, including the blind ones.

## Code and numbers

`code/seqr2b.py`, `code/labavg.py`, `code/collect.py`. `numbers.json`: `*.seq_r2_10kb.gc_corr`, `*.seq_r2_10kb.transfer`, `*.lab_average`,
`discovery.level_matched.gc_tilt_by_lab|*`. Figures: `figs/gc_correlation_by_lab.png`, `figs/sequence_bias_transfer_by_lab.png`.
