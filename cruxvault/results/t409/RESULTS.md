---
title: cross-cell-type context for miniCANDI, first pass (chr1, chr8, chr21)
task: t409
date: 2026-12-10
---

# Cross-cell-type context for miniCANDI: first pass

## Setup

- **Question.** Does the same assay in other training cell types, at the same position, raise miniCANDI's genome-wide correlation on validation targets? Where should it enter: early, intermediate or late?
- **Models.** All attention models and the control fine-tune from t401 seed 0 for 40,000 windows at lr 3e-4, on the eic_v1_3_2 tables (control-filtered, PI 2026-12-08). The control is the same fine-tune with no cross-cell input. Cross-cell inputs come from K = 8 neighbor cells, chosen by one of two pools:
  - *empirical*: ranked by the mean chr21 Pearson r of the cell's visible input assays;
  - *ontology*: cells that share an ENCODE organ slim come first, ranked by slim Jaccard; the empirical order fills the rest.
- **Arms.**
  - *Late*: a ChromImpute-like ridge regression (tools/t406/xcell_regress.py), rescaled to 50 M reads and blended at equal weight in log1p with the control's prediction.
  - *Early*: attention over the K neighbor tracks that replaces the Average input channel; it starts uniform.
  - *Intermediate*: cross-attention from the U-Net bottleneck to neighbor tokens, added through a per-channel gate that starts at zero.
- **Judging.** The EIC-fair protocol on the validation board: class-typical target covariates, 50 M depth, the predicted control, the class-median fragment length, MOESM4 conversion, and gwcorr on chr1, chr8 and chr21 (score3 score-fair). The sparse set has 43 targets with thinned inputs; the dense set has the same 43 targets with every training input. The statistic is the median per-target delta against the control, with a paired-bootstrap 95% interval.
- **Noise floor.** A second control fine-tune, seed 1 (same initialization, another window order), sparse set only.

## Results

Median per-target delta in gwcorr against the seed-0 control (95% interval; targets up of n). Source: `compare/*.tsv`.

| model | sparse | dense |
|---|---|---|
| control seed 1 (noise floor) | −0.0018 (−0.0036, −0.0000); 15/43 | not run |
| late, empirical | +0.0106 (−0.0040, +0.0186); 25/41 | not applicable |
| late, ontology | **+0.0129 (+0.0004, +0.0331)**; 27/41 | not applicable |
| early, empirical | +0.0012 (−0.0075, +0.0061); 23/43 | −0.0003 (−0.0019, +0.0027); 19/43 |
| early, ontology | +0.0034 (−0.0025, +0.0096); 24/43 | **+0.0035 (+0.0004, +0.0090)**; 28/43 |
| intermediate, empirical | −0.0000 (−0.0001, +0.0000) | +0.0000 (−0.0000, +0.0001) |
| intermediate, ontology | +0.0000 (−0.0000, +0.0001) | +0.0000 (+0.0000, +0.0002) |

Spread of the per-target sparse deltas (standard deviation; targets beyond ±0.02):

| model | sd | > +0.02 | < −0.02 |
|---|---|---|---|
| control seed 1 | 0.0075 | 0 | 1 |
| early, empirical | 0.0245 | 7 | 8 |
| early, ontology | 0.0228 | 10 | 6 |
| late, empirical | 0.0458 | 14 | 10 |
| late, ontology | 0.0450 | 18 | 8 |

## Reading

- **Seed noise.** Between two seeds, the median moves by about 0.002 and single targets by about 0.0075 (sd). Each cross-cell arm moves single targets 3 to 6 times more than seed noise, in both directions. So the arms change predictions a lot, but their net median gain is small.
- **Late fusion.** This arm has the largest gain. With the ontology pool, the interval clears 0, just barely; with the empirical pool, the interval includes 0. The late arm covers 41 targets. The regression cannot fit two targets:
  - C25M26: tracks.tsv and the sparse assignment name different measurements;
  - C45M22: no training cell has H3K4me3 and a kept assay.
- **Early fusion.** The gains are small. Only the ontology pool on the dense set clears 0, at +0.0035, about twice the seed floor's median shift.
- **Intermediate fusion.** This arm did not train. Its gate ended at an absolute maximum of 0.0075 (empirical) and 0.0086 (ontology), from a zero start. So this arm equals the control by construction. Its null comes from the training budget and says nothing about the value of cross-cell context.
- **Ontology against empirical.** The ontology pool scored higher than the empirical pool in both arms that trained.

## Limits

- Three chromosomes only; one seed per arm; the seed floor covers the sparse set only.
- The late arm is blended at a fixed weight of 0.5, which was not tuned.
- The hypotheses named eic_v1_3_1. eic_v1_3_2 differs from it only by 9 uncited ChIP controls; no target or training base view changed.
- The 9-histone thinning subset named in one expectation was not tested separately.
- No blind-board score was computed.
