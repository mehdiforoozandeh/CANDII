---
title: cross-cell-type context for miniCANDI, close-out
task: t409
date: 2026-12-12
---

# Cross-cell-type context for miniCANDI: close-out

## What was tested

Where the same assay in other training cell types, at the same position, should join miniCANDI. There were three entry points: (1) late fusion, i.e. a ChromImpute-like ridge regression blended in log1p with miniCANDI's prediction; (2) early fusion, i.e. attention over neighbor tracks in place of the Average input channel; (3) intermediate fusion, i.e. cross-attention at the U-Net bottleneck. Neighbor pools were empirical, ontology, and (as a control) random. All runs used the EIC-fair protocol on the validation board, pilot chromosomes chr1, chr8 and chr21 only. The statistic is the median per-target gwcorr delta against a matched no-cross-cell control, with a paired-bootstrap 95% interval. The seed noise floor is -0.0018 (-0.0036, -0.0000).

## Results

- **Late fusion: a real gain at pilot scale** (41 of 43 sparse targets; the regression cannot fit 2).
  - The neighbors' own share was +0.0119 (+0.0048, +0.0176), 30/41 up (`../t410/`).
  - The best miniCANDI weight was 0.625: +0.0174 (+0.0046, +0.0261) in-sample. With the weight picked on the other two chromosomes, the held-out gain was +0.0117 to +0.0140 per chromosome; 2 of 3 intervals touch 0 (`../t411/loco/`).
  - Similar neighbors beat random ones by +0.0111 (+0.0047, +0.0152). Random neighbors add nothing over no neighbors (-0.0003). The ontology and empirical pools tie (`../t411/`).
  - The neighbor test replicated on a seed-1 control: +0.0116 (+0.0046, +0.0151) (`../t433/`).
- **Early fusion: small, mostly inside noise.** The only interval clear of 0 was ontology on the dense set, +0.0035 (+0.0004, +0.0090). No further runs are planned.
- **Intermediate fusion: not trained.** The zero-started gate got no gradient (absmax 0.0075 and 0.0086), so the arm equalled the control by construction. The fix (`cross_cell_mid_start = "out"`: zero output projection, gate at 1) is committed and tested.

Findings: f450, f451, f452 (first pass); f453, f454, f455 (late fusion). All are on the h120, h121 and h122 hypotheses under q105.

## PI rulings

- 2026-12-11: exploratory stage, pilot chromosomes only. Genome-wide runs come only after the PI ends the exploratory stage.
- 2026-12-11: the genome-wide late-fusion run was cancelled.
- "Stay pilot, next idea": no genome-wide confirmation for now.
- "Wait for blind score": the intermediate-fusion retrain stays held until the EIC final-model blind score; the PI decides it then.
- No blind scoring on this branch.

## Running

Nothing is running. No job from this task is queued on Fir or Nibi. Every job id is in `DECISIONS.md`; never resubmit one.

## Next step

- Open task t431, on hold: the intermediate-fusion retrain. Script `slurm/t409/submit_mid_retrain.sh` (not submitted), about 470 core-hours and about 5 h wall time. On the PI's yes: push the kit (`bash tools/onion_kit/push_kit.sh --cluster fir T409`), run the script on Fir, then compare against the control and record a finding on h122.
- Open task t432, on hold: genome-wide confirmation of late fusion at a frozen weight (0.5 to 0.625), after the PI ends the exploratory stage.

Branch `exp/t409-cross-cell-context`, PR 85, stacked on PR 82 (`implementation/t406-corr-gap`).
