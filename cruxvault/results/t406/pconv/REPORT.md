# t406 F3: control prediction and the count-to-p-value conversion

Written by the foreman from the builder's return slip; every number is in the tables named. Validation only (sparse set, 42 ChIP-seq targets unless noted); never blind. Median paired difference [95 % CI], 10,000 bootstrap resamples, seed 0. Cost 56.2 CPU-h, 0 GPU-h (JOBS.txt). Array 9785825 ran out of memory at 8000M, was cancelled and rerun at 24000M as 9799874: never resubmit either. Gates: recomputed fair and floor tracks equal the stored raw tracks (max abs 0, 42 targets); streamed measures equal the frozen scorer to 1e-11; re-inferred base vs stored fair prediction r = 1.

## 1. The conversion (tools/t406, matches chip-seq-pipeline2 v2.2.2 and MACS2 2.2.4 source)

lambda = max(d T / gsize, r ctl_d, r ctl_1k, r ctl_10k), with r = T / C. Score = -log10 P(Poisson(lambda) > floor(raw treatment pileup)), pseudocount 0, whichever of treatment or control is larger. The predicted control gets the target's fair covariates (antibody, lab and others, at 50 M).

## 2. Oracle ladder: where the loss comes from (decomposition.tsv, ladder_summary_chip.tsv)

From observed treatment + observed control to predicted + predicted, gwcorr falls -0.320 [-0.369, -0.278]. The treatment accounts for -0.369; the control for -0.013 [-0.022, -0.005]. With a predicted treatment, swapping in the observed control does not help height: nmse -0.007 [-0.036, +0.049], mse1obs +1.2 [-1.5, +4.7], gwcorr -0.010 [-0.026, -0.002].

## 3. Depth grid (depth_grid_summary_all.tsv, depth_grid_summary_deep.tsv, tm/)

- 50 M at the class extsize is best or tied. At 50 M the predicted spread is 0.547 of the truth's, close to its correlation with the truth (0.541): the squared-error-optimal height.
- Each truth experiment's own depth does not help: mse1obs +2.2. The best validation depth is one constant.
- Depth >= 100 M worsens nmse; at 250 M +2.54 [+0.86, +9.02].
- Truth-matched setting (60 M, d 180 or 210, pileup rescaled) ties 50 M: gwcorr +0.000 [-0.002, +0.002], nmse +0.024 [-0.022, +0.145], mse1obs -1.0 [-6.0, +0.3].
- DNase-seq at 100 M with a 73 bp window ties 50 M on its 1 target (gwcorr 0.765 vs 0.766).
- The model's mean scales linearly with requested depth to about 3 %; peak heights grow faster than linear at 250 M.

## 4. Control quality (control_quality_summary.tsv, avg_controls.tsv)

- Predicted control vs observed: r 0.49 at 25 bp, 0.72 at 1 kb, 0.88 at 10 kb; mean 0.83 of observed; its lambda r 0.39.
- Mixed control (half predicted, half class-average training control, own cell left out): nmse -0.016 [-0.026, -0.007], mse -0.015 [-0.043, -0.008], gwcorr +0.002 [-0.004, +0.006].
- Control at control-typical covariates (chr21 only): nmse -0.015 [-0.028, -0.001].

## Recommendation

Keep 50 M at the class extsize and replace the predicted control with the mixed control. Both effects are small: the height loss comes from treatment correlation, not from the conversion.

## Not checked

One seed. Whether the validation truth was also made at 60 M. Re-inference arms cover chr21 only. Mixed control and control-typical control were not combined. The fairness of an observed control as a model input is rated unclear.
