# t412: version-4 and version-5 Average-biology synthetic sets vs the label-only control (fast loop)

Selector: median per-target difference in `r_mu_obs` (mode F), seed-averaged per target, 95%
bootstrap interval over targets (`tools/t412/fastloop/paired.py`). Hold-out = paired-end fold
(14 targets); val = sparse validation (43 targets). Share 0.1: 6 synthetic cells of 57 training
cells, realized window share 0.1053 (both arms). New arms have 3 seeds; both baselines have 6.

| arm | hold-out vs original_aug | hold-out vs label-only | val vs original_aug | val vs label-only |
|---|---|---|---|---|
| v4avg, share 0.1 | +0.0051 [-0.0151, +0.0347] 7/14 | -0.0134 [-0.0475, -0.0001] 4/14 | -0.0188 [-0.0314, -0.0036] 13/43 | -0.0137 [-0.0292, -0.0099] 12/43 |
| v5avg, share 0.1 | -0.0207 [-0.0329, +0.0011] 4/14 | -0.0414 [-0.0716, -0.0215] 2/14 | -0.0053 [-0.0144, +0.0036] 17/43 | -0.0041 [-0.0113, +0.0097] 21/43 |
| label-only control (reference) | +0.0318 [+0.0194, +0.0429] 14/14 | - | -0.0027 [-0.0086, +0.0015] 21/43 | - |

Seed noise: the original_aug hold-out median ranges 0.052 across 3 seeds (DECISIONS 2026-12-09),
so single-arm 3-seed effects under about 0.03 are inside seed noise; the paired intervals above
are the test.

Verdict (two-selector rule against the label-only control): neither arm passes. Both lose to
the label-only control on the hold-out (v4avg CI upper bound -0.0001, v5avg -0.0215), and v4avg
also loses 0.014 on val; the Average-based simulated signal adds nothing over relabelled real rows.

## Provenance (Solar, cs-venus-03)

- Code: generation, merge and training ran /project/compbio-lab/mfa76/t412/code_v5 (VERSION
  e7e63c70); the job scripts came from code_v5_c11 (this branch, `CODE` env var).
- Sets: /project/compbio-lab/mfa76/t412/synth/{v4avg, v5avg}. Settings as v3_anchored (seed 0,
  2 views, 3 extra assays, no arms) with BIOLOGY=average, the fold-free xpe Average and features;
  v4avg = priors_calibrated_v3_anchored.json, v5avg = priors_covfx_v5.json (mapq "calibrated").
  N_CELLS=8, not 32: plan_cells draws cells from one sequential stream and each cell has its own
  seed, so the first 8 cells equal those of a 32-cell run; the merge uses the first 6. The
  decoded content (CONTENT_SHA256.tsv, 528 rows) equals the 8-cell realism sets v4_small and
  v5_small exactly. Gate skipped (COVPRIORS unset), synthetic Average skipped (AVERAGE=0).
- Jobs: generation 513165 (v4avg), 513166 (v5avg); merge 513180, 513184; training
  v4avg seeds 0-2 513181-513183, v5avg seeds 0-2 513185-513187 (all --skip-headline).
- Tables: /project/compbio-lab/mfa76/t412/data/arms/{v4avg,v5avg}__real_aug_syn_f0.1.
