# What was tried before 2026-12-10

## Planted-biology generator (versions 1 to 3, 2026-12-08 to 12-09)

The first generator invented its own biology on the real DNA: genes, enhancers, Polycomb and
heterochromatin domains, 32 synthetic cell types, then a signal per assay as a weighted sum of
chromatin-state fields. Covariate effects measured on EIC training rows (read length,
single-end vs paired-end, lab, GC, depth, extension) were then applied, and counts were drawn
from a negative binomial. Version 3 added broad-mark domains and a per-assay GC slope.
"Anchored" sets placed the planted elements at positions where the training Average has
signal. Spec: `tools/t412/SYNTHGEN.md`.

Limit: the DNA-to-signal relation held only GC, CpG and repeats, with no motifs. This is why the
PI moved the design to the average-transform generator (`GENERATOR.md`).

## First ablation (fast loop, 3 seeds per arm, results/t412_ablation1)

Median per-target change of `r_mu_obs` against original + augmented, 95% interval:

| arm | hold-out (14) | validation (43) |
|---|---|---|
| + anchored synthetic, share 0.386 | +0.032 [+0.014, +0.045] | -0.014 [-0.024, -0.004] |
| + anchored label-only, share 0.386 | +0.023 [-0.006, +0.060] | -0.005 [-0.013, +0.012] |
| + unanchored synthetic, share 0.386 | +0.020 [-0.005, +0.036] | -0.009 [-0.017, +0.001] |
| + anchored synthetic, share 0.25 | +0.035 [+0.001, +0.051] | -0.004 [-0.010, +0.005] |
| + anchored synthetic, share 0.105 | +0.034 [+0.025, +0.044] | -0.005 [-0.011, +0.004] |
| original only (no augmentation) | +0.022 [-0.021, +0.047] | -0.002 [-0.014, +0.003] |
| synthetic only | -0.068 [-0.126, -0.044] | -0.037 [-0.057, -0.008] |

Reading: synthetic data anchored to the Average helped the paired-end fold, and a share of
about 0.1 kept validation within its bar. At share 0.386 the shaped set did not beat its
label-only control. The gain may come from the Average positions, not from the modeled
covariate effects. This pointed toward the Average as the ground truth.
