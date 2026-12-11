# Expected p-value render on validation (t406 E7): the gate failed, so there is no blind score

The rules and the derivation are in `PREREG.md`, committed before any score. Code: `tools/t406/expectedp.py`. Rebuild: `bash runall.sh`. Jobs: `JOBS.txt`. Written by the foreman from the builder's slip (the harness blocks builder writes of reports).

## Method

The model's NB(n, mu) sits on the extended count, which is the MACS2 treatment pileup. The fair render is g(mu) = -log10 P(Poisson(lambda) > floor(mu + eps)). The expected render is E[g(Y)] with Y ~ NB(n, mu + eps), summed over k from 0 until the remaining mass is at most 1e-10. lambda stays at its point value, so g is the fair conversion.

## Checks

- Plug-in against the stored fair raw track: max abs 0 on all 57 targets.
- Quadrature against the frozen `nb_expected_neglog10p` on 20,000 chr21 bins per target: max abs 4.06e-09.
- The largest k reached was 24,791. No NB size fell below the 1e-3 guard.

## Gate 1: NB calibration (report only)

The 43 sparse targets at their own covariates against the observed extended counts, 500,000 bins each, randomized PIT (probability integral transform) (`calib_summary.tsv`). Median coverage 0.489 / 0.886 against the nominal 0.50 / 0.90.

| class | targets | coverage 50 % | coverage 90 % |
|---|---|---|---|
| narrow histone | 23 | 0.489 | 0.885 |
| broad histone | 19 | 0.478 | 0.886 |
| accessibility | 1 | 0.502 | 0.895 |

The typical target is close to calibrated and slightly too narrow. Outliers: C12M16 (0.296 / 0.687) and C17M29 (0.391 / 0.778). Their PIT mass piles up in the top decile (0.410 and 0.276, against 0.10), so the observed counts sit above the NB. C32M08 and C27M24 show the same pattern. C24M25 piles up in the bottom decile (0.325).

## Gate 2 (pre-registered): fail

| condition | result | pass |
|---|---|---|
| (a) PE fold, mean raw R^2 gain, interval above 0 | -0.732 [-1.201, -0.299] (n 14) | no |
| (b) PE fold, median gwcorr difference, lower bound >= -0.005 | +0.0100 [+0.0068, +0.0137] | yes |
| (c) PE fold, median mse1obs not above fair's | 95.99 vs 93.31 | no |
| (d) sparse, not worse | raw R^2 -0.300 [-0.468, -0.148]; gwcorr +0.0011 [-0.0018, +0.0047]; mse1obs 56.32 vs 69.46 | no (raw R^2) |

The paired median mse1obs difference is -2.16 [-42.35, +2.99] on the fold, which does not resolve, and -3.37 [-10.24, -1.68] on the sparse set, a small gain. By class, broad marks lose more raw R^2 (fold -1.142 [-1.781, -0.455]; sparse -0.434 [-0.671, -0.218]) than narrow marks (fold -0.424 [-0.992, +0.010]; sparse -0.204 [-0.454, -0.009]). No blind score was run, and nothing was submitted on Nibi.

## Mechanism

Raw R^2 = r^2 - (s - r)^2 - offset, with s = sd(prediction) / sd(truth). The expected render raises s on 43 of 43 sparse targets and 14 of 14 fold targets, while r barely moves:

- C25M17: r 0.194 -> 0.206, s 0.48 -> 0.73, raw R^2 -0.105 -> -0.235.
- C25M22: s 3.03 -> 3.45.
- C25M32: s 1.36 -> 1.87; its offset also rises, 0.045 -> 0.798.

Where s > r, (s - r)^2 grows and raw R^2 falls. Only targets with s < r gain (C25M03, C25M26, C31M21, C31M26). The cause: g is convex above lambda, so E[g] > g(mu) at peaks and in heavy-tailed bins (Jensen's inequality). Also, the integrated NB is the model's distribution at the fair covariates (50 M, predicted control). The truth has its own depth, processing and observed control, so the added spread is not spread the truth shows. E[g(Y)] is squared-error-optimal only if the NB is the distribution of the scored truth, and here it is not. The gwcorr gain is real on the fold (+0.010, all 14 targets up) but small, and it does not resolve on the sparse set.

## Cost

17.4 CPU-h on Fir (`sacct -j 9911867,9911940,9911941 -X -P -o ElapsedRaw,AllocCPUS`, summed ElapsedRaw x AllocCPUS). The smoke took 549 s for one full-genome target; the median render took 389 s per target.
