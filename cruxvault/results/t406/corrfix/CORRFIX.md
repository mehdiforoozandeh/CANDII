# t406 E1: three re-scoring-only correlation leads against the fair protocol

Tool: `tools/t406/corrfix.py` (its docstring holds the rules). Rebuild: `bash runall.sh`. Jobs: `JOBS.txt` (Fir smoke 9679603 and array 9680663, 8.77 CPU-h measured by `sacct` ElapsedRaw x AllocCPUS). The rules, the gate and the job code were committed (af051ee2) before the first job was submitted. No model was trained, no prediction was made, and no blind file was opened. Every number below comes from a table in this folder.

## Sets and baseline

- **Sparse set**: the 43 sparse validation targets, predicted by the t401 seed-0 model under the fair protocol (`../fair/FAIR.md`), scored genome-wide against the official validation truth.
- **PE fold**: the 14 scored targets of the paired-end hold-out fold, predicted out of fold by the fold-0 model under the fair protocol (`../pefold_run/PROXY.md`), scored genome-wide against the official EIC bigWig. 12 targets are training experiments; C25M21 and C25M26 are validation experiments.
- **Baseline**: the stored fair-protocol raw track, unchanged. `baseline_check.tsv`: our median baseline gwcorr was 0.5464 on the sparse set (the fair table gives 0.5463; largest per-target difference 2.1e-4) and 0.4607 on the PE fold (identical to the PF2 rows). The 0.556 of the brief is the median of the earlier S1 entry, not of the fair protocol. The k = 1 recomputation of the conversion matched the stored raw tracks exactly (largest absolute difference 0, `corrfix_checks.tsv`).

## Gate (fixed before any job)

An arm **passes** when, against the baseline, the 95 % paired-bootstrap interval (10,000 resamples, seed 0) of the median per-target gwcorr difference is above 0 on the sparse set AND its lower bound is at or above -0.005 on the PE fold. It is **partial** when one of the two holds, and **fails** when neither holds. The intervals cover the sampling of targets only. Each model has one seed, so seed noise is not measured.

## Arm settings (fixed before any job)

1. **Mean-scale conversion fix**: convert k x (mu + 1e-6) instead of (mu + 1e-6) with the plug-in -log10 p. The per-class k came from the earlier validation conversion table (`../conversion/variants_val.tsv`, S1 entry): the k in {1, 2, 4} with the largest class median gain. That gave broad histone k = 4 (+0.025 there), narrow histone k = 2 (+0.008), and DNase-seq k = 1 (one target only). That table holds the same 43 sparse targets, so k was chosen in-sample for the sparse set. Its sparse results are not independent of the choice. Only the PE fold tests the choice out of sample. Truth: official.
2. **Quantile-normalized entry**: the raw track quantile-normalized to the assay's training reference (`pavg/<assay>/qref.npy`, the mean sorted official training bigWig values outside the fold), against the raw track. Both are scored against the normalized-truth analog. PE fold: the fold's pinned analog (single-end view, floor conversion, quantile-normalized). Sparse set: the official validation truth quantile-normalized to the same reference. Max's peak-split references, which the blind MOESM4 entry used, exist for 7 blind assays only, so they were not used.
3. **Peak-height recalibration**: one monotone map per assay class, picked from {power 0.5, 0.75, 1.5, 2; clip at the track's own 99th, 99.9th, 99.99th percentile} by the largest median gwcorr gain over training tracks only. The training tracks are the 12 PE fold targets that are training experiments (6 broad, 6 narrow), predicted out of fold. For a PE fold target, the target itself was left out of its fit. DNase-seq has no training fit track, so it keeps the identity. The picks were power 0.5 for broad histone and clip at the 99.99th percentile for narrow histone, on every target of both sets (`recal_selection.tsv`). Truth: official.

## Verdicts

From `arm_verdicts.tsv` (median gwcorr difference, arm minus baseline, with the 95 % interval):

| arm | sparse set (n 43) | PE fold (n 14) | sparse holds | PE fold holds | verdict |
|---|---|---|---|---|---|
| mean-scale conversion fix | +0.0020 [-0.0032, +0.0127] | +0.0159 [+0.0055, +0.0211] | no | yes | partial |
| quantile-normalized entry | +0.0064 [+0.0018, +0.0108] | -0.0041 [-0.0088, +0.0085] | yes | no | partial |
| peak-height recalibration | -0.0010 [-0.0035, 0.0000] | +0.0005 [+0.0001, +0.0169] | no | yes | partial |

No arm passed. All three are partial.

## Arm 1: mean-scale conversion fix (official truth)

From `arm_effects.tsv`. MSE and top1_ratio are differences in the same direction (arm minus baseline).

| set | class | n | gwcorr | MSE | top1_ratio |
|---|---|---|---|---|---|
| sparse | all | 43 | +0.0020 [-0.0032, +0.0127] | +13.1 [+2.0, +20.9] | +1.84 [+0.92, +2.25] |
| sparse | broad histone | 19 | +0.0181 [+0.0019, +0.0332] | +49.2 [+24.7, +69.0] | +2.98 [+2.53, +4.11] |
| sparse | narrow histone | 23 | -0.0019 [-0.0089, +0.0112] | +1.40 [+0.47, +3.37] | +0.68 [+0.65, +1.10] |
| sparse | DNase-seq | 1 | 0 (k = 1) | 0 | 0 |
| PE fold | all | 14 | +0.0159 [+0.0055, +0.0211] | +15.9 [+2.7, +89.5] | +1.90 [+0.65, +5.24] |
| PE fold | broad histone | 6 | +0.0197 [+0.0113, +0.0326] | +96.6 [+49.6, +315.9] | +5.81 [+2.07, +10.77] |
| PE fold | narrow histone | 8 | +0.0056 [-0.0163, +0.0272] | +2.74 [-0.05, +14.73] | +0.65 [+0.58, +2.18] |

The broad-histone gain had an interval above 0 on both sets. The sparse gain is in-sample, because k was picked on the same 43 targets. The out-of-sample support is the PE fold only (n 6). The narrow-histone k = 2 gave nothing on the sparse set, and it diluted the overall sparse effect below the gate. The fix raised MSE by a large amount, because it inflates the peak heights in -log10 p units (top1_ratio rose by 3 to 6 on broad marks). `variant_effects.tsv` gives k = 2 and k = 4 for every class: on the sparse set, k = 4 on narrow marks was -0.0110 [-0.0253, +0.0128].

## Arm 2: quantile-normalized entry (normalized-truth analog)

| set | class | n | gwcorr | MSE | top1_ratio |
|---|---|---|---|---|---|
| sparse | all | 43 | +0.0064 [+0.0018, +0.0108] | +0.070 [-0.019, +0.175] | +0.25 [+0.19, +0.36] |
| sparse | broad histone | 19 | +0.0049 [-0.0104, +0.0090] | +0.107 [+0.070, +0.498] | +0.15 [+0.09, +0.18] |
| sparse | narrow histone | 23 | +0.0081 [-0.0068, +0.0133] | -0.069 [-0.919, +0.175] | +0.47 [+0.35, +0.54] |
| sparse | DNase-seq | 1 | +0.098 | -52.3 | +0.70 |
| PE fold | all | 14 | -0.0041 [-0.0088, +0.0085] | +0.145 [-0.002, +1.297] | +0.29 [+0.06, +0.45] |
| PE fold | broad histone | 6 | -0.0056 [-0.0361, -0.0005] | +0.048 [-1.070, +0.925] | +0.03 [-0.23, +0.15] |
| PE fold | narrow histone | 8 | +0.0054 [-0.0109, +0.0173] | +0.584 [-0.051, +4.654] | +0.44 [+0.30, +0.53] |

On validation, our quantile normalization did not cost correlation against the normalized-truth analog. It gained +0.006 on the sparse set, and it was flat on the PE fold, where its lower bound (-0.0088) missed the -0.005 limit. The blind observation (raw better by +0.016 on MOESM4) did not reproduce on validation. The sparse-set analog is a quantile-normalized official truth, not the organizers' peak-aware normalization, so this test is close to, not equal to, MOESM4.

## Arm 3: peak-height recalibration (official truth)

| set | class | n | map | gwcorr | MSE | top1_ratio |
|---|---|---|---|---|---|---|
| sparse | all | 43 | | -0.0010 [-0.0035, 0.0000] | -0.0002 [-0.0146, +0.0035] | -0.003 [-0.028, -0.002] |
| sparse | broad histone | 19 | power 0.5 | -0.0181 [-0.0419, +0.0348] | -0.071 [-0.221, -0.025] | -0.17 [-0.22, -0.07] |
| sparse | narrow histone | 23 | clip 99.99 | -0.0010 [-0.0022, -0.0001] | +0.002 [-0.0002, +0.013] | -0.002 [-0.002, -0.001] |
| sparse | DNase-seq | 1 | identity | 0 | 0 | 0 |
| PE fold | all | 14 | | +0.0005 [+0.0001, +0.0169] | -0.024 [-0.151, +0.005] | -0.004 [-0.170, -0.002] |
| PE fold | broad histone | 6 | power 0.5 | +0.0304 [-0.0098, +0.0342] | -0.249 [-2.259, -0.063] | -0.23 [-0.91, -0.03] |
| PE fold | narrow histone | 8 | clip 99.99 | +0.0003 [-0.0029, +0.0005] | -0.0001 [-0.014, +0.072] | -0.002 [-0.004, -0.001] |

The training fit picked maps that lower the peaks (power 0.5 for broad marks), not maps that raise them. Every peak-raising map lost on both sets: power 1.5 gave -0.0312 [-0.0558, -0.0129] on the sparse set and -0.0453 [-0.0608, -0.0299] on the PE fold (`variant_effects.tsv`). The broad-mark power 0.5 map gained on the PE fold and lost on the sparse set, with both intervals across 0.

## What passed, and its settings

No arm passed the gate. The one lead for the next round is the mean-scale conversion fix with k = 4 on broad histone marks only. Its out-of-sample support is the PE fold: +0.0197 [+0.0113, +0.0326], n 6. Its sparse broad-histone gain (+0.0181 [+0.0019, +0.0332], n 19) is in-sample, because k was picked on those targets, so it is not independent support. A broad-only arm was not part of the fixed gate. It needs its own gate before adoption, and its MSE cost (+49 on sparse broad targets) must be weighed against the scorer's MSE measures.

## Not checked

- Seed noise: each model has one seed.
- The peak-aware quantile normalization of the blind MOESM4 entry (Max's references cover 7 blind assays only).
- Out-of-fold predictions of training tracks beyond the 12 PE fold targets; the recalibration fit rests on 6 broad and 6 narrow tracks.
- gwspear and the top-1 % MSE measures of the scorer; this round reports gwcorr, MSE and top1_ratio only.
