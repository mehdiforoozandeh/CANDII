# NB-mode render: pre-registration (t406 E8)

Written 2026-12-11, before any job ran and before any score was read. PI approval 2026-12-11 ("Yes, test on validation"). Code: `tools/t406/moderender.py`. These rules do not change after a result.

## The arm

1. The model's output per 25 bp bin is NB(size n, mean mu) over the extended count, which the frozen conversion takes as the MACS2 treatment pileup at scale 1 (`../expectedp/PREREG.md`, derivation item 1).
2. The NB mode is floor((n - 1) mu / n) for n > 1, and 0 for n <= 1. The arm uses its smooth form, m = mu x max(0, 1 - 1/n). The shrink factor (1 - 1/n) is near 1 where n is large (near-Poisson bins) and small where the NB is overdispersed.
3. The arm "mode" feeds m to the existing count-to-p-value conversion in place of mu: g(m) = -log10 P(Poisson(lambda) > floor(kT m + eps)). Everything else is unchanged. For ChIP-seq, lambda comes from the control, and m does not enter it. For DNase-seq and ATAC-seq, lambda is the MACS2 max(lambda_bg, llocal mean of the treatment), and the treatment is kT m + eps, exactly as the conversion treats any treatment pileup.
4. No threshold and no tuned parameter.

## Pre-check

The plug-in recomputed by this code from mu (`expectedp.render_chrom` path: `lam_of`, `plugin_score`) equals the stored fair raw track, max abs <= 1e-4, on every target. If it fails, the gate verdict is `check_failed`.

## Validation gate

g is the fair conversion (kT = 1, predicted control), as in E7. The inputs are the E7 inputs: the seed-0 train-only fair predictions (`/scratch/mforooz/t406/FP/pred` for the 43 sparse targets, `/scratch/mforooz/t406/pefold/PF2/pred` for the 14 paired-end fold targets, groups mu and n) and the stored fair raw tracks of `val_t401_seed0_sparse_fair` and `pefold_pf0_seed0`. The arm "mode" = g_fair(m) is compared with fair = g_fair(mu) (the stored fair raw track). It passes only if all of these hold:

(a) on the paired-end fold (14 targets), the mean raw R^2 gain over fair has a paired-bootstrap 95 % interval above 0 (10,000 resamples, seed 0);
(b) on the paired-end fold, the median gwcorr difference has its lower bound at or above -0.005;
(c) on the paired-end fold, the median mse1obs is not higher than fair's;
(d) on the sparse set (43 targets), the arm is not worse: the mean raw R^2 gain >= 0, the median gwcorr difference has its lower bound >= -0.005, and the median mse1obs is not higher than fair's.

The gate code is `expectedp.gate`, with the arm name "mode".

## Report-only diagnostics (they do not gate)

1. Raw R^2 decomposition: raw R^2 = r^2 - (s - r)^2 - offset, with s = sd(prediction) / sd(truth). Per set and arm: the median r, s and offset, and the count of targets where s falls (`val_decomp.tsv`).
2. Does the mode spare peaks? Per target, on the scorer's bins (blacklist deleted, aligned to the truth), peak bins are the top 1 % of the observed truth signal (by rank, ceil(0.01 N) bins); the rest are background bins. For each group: the 10 %, 50 % and 90 % points of n, the mean shrink factor max(0, 1 - 1/n), the fraction of bins with n <= 1, and sum(m) / sum(mu). Per target in `ncheck_per_target.tsv`; per set and assay class (medians over targets) in `ncheck_summary.tsv`.

## Blind (only if the gate passes)

Input: the E6 per-seed fair blind predictions of the final model (Nibi `/scratch/mforooz/t406/E6/pred_s{0,1,2}/counts/<track>.h5`, groups mu and n). Per bin and per seed, m_s = mu_s x max(0, 1 - 1/n_s), in float64. Then the arithmetic mean over the 3 seeds, stored as the E6 seed average stores mu (float16, clipped to [0, 65504]). Then the same truth-matched render and mixed control as the E6 entry (`truthmatched run` with the E6 fair covariates `/scratch/mforooz/t406/E6/cov_fair.tsv`, the E6 seed-mean predicted control, the E5 class-average control `/scratch/mforooz/t406/E5/avg_sum.h5`). The entry's covariates file is a copy of the E6 entry's. The new entry is `/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched_mode`. It is scored once on MOESM2 and MOESM4, raw.

"Helps" means the board position (scope `all_published`) improves against the E6 entry `/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched` on at least one board and gets worse on neither. There is one blind score, and it is reported either way. The blind step starts only when the E6 seed predictions show 51 tracks per seed and the E6 seed-mean control is written for all 51 tracks. The blind step re-renders existing predictions; it runs no prediction, so it needs no new FREEZE.md entry.

## Cost rule

The render is timed on one track first (a smoke task). If the projection for the 57 validation targets exceeds 10 hours of wall time or 80 CPU-h, validation runs on chr21 only, and the report says so.
