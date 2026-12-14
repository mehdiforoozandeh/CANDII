# Fork 4: corrected processing, raw (default ceiling and rho) (default) against corrected processing plus quantile normalization to the assay reference

Written by `tools.t434.arms collect` (C15). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).

**Verdict: keep (keep default).**

| metric | default | arm | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.2557 [0.2046, 0.3063] | 0.2999 [0.2004, 0.3992] | 0.0442 [-0.0222, 0.1125] |
| gwcorr_median | 0.6435 [0.5610, 0.7515] | 0.6127 [0.5184, 0.7544] | -0.0308 [-0.0456, 0.0505] |
| mse1obs_median | 76.8307 [38.4611, 204.1660] | 65.1648 [25.5996, 132.2128] | -11.6659 [-96.4893, -9.6024] |
| s_median | 0.2751 [0.2274, 0.2995] | 0.9999 [0.9996, 1.0000] | 0.7248 [0.7004, 0.7726] |
| raw_r2_mean | 0.2557 [0.2046, 0.3063] | 0.2215 [0.0889, 0.3448] | -0.0342 [-0.1245, 0.0502] |

Seed noise: not measured for this fork (no per-seed render of its rendering).

Truth: the normalized-truth analog of MOESM4 on validation. Each experiment's single-end deduplicated store counts (pooled `se` view, else the single-end deduplicated target row) through the floor conversion with the observed control, blacklist deleted, quantile-normalized to the assay reference of t406 PF1b (`pavg/<assay>/qref.npy`, genome-wide). The quantile normalization (of the truth and of the arm) runs on the chr1, chr8 and chr21 bins only, while the organizers normalize the genome-wide track; the rank of a bin within 3 chromosomes is not its genome-wide rank. The prediction is rendered at the corrected processing (single-end, deduplicated, 30 M reads; 50 M DNase-seq); the arm applies the same quantile normalization (`tools.t406.pe_truth.qnorm`, the scorer's qn route) to the capped render; no shrink after it. The fork 4 skip rule is a blind-board rule and is not read here.

Blind looks so far: 30
