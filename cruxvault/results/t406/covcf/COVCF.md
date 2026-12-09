# t406 CF: target-covariate counterfactual on the sparse validation set (h103)

Rebuild: `bash runall.sh`. Tool: `tools/t406/cf_predict.py`. Job body: `slurm/t406/submit_cf.sh`.

## Results

Pending. The jobs are in `JOBS.txt`. When they finish, `bash runall.sh` writes `cf_per_target.tsv` and `cf_summary.tsv` and prints the verdict line. Write the results here from those two files only.

## Design (fixed before any result)

- Model: run `runs_t401/rcp_combo_w2x_unet_ext/seed0`, tables `eic_v1_3`, sparse eval set `/scratch/mforooz/t406/sparse/evalset_sparse.json` (43 targets). The inputs do not change in any arm.
- Chromosomes: chr1, chr8 and chr21 in every arm.
- Arm A (original): the S1 prediction `/scratch/mforooz/t406/sparse/val_pred/t401_seed0_sparse/counts`. It is read, not re-predicted.
- Arm B (blind setup): four columns of the target's C' change. These are run type, read length, lab and platform. Each target gets the setup that every blind target of its class had in Nibi array 29501961 (`../covshift/covshift_targets.tsv`). Histone and ATAC-seq: paired-end, 100 bp, "Michael Snyder, Stanford", OBI:0002049. DNase-seq: paired-end, 76 bp, "John Stamatoyannopoulos, UW", OBI:0002049. The run's own `CovariateEncoder` encodes the values.
- Arm C (clamped): arm B's four values go through a clamp rule. A numeric value is clipped to the class training [min, max]. A categorical id that no training row of the class has is replaced by the class's most frequent training id. Ties go to the smallest id. Training rows are the rows with in_eic = train.
- Metrics per target and arm, on the bins that the scorer sees: `r_mu_obs` is the Pearson r of the predicted NB mean and the observed counts. `gwcorr_sub` is the Pearson r of the entry conversion of the mean and the validation truth. The conversion is plug-in, with the entry covariates and the observed control (`conversion.convert`).
- Statistics: paired bootstrap of B-A and C-A per target, median and 95 % interval, 10,000 resamples, seed 0 (`common.paired_bootstrap`).
- Verdict (h103): supports when B-A median `r_mu_obs` <= -0.10, B-A median `gwcorr_sub` <= -0.08 with the interval below 0, and the C-A `gwcorr_sub` interval includes 0 or is above 0. Refutes when the B-A `gwcorr_sub` interval includes 0. Else partial.

## Gates (runall.sh step 2, on the smoke: C09M20, chr21, arms A, B, C re-predicted)

1. The covariate echo (`/scratch/mforooz/t406/CF/smoke/echo/C09M20.tsv`) shows that arm B fed the model another read length and platform than arm A.
2. The re-predicted arm A matches the S1 file (r >= 0.999). This shows that arm A and the new arms come from the same code.
3. The projected cost is at most 250 CPU-h.

Smoke result (C09M20, chr21; job logs on Fir `/scratch/mforooz/t406/CF/logs`, ids in `JOBS.txt`). Gate 1 passed: arm B fed read length 100, run type 1, lab 5 and platform 19; arm C fed 83, 1, 2 and 11; arm A fed the original 36, 0, 2 and 11 (`smoke/echo/C09M20.tsv`). Gate 2 passed: the re-predicted A equals the S1 file (max abs difference 0, r 1.000000), and the recomputed entry equals the scored raw track (max abs 0). Gate 3 passed: the 4-CPU probe took 135.5 s for 2 arms on chr21; the projection is 78.3 CPU-h. One target is not evidence: the smoke values are a plumbing check only.

## Decisions and deviations

- Cost: the array uses 4 CPUs per task. The 8-CPU 3-arm smoke took 450.1 s on chr21, which projected over budget. The time limit is 2.5 x the projection plus 15 min (80 min).

- The DNase-seq target (C03M02, 1 of 43) gets the DNase-seq blind setup (76 bp, UW lab), not the Snyder lab and 100 bp. The brief named the histone setup, and "the blind setup of its class" governs.
- The clamp acts only on the four columns that arm B changes. Other out-of-range covariates (C03M02 donor, one platform) stay as in arm A.
- The C-A clause of the verdict uses `gwcorr_sub`. The C-A `r_mu_obs` is reported but not used in the verdict.
- Both ids are in the vocabulary: lab "Michael Snyder, Stanford" = 5, platform OBI:0002049 = 19 (`../covshift/covshift_targets.tsv`, blind rows). This is what the blind prediction got.
- The arms run with the kit's own code (`/project/def-maxwl/mforooz/onion_kit/T399`, read only), the code of the S1 prediction. The kit's `dataset.py` differs from this branch's.

## Not checked

- Seed noise: there is one model seed. The bootstrap over targets is the only noise estimate.

## Result (2026-12-08)

42 of 43 sparse validation targets scored. Shard 23 failed with StopIteration in the job lookup (its target is absent from the job list); it is left out.

| metric | original (A) | blind setup (B) | B - A, median [95% paired CI] | clamped (C) | C - A |
|---|---|---|---|---|---|
| r_mu_obs | 0.695 | 0.678 | -0.011 [-0.047, -0.001] | 0.662 | -0.006 [-0.031, 0.002] |
| gwcorr_sub | 0.549 | 0.507 | -0.009 [-0.025, -0.002] | 0.545 | -0.003 [-0.011, 0.005] |

Verdict: against h103. The blind setup lowers correlation by about 0.01, i.e. one tenth of the expected 0.08 to 0.10, and far below the blind gap (0.36 vs the 0.72 floor). The effect is real (interval excludes 0) but small. Cost 71.6 CPU-h.
