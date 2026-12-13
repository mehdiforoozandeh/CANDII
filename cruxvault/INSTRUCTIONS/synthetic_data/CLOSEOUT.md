# t412 synthetic training data: close-out (2026-12-12)

The session closed on a PI request (main integration). Branch `exp/t412-synthetic-data`, draft PR 86. The run memory is in `run_state/` (STATE, GOALS, DECISIONS, LOG).

## What was tested

1. **Generator v6** (`tools/t412/synthgen.py`). The ground truth is the per-assay training Average. Noise is negative binomial. Each covariate has its own fitted transform: depth, read length, run type, dedup, MAPQ-0 (reads with mapping quality 0) and library.
2. **Realism check v2** (`tools/t412/realism2.py`). It is a set-level permutation test. The gate (PI ruling): a set passes when at most 2 of the 8 high-weight assays fail.
3. **An exploratory chr21 training test** (PI ruling). It used synthetic shares of 0, 10% and 30%, with 3 seeds each.

## Results

- **Recalibrated floor** (`results/t412_qc2_floor2/FLOOR.md`). The real-only rule picked quantile 0.00, so the effect floor is inactive. Real data passes 0.950 (SE 0.022) of the time. Wrong-assay power is 0.923. The bar changed after one scoring; disclose this in every report.
- **Rounds 4-6.** All 9 seeds fail the gate.
- **Round 7** (`results/t412_v6_r7/QC2.md`). It fails in all 3 seeds: 4, 6 and 3 of the 8 high-weight assays fail.
  - Histone depth failures fell from 9-13 to 0. This came from dropping the paired-end depth arms, which removes those cases rather than repairing them.
  - ATAC dedup failures fell from 22-26 to 7-11.
- **Round 8** (`results/t412_v6_r8/`). This is incomplete. It has fits on held-out real pairs (`fits_r8.json`, diag job 513634) and 4 seed-1 variants (jobs 513713-513716).
  - Every variant fails the gate. The peakfield, sharpen13 and sharpen16 variants fail 4 of 8 high-weight assays (DNase, H3K36me3, H3K9me3, control). The sharpen13_ctrlflat variant fails 5 of 8 (the same four plus H3K4me1).
  - This is no better than round 7.
  - No 3-seed round-8 set was built, and `QC2.md` for round 8 was not written. `summarize.py` is the unfinished table script.
  - The variant reports are on Solar, at `/project/compbio-lab/mfa76/t412/v6_work/C24r8/v6_r8x_*/qc2/QC2.md`.
- **Training test** (`results/t412_mix_chr21/RESULT.md`). Verdict "helps", on calibration only, and exploratory.
  - Calibration: +0.113 (SE 0.023) at 10%, +0.058 (SE 0.025) at 30%.
  - Imputation (about -0.03), correction and r_mu_obs did not move beyond 2 seed SE.
  - The relabelling bar was not cleared. At 10% the test tied it: +0.0001 [-0.024, +0.013]. At 30% it lost: -0.024 [-0.059, -0.001].
  - The training data came from round 5, which failed the gate. The test used 3 seeds and 4 scored regions.

## Running on Solar

Nothing is running. Every t412 job has finished.

**Never resubmit:**
- 513583
- 513587 (failed)
- 513588, 513590-513592
- 513584-513586, 513610 (cancelled), 513611-513633
- 513634
- 513713-513716

## Next step

Plan round 9 from the 4 high-weight assays that still fail: DNase marginals, H3K36me3, H3K9me3, and the control (count model and depth).
- Then build a 3-seed set from the best round-8/9 variant and score it against the gate.
- Retrain at a 10% share only after the gate passes (D3), and rerun on 3 pilot chromosomes against the relabelling bar.
- 
