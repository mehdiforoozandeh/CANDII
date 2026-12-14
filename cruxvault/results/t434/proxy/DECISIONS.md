# t434 C6 proxy: builder decisions

All 2026-12-13.

1. Targets: the 43 `leave_one_assay_out` validation targets of `eval/eic_v1_3/evalset.json`, not 45. Options: 43, or 45 with two unscored. Reason: C34M02 and C50M02 have no target row in tables `eic_v1_3` (as in `t399/val_t401_seed0`). The array is 43 tasks.
2. Request covariates: plan I2 (class-typical C' of `fair_protocol.py`, own `log2_depth`, `run_type_pe`, `read_length`, `dedup_on`). Options: I2, or `recipe.py predict` (the whole own C' row, as t406 E2). Reason: I2 is the pinned interface. The count pass and the control pass run in one job through `fair_protocol.fair_class` at the same C', so `recipe.py predict` and `fair_protocol.py predict` are not called as separate jobs.
3. Predicted control depth: it is asked at the target's own depth, so the mixed control rescales it by 50 M / own depth before the 0.5 / 0.5 mix with the class-average control. This assumes the control is proportional to the requested depth (t406 `pconv_infer` measured that assumption).
4. Core mean: mean(mu) over the pilot bins (chr1, chr8, chr21), not genome-wide. Reason: only the pilot chromosomes are predicted.
5. Average: the t406 PF1b p-value pool (`/scratch/mforooz/t406/pefold/pavg`, 236 of 249 pooled training experiments; the 13 training experiments of the PE fold are not in it). Options: this pool, or a new build over all training experiments. Reason: it exists, is genome-wide for every validation assay, and `pefold_score.load_pavg` refuses a target that is a member.
6. Shrink measured from sums: each grid row keeps the sums of x, y, x^2, y^2, xy on the scorer bins and on the truth top 1 % bins, so the shrink's raw R^2 and mse1obs are exact without re-rendering.
7. One job per target runs predict (kit venv) and score (scorer env) in subshells, so the probe measures the whole per-target cost.
