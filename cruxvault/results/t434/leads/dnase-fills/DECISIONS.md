# Decisions of the lead on the two DNase-seq fills

Each entry: the choice, the options, the reason, the date (2026-12-18).

1. **Target row: the pooled single-end measurement.** Options: (a) the pooled single-end row
   (`arm_knob se`) that tables eic_v1_3 already hold for both experiments; (b) build the missing
   base rows first (a pipeline run, outside this lead's cap and scope); (c) leave the fills.
   Chosen: (a). It is the only row the tables hold, its covariates are recorded (single-end,
   36 bp, deduplicated), and the earlier 1-of-11 entry scored both experiments from the same rows.
   The target's own counts are never read by the prediction.
2. **Eval set: a copy with two appended targets** (`make_evalset.py`, Fir
   `/scratch/mforooz/t434/leads/dnase-fills/evalset_plus2.json`). Options: change the builder
   (`tools/onion_eval/evalset.py`) to accept an `se` row when no base row exists; append the two
   targets to a copy. Chosen: the copy, so no shared code changes. The inputs follow the
   builder's own rule (`input_pool`: training base views of the same cell, every other assay).
   The OCI-LY7 inputs (10) are the same list as the H4K20me1 target of that cell.
3. **One seed (seed 0), not three.** Options: three seeds (6 prediction tasks of about 2.7 h on
   2 CPUs: 36 CPU-h reserved at a 3 h limit); one seed (12 CPU-h reserved). The cap is 20 CPU-h
   reserved, so three seeds do not fit with the blend and the scoring. The seed-0 core goes
   through `core mean --seeds 0`, so the file's `members` attribute records one member. The
   other 43 experiments use the three-seed mean, so this is a slightly weaker entry for these two.
4. **No new kit.** Options: push a new kit; run existing kits read-only. No code changed, so the
   prediction uses kit T434C8 (the kit of the 43 cores) and the blend, rendering and scoring use
   kit T434C30 (the kit of the blend-share sweep). Job body `post_job.sh` runs from my scratch.
5. **Rendering as the blend-share sweep did it**: `--cap-override inf --rho-scale 1` (no ceiling;
   the DNase-seq ceiling is none in every fit anyway). Leave-cell-out fits: OCI-LY7 takes its
   own entry of `loco_late.json`. Vagina has no validation target in the fit grid, so its
   leave-cell-out fit is the fit on all rows, i.e. the recipe's own values; the accessibility
   shrinkage factor is 0.73389 in both (checked against the OCI-LY7 entry and `recipe_v1.json`).
6. **Board recomputation by the scorer's own arithmetic** (`reboard.py`). The board mean is a mean
   of per-experiment terms, so the two replaced score files change only two terms. The script
   recomputes all 45 terms with `onion_eval.eic_score` and reproduces the scorer's score_mean of
   every existing board to 6 decimals before any replacement. No collect job was run (cap).
7. **Budget**: cores 2 x 2 CPUs x 3:00 = 12 CPU-h; post 2 x 5 CPUs x 0:45 = 7.5 (8) CPU-h;
   total 20 CPU-h reserved, the cap. No retry is possible inside the cap.
