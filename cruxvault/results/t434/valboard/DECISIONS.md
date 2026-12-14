# t434 C22 decisions (recipe v1 and the genome-wide validation board)

Builder decisions, 2026-12-14. Each entry gives the choice, the options, and the reason.

1. **Fits of recipe v1 come from the fused renderings.** Options: the C15 all-validation fits
   (`../arms/default/fit_cap.tsv`, `fit_rho.tsv`, fitted on the unfused core); a refit on the
   fork 8 fused grid (`../arms/fork8/grid`). Chosen: the refit (`make_fits.py` -> `fits/`). Recipe
   v1 renders the fused core (fork 8 kept late fusion), and C16 decision 9 fits ceiling and rho on
   the core the recipe renders. The values differ: rho is 0.019 to 0.027 higher per mark group
   (for example sharp active 0.7010 against 0.6742), and the ceilings are H3K27me3 5,
   H3K4me1 10, H4K20me1 10 (unfused: H3K27me3 5, H4K20me1 5). The blind entry (C23) takes these
   values from `recipe_v1.json`.
2. **LOCO fits for this board are the pilot-chromosome LOCO fits, reused.** Options: refit ceiling
   and rho leaving the cell type out on genome-wide fused renders (a genome-wide grid: one render
   per ceiling per target, about 7 x the pilot grid's cost); reuse the LOCO fits of the fork 8
   grid (chr1, chr8, chr21). Chosen: reuse (`fits/loco_late.json`, mixed control). Reason: the
   recipe's own fits, the ones the blind entry uses, are fitted on the pilot chromosomes too, so
   the LOCO fits on the same chromosomes score the recipe as it will be used. A genome-wide refit
   would score a different recipe. Each target's fit leaves its cell type out, so no target's
   truth enters its own ceiling or rho.
3. **C34M02 and C50M02 are filled with the round-1 Average.** They have no target row in tables
   `eic_v1_3`, so no core (`../arms/default/DECISIONS.md` entry 1). Options: Average fill;
   leave them unscored (the organizers count an unscored experiment as the worst). Chosen: Average
   fill, so the board is complete; the board with the 2 unscored is also written
   (`board/board_validation_43.tsv`) and reported in `VALBOARD.md`. The earlier 1-of-11 entry
   (t390 `rcp_s0_depthcap`) scored all 45 with its own model: `score_entry val-cov` took the pooled
   single-end row of these two experiments (`tools/eic_entry/score_entry.py` line 446). So the fill
   is a difference from the earlier entry, stated in `VALBOARD.md`. The Average is a model-free
   baseline built from training tracks; it uses no validation truth.
4. **Kit T434C8 for the cores.** The pilot cores (chr1, chr8, chr21) came from kit T434C8; the
   remaining chromosomes are added by the same kit, so one file has one code provenance.
   `tools/t434/core.py`, `slurm/t434/core_job.sh`, `tools/minicandi/mm_head.py` and
   `tools/minicandi/predict.py` are byte-identical in T434C8 and at ae16eed7 (md5 checked).
   Fusion, render and scoring use kit T434C22 (the merged fusion.py, as instructed).
5. **Own submitter, not `submit_core.sh`.** `submit_core.sh` has no `--exclude` for the bad-node
   list and always adds a geometric mean, which this board does not use (about 60 GB of extra writes).
   `slurm/t434/submit_valboard.sh` calls the same job body (`core_job.sh predict`, `mean
   --rule arithmetic`) with the exclude list of `../arms/fork13/runall.sh`.
6. **New fused store `cores_late` under `/scratch/mforooz/t434/valboard`.** `fusion ridge` skips a
   target whose ridge file exists, and the fork 8 ridge files hold the pilot chromosomes only, so a
   genome-wide blend into `/scratch/mforooz/t434/cores_late` would fail on chr2. The fusion reads a
   store view that holds only `ens_arithmetic` (a symlink), so it writes 1 source per target, not 5.
7. **Recipe `cross_cell.store` is empty.** The fused store is per board and per cluster (validation
   on Fir here; blind on Nibi in C23), so `recipe materialize --fused-store` names it per run.
   A pinned Fir path would make the recipe unusable for the blind entry.
8. **Fork 13 is pending.** Its `ARM.tsv` did not exist at freeze (jobs 10662726, 10662779 pending).
   `recipe validate` refuses an `arms` entry whose file is missing, so the path is under
   `arms_pending` (an extra key; `validate` reads only the I4 keys). `icc_distribution` is the PI
   default `calibrated_nb`. It does not touch this board.
9. **Seed noise.** No per-seed genome-wide board is scored (3 x the fusion and entry cost). The
   noise reference is the pilot per-seed SD of the same recipe (`../arms/fork8/FORK8.md`).
10. **Projection.** Cores: probe CPU-h x 128 tasks. Fusion 130 CPU-h (pilot ridge 160 to 280 s at
    6 CPUs on 14 % of the genome, fork 8 logs, scaled x 7), entry 70 CPU-h (t390 validation
    convert and score 4.5 min at 13 CPUs), other 20. STOP above 1,200 CPU-h.
