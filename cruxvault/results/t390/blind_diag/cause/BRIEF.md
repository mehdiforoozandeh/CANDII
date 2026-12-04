# Shared brief: what in miniCANDI's training or architecture causes the blind scale failure (issue 72)

## The question (PI, 2026-12-02)
miniCANDI takes the challenge's Average track as an input. A map that only gives miniCANDI's predictions the Average's value distribution (keeping miniCANDI's bin order) places it 1st of 26 on the original-truth blind board. So the model has the information but does not output the right values. The PI wants the cause in the training or the architecture, so that a training or architecture change can make miniCANDI best on both the original-truth and the normalized board without a post-hoc map.

## What is known (read first)
- `cruxvault/results/t390/blind_diag/deep/DEEP_DIAG.md` (the deep diagnosis) and its six aspect reports in the same folder, especially `inputs_shift.md` and `error_anatomy.md`.
- `cruxvault/results/t390/blind_diag/calib/CALIB.md` (quantile map: 1st of 26) and `selfdepth/SELFDEPTH.md` (self-consistent depth: 15 of 26).
- Facts: bin order is right (genome-wide Spearman 1st on 6 of 8 assays). The predicted genome total is a median 0.58 of the observed total on blind, 0.77-1.33 on validation. H3K4me3 peaks saturate at mu about 150-170 against observed about 1,000. Blind targets are 100 bp paired-end, about 214 M reads; training targets peak at about 250 counts per 25 bp bin. Blind cells have a median of 2 inputs, validation cells 11. Re-prompting the output depth only rescales the prediction (shape unchanged).
- No hard clamp on mu in the code (MU_MAX 1e6, `tools/minicandi/cac_layers.py`, `components.py`); check this yourself.

## Ground truth (verify yourself)
- Worktree: `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/eic-entry`. Model code: `tools/minicandi/` (predict.py, dataset.py, covariates.py, components.py, losses.py, train.py, trunk_film.py, configs/).
- The final model, its config and its training tables: see the recipe run handoff `cruxvault/INSTRUCTIONS/t370_recipe/run_state/HANDOFF_CLOSEOUT.md` on `origin/exp/t370-minicandi-recipe` (`git show origin/exp/t370-minicandi-recipe:<path>`). Blind prediction run: Nibi `/scratch/mforooz/eicx_blind/tv_blindavg` (counts/<exp>.h5, the run's config and logs); its decisions are D19-D25 in `.longrun/DECISIONS.md`.
- Validation predictions of the same seed-0 weights: Fir `rcp_combo_w2x_unet_s0_raw` (find it under /scratch/mforooz/eicx/val or /project/def-maxwl/mforooz); blind covariates `/scratch/mforooz/eicx_blind/entry/cov_blind.tsv` and `score_raw/covariates.tsv` on Nibi.
- Clusters: `hpc run nibi '<cmd>'` or raw ssh with `-o BatchMode=yes` (rsync: `-e 'ssh -o BatchMode=yes'`). Exit 69 means the tunnel is down: stop and report it.

## Rules
- Light compute. CPU: `--account=def-maxwl --gres=none --cpus-per-task=2 --mem<=64G --time<=2:00:00`. GPU probes: chr21 (or one chromosome) only, at most 4 GPU-hours per agent in total, on Nibi (prefer a MIG slice). No training runs, no genome-wide prediction arrays. Never resubmit an existing job.
- Write cluster outputs under `/scratch/mforooz/eicx_blind/cause/<your aspect>/`. Never delete or overwrite existing files.
- Datasets never come to the laptop; small summaries (< 1 MB) may.
- Do not git commit. Do not touch `cruxvault/INSTRUCTIONS/**/run_state/`. Write your report to `cruxvault/results/t390/blind_diag/cause/<aspect>.md` and put small scripts beside it.
- Every number comes from a file or a measurement you ran; give its path. Say where you looked when you did not find something.
- Report: results first; then the cause you believe, with confidence and the evidence against it; then the training or architecture change it implies and how to test it cheaply. Verify any central claim by a second method before returning. Write in plain, short sentences.
