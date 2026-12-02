# Shared brief: deep diagnosis of miniCANDI on the EIC blind board (issue 72)

## The puzzle
miniCANDI (a count-space Negative Binomial imputer, FiLM-conditioned on depth, run type and read length) placed 1 of 11 on EIC validation but 17 of 26 on the blind board (MOESM2 = original 2019 truth, raw -log10 p). Over the 51 blind experiments its mean rank of 26 is: gwspear 3.0, gwcorr 19.2, mse 17.6. On validation (of 11) it was gwspear 1.6, gwcorr 2.8, mse 5.3. Its genome-wide Spearman beats every entrant on most blind experiments, while its Pearson is far below the median. The PI wants to know why.

## Already established (read first): `cruxvault/results/t390/blind_diag/BLIND_DIAG.md`
- The count -> p conversion depth was wrong for blind rows (PE, ~220 M reads; truth behaves like ~60 M). But a corrected 40 M-read cap still places 21 of 26, so depth is not the main cause.
- Prediction Pearson vs truth 0.39 (observed reads give 0.82). Prediction totals are 0.60 of observed.
- Count-space errors: false high bins on broad marks, some at the SAME loci across marks (chr9 bins 3784417, 997572; chr21 bins 328798-328801, 329378-329381 at 25 bp); H3K4me3 peaks saturate at mu ~150-170 vs observed ~1000.
- Re-prompting the depth only rescales the prediction (shape unchanged).
- Also read: `cruxvault/results/t390/blind_boards/BOARDS.md`, `cruxvault/results/t390/val_scale_diag/SCALE_DIAG.md`, `cruxvault/results/t390/depth_rule/DEPTH_RULE.md`.

## Ground truth locations (verify yourself; do not trust this list over the files)
- Worktree (code + vault): `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/eic-entry`. Code: `tools/eic_entry/` (score_entry.py, diag_scale.py, eic_score.py, depth_cap.py), `tools/minicandi/` (predict.py, dataset.py, covariates.py, components.py).
- Nibi (`hpc run nibi '<cmd>'`; raw ssh/rsync need `-o BatchMode=yes`, e.g. `rsync -e 'ssh -o BatchMode=yes' f nibi:/path`):
  - Blind predictions: `/scratch/mforooz/eicx_blind/tv_blindavg/counts/<C##M##>.h5` (datasets mu[chrom], and others).
  - Board scoring folders: `/scratch/mforooz/eicx_blind/score_raw`, `score_depthcap20m`, `score_frag20m` (each: covariates.tsv, board_moesm2.tsv, board_moesm4.tsv, scores/, raw/<exp>/ scored p tracks, qn/).
  - Code copy used for scoring: `/scratch/mforooz/eicx_blind/entry/code`.
  - Blind cov rows: `/scratch/mforooz/eicx_blind/entry/cov_blind.tsv`; observed store counts paths are in its `observed_counts` column; control in `control`.
  - Original 2019 truth bigWigs: `/scratch/maxwl/epi_imputation/data/synapse/blind_truth/`. SE reprocessed truth: `/scratch/mforooz/onion/eic/truth/se_unnormalized`.
  - Per-track diag jsons from the first pass: `/scratch/mforooz/eicx_blind/diag/floor/`.
  - Max's experiment repo on Nibi: `/scratch/maxwl/epi_imputation` (exact EIC scorer, published entrant data under data/synapse — look for entrant blind submissions there).
- Fir: Max's notes mirror (read-only) `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/` (notes/project_state.md, sprints/*/report.html). Validation material: `/scratch/mforooz/eicx/val/`.
- Max's GitHub repo: `gh api repos/mlibbrecht/01_2026-10-19_research/contents/projects/03_2026-10-20_epi_imputation` (key_findings.md first; sprints 02-06+).

## Rules
- Light compute only. Reading files and small sbatch CPU jobs: `--account=def-maxwl --gres=none --cpus-per-task=2 --mem<=64G --time<=1:00:00`. h5py is not in scipy-stack: in the job do `module load StdEnv/2023 python/3.11 scipy-stack; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py pyBigWig`. The login node has no h5py. No GPU, no prediction runs, no array over many experiments beyond ~10 small jobs.
- Write any cluster outputs under `/scratch/mforooz/eicx_blind/diag2/<your aspect>/`. Never delete or overwrite existing files. Never resubmit any existing job.
- If an `hpc` command exits 69, the tunnel is down: stop and report that.
- Datasets never come to the laptop; small summaries (< 1 MB) may.
- Do not git commit. Write your report to `cruxvault/results/t390/blind_diag/deep/<aspect>.md` in the worktree, and put any small scripts beside it. Another session has uncommitted edits in this worktree (tools/eic_entry/score_entry.py, ATAC files, run_state); never touch them.
- Every number in your report comes from a file or a measurement you ran; give its path. Say where you looked when you did not find something.
- Report: results first; then the cause you believe, with confidence and the evidence against it; then what would test it next. Verify any central claim by a second method before returning.
