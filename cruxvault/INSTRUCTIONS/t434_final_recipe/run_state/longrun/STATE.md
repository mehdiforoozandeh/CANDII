# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-22.

## Goal now
Score miniCANDI on the four boards (PI wording, D296): (1) the challenge's validation board,
(2) the blind board as originally released, (3) the blind board with the corrected tracks,
(4) our own imputation, correction and calibration board. In parallel: prototype the
improvement leads (PI goals 2026-12-21 and 2026-12-22) and bring the PI options.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Compute limit 34,000 CPU-h (D292, PI);
further raises PI only. Blind registration WAITS for the validation board and the prototype
verdicts (D293, PI). DO NOT TOUCH the six final trainings (PI 2026-12-21).

### Dataset: DONE
eic_v1_7_acc34of34 on Fir, tables hash 00b1d61e...; verified 312/312. New blind tables,
evaluation set and freeze file on Nibi (D290); the old ones are untouched.

### Recipe v2 (in code, may change with the prototypes)
Three-seed mean; run-type tag cap; mean-matched blend with the neighbour-cell ridge at model
share 0.25; no shrinkage, no ceiling; `fits` {} so D97 holds.

### In flight (Fir; ledgers under cruxvault/results/t434/final/)
- Training: train-only seeds 0-2 COMPLETED; train-plus-validation seed 1 COMPLETED, 0 and 2 running.
- Validation board: core arrays running plus a second pass (D291); 0 of 45 scores.
  After: `bash slurm/t434/submit_finalboard.sh status`, then `pull`, then stamp rows.
- Board (4): four shards timed out on slow nodes; _r2 reruns at 12 h; metrics rechained (D291).
  Rows go to board icc.p256.v1_7.
- Rivals on the complete dataset: Average and ChromImpute done; Avocado and eDICE training.
  Advance with `bash cruxvault/results/t434/final/rivals/runall.sh`, one step per call.
- Prototype subagents (Fable, D295): no-neighbour (exp/t434-next-noneighbour), training-side
  (exp/t434-proto-train), likelihood (exp/t434-proto-lik), rendering-side
  (exp/t434-proto-render, DONE: recipe v2 unchanged), height faults (exp/t434-proto-height, D298). Deliverables, each on its own branch: cruxvault/results/t434/next/<name>/RESULT.md.

### Known so far
Data study: results/t434/next/gaze/GAZE.md. Evidence review: next/EVIDENCE.md. Single-model
study: next/single/RESULT.md (the ensemble gives no mean gain). No-neighbour, seed 0 only: no
model alone replaces the blend; an all-cell ridge with no nearest-cell inputs loses 0.005 in
correlation (floor 0.004).

## Pending PI rulings (bring with the options)
A calibration map fitted on training cell types. (Per-assay mix and the training-fitted
shrink: the rendering prototype found both worse, so no ruling is needed. Blind registration:
the validation rank decides, D297.)

## Traps (in LOG.md)
The limit lives in each branch's own tools/t434/budget.py. Covariate ids depend on the tables
read; predict.py refuses a vocabulary mismatch. Slow nodes double the forward-pass time; size
limits from the slowest shard. Never resubmit a name already in a JOBS.tsv.

## Budget
Limit 34,000; committed 26,781 (2026-12-22 midday), mostly reservations.
