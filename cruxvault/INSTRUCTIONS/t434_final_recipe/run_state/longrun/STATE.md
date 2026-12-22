# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-22 (outage starts 2026-12-23).

## Goal now
Have, when access returns (about 2027-01-06), the four boards for the final model AND every
variant (PI, D302). The four boards (PI wording, D296): (1) the challenge's validation board,
(2) the blind board as originally released, (3) the blind board with the corrected tracks,
(4) our own imputation, correction and calibration board.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Holiday code on exp/t434-holiday.
Compute limit 100,000 CPU-h (D301, PI); raises PI only. Fir and Nibi are unreachable from
2026-12-23 to about the end of 2027-01-05; queued jobs run. NOTHING can be fixed in that time.
DO NOT TOUCH the six final trainings (PI). Collision rules with the other session: D309.

### Recipe v2 (unchanged by the prototypes)
Three-seed mean; run-type tag cap; mean-matched blend with the neighbour-cell ridge at model
share 0.25; no shrinkage, no ceiling; `fits` {} so D97 holds.
Tables fir:/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34, hash 00b1d61e...

### Queued on Fir (ledgers: cruxvault/results/t434/)
- final/JOBS.tsv: train-plus-validation seed 0 resumes (12583385, then 12587378).
- final/board/JOBS.tsv: validation board, first and second pass chains (D300).
  Output /scratch/mforooz/t434/final/board/.../board_validation.tsv.
- final/board_nn: three extra validation rows (allcell_mean3, allcell_seed0, shipped_seed0).
- final/icc/JOBS.tsv: board (4), _r2 shards and second passes. Rows go to icc.p256.v1_7.
- final/rivals: Avocado and eDICE predict, store, metrics; rows stamped on the laptop later.
- holiday/JOBS.tsv (exp/t434-holiday): variants peakw, lxs, coarse_ms (seeds 0,1) and base
  (seeds 3-7), each train-only plus a train-plus-validation twin; validation board and
  board (4) per variant. Runs at /scratch/mforooz/t434/holiday/runs/<variant>_{trainonly,trainval}/seed<k>,
  each ends with a DONE file. A variant's trainings wait afterok on its smoke (D310).
- Blind chains (boards 2 and 3): `AFTER=<ids> bash slurm/t434/submit_holiday_blind.sh <variant> <seeds>`.
  Two shared staging jobs that read no blind value are queued (12593145, 12593177). The
  rest is queued ONLY after the PI ran cruxvault/results/t434/final/REGISTER_HOLIDAY.sh. Check
  cruxvault/results/t434/final/holiday_blind/JOBS.tsv to see what was queued.
- File guard: t434_guard_w1/w2 hold t434_h_* at 975K scratch files, release below 950K (D308).
  Packed archives: /scratch/mforooz/t434/_packed/ (850 GiB). Nothing was lost; restore = untar.

### When access returns (in this order)
1. `hpc up fir`; one `sacct` over the ledgers' job ids; list FAILED, TIMEOUT, CANCELLED.
2. A cancelled variant = its smoke failed: read the smoke log first.
3. `bash slurm/t434/submit_finalboard.sh status`, then `pull`; stamp rows
   (`tools/leaderboard.py add`, then `check`).
4. Stamp the rival rows from scores.json (`cruxvault/results/t434/final/rivals/runall.sh`).
5. Check that every entry on board (4) uses one identical target set (41 against 43 targets
   explained the earlier gap, likelihood prototype).
6. Collect the prototype summaries: fir:/scratch/mforooz/t434/proto/train/summary_c1.txt and
   summary_lab.txt; the rendering follow-up on the count-to-signal step.
7. Report all four boards for every entry to the PI.

### Prototype verdicts (each RESULT.md on its own branch)
Rendering: recipe v2 stays. No-neighbour: no variant alone meets the bar; the cross-assay
skip closes 22% of the gap (one seed). Likelihood: no gain; the lever is on the input side.
Peak height: no training fix; the count-to-signal step is the open lead. Training-side
(interim): peak weighting helps DNase-seq only; the rest tie or lose.

## Pending PI rulings
(i) Run the registration (nothing blind is queued without it). (ii) Limit 100,000 -> 130,000
(full plan about 121,400). A calibration map fitted on training cell types.

## Traps (in LOG.md)
The limit lives in each branch's own tools/t434/budget.py. Slow nodes double run time. Never
resubmit a name already in a JOBS.tsv. Fair share on Fir is near zero. The MOESM2 truth cache
arrived empty once after the Globus move; confirm it is filled before trusting a blind score.

## Budget
Limit 100,000; committed about 34,500 before the variants; 96,138 with the four variants and
the final recipe's blind chain (builder's read, 2026-12-22).
