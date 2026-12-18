# Decisions of the masking lead

Each entry: the choice, the options, the reason, the date.

1. **2026-12-18. Verified the mask code and the arithmetic before any compute.** The training mask
   is `mask_scheme: uniform` (default; the base run's `run.json` sets no mask key): p ~ U(0.2, 0.8)
   per window, each track of the cell (assays and the control) masked whole with p
   (`tools/minicandi/dataset.py`, `_masked_set`), and `plan()` unmasks one track when all are
   masked. P(exactly one of n masked) = 0.137 (n = 6), 0.030 (12), 0.0073 (18), 0.0015 (25);
   P(at most one) = 0.0085 (18) and 0.0016 (25), which are the figures of ROOM.md. The board task
   is "exactly one hidden", so the brief's 0.9% and 0.2% are the "at most one" figures; the exact
   task is 0.73% and 0.15%.

2. **2026-12-18. Step 1 design: a window sample, not full chromosomes.** Options: (a) full pilot
   chromosomes per configuration (about 1 CPU-h per prediction, about 300 CPU-h for 21 targets
   and 15 configurations); (b) a fixed random sample of 1,000 windows of 1,024 bins spread over
   chr1, chr8 and chr21 (never a prefix), centre 512 bins scored. Chose (b): it fits the 25 CPU-h
   share of the cap, and every configuration sees the same windows, so the comparison is paired.

3. **2026-12-18. Step 1 measures.** The model's own count prediction (`mu`, `n` at the target's own
   request, as `minicandi/predict.py` does) against the observed target counts: negative binomial
   negative log-likelihood per bin (the training objective), Pearson correlation at 25 bp and at
   800 bp (32 bins pooled), and Pearson of log(1 + pooled counts). The board's signal conversion is
   not used in step 1; it is monotone per target and the question is whether more inputs help the
   model at all.

4. **2026-12-18. Step 1 configurations.** All visible; 75%, 50% and 25% of the input assays, 4
   random subsets each (seeded by the track name, the same subsets for every seed); the Roadmap
   core marks only (H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3, H3K36me3, DNase-seq) among the
   visible ones; none (control and cross-cell mean only). The control and the cross-cell mean input
   are always kept. Thinning is by assay. Targets: the 21 validation experiments in cell types with
   more than 12 training assays (`../../room_diag/availability_noceil_w0.625.tsv`).

5. **2026-12-18. The leave-one mixture is a new mask scheme `leave_one` behind `mask_scheme`
   (default `uniform`, unchanged).** With probability `mask_loo_prob` exactly one non-control track
   is masked (drawn uniformly) and every other track stays visible; otherwise the uniform scheme
   runs. Test: `tests/test_minicandi_mask_leave_one.py` (the default plans keep the reference
   digest of the code before any scheme).

6. **2026-12-18. Mixture probability q = 0.25, chosen on the training table only**
   (`mixture_choice.py`, `mixture_choice.tsv`). Options 0.1, 0.25, 0.5. Under the current mask the
   average training window is the board task with probability 0.23 (51 training cell types, drawn
   uniformly), but only 0.004 in the 6 cell types with more than 12 assays. q = 0.25 lifts every
   cell-type size to at least the current average (0.25 in the richest bin), while 75% of windows
   keep the current mask and the masked tracks per window fall only from 2.78 to 2.34 (16%). q = 0.1
   leaves rich cell types at 0.10; q = 0.5 removes a third of the imputation targets per window,
   which risks the sparse cell types where the model is strong.

7. **2026-12-18. A replacement agent took over after decision 6.** It read every changed line of the
   first commit (the `leave_one` branch of `_masked_set`, its validation, the test, `thin.py`,
   `mixture_choice.py`), re-derived the arithmetic of decision 1 (0.137, 0.030, 0.0073, 0.0015;
   at most one: 0.187, 0.037, 0.0085, 0.0016), ran the two mask test files (17 passed) and
   `tests/test_minicandi_train.py` (23 passed), and kept all of it unchanged. The pushed kit holds
   the same `dataset.py` (same MD5 as the worktree).

8. **2026-12-18. Step 1 ran on seed 0 only, 900 windows, 21 targets.** Options: three seeds (about
   67 CPU-h of reservation), or one. Reason: the cap gives step 1 about 25 CPU-h, and reserved time
   counts. The probe measured 1.26 s a window for 15 configurations, so the limit was 32 minutes
   (22.4 CPU-h reserved; the tasks used about 7.5 minutes each, 5.3 CPU-h).

9. **2026-12-18. Step 1 verdict: the mismatch is supported, so step 2 runs.** The correlation
   reaches its plateau with half of the assays visible, and for the broad active marks it is higher
   with fewer assays visible (`thin_curve.tsv`). The brief's rule: "does not improve, or improves and
   then falls" supports the mismatch.

10. **2026-12-18. Step 2 scoring is a paired window sample of count predictions, not the rendered
    pilot board.** Options: (a) the pilot board: new predictions of 43 targets on three chromosomes
    (2 CPUs for about 31 minutes each on record, about 54 CPU-h of reservation) plus rendering and
    the frozen scorer for the arm and the baseline; (b) `thin.py` with all assays visible on the
    same 900 pilot-chromosome windows for all 43 validation targets, for the new checkpoint and the
    unchanged seed 0. Chose (b). Reason: the cap is hard and counts reserved time. Training needs
    12 CPUs for up to 5 h 50 min on record (three of six base runs), so its limit is 6 h 15 min
    (75 CPU-h). With the 23.4 CPU-h of step 1 that leaves 36.6, and (a) does not fit. (b) measures
    the model's own count prediction (likelihood and correlation) and is paired by window, but it is
    not the board's measure. The board scoring is a next step with its cost in RESULT.md.

11. **2026-12-18. Training reservation: 12 CPUs, 6 h 15 min, 48000M, same wrapper and same node
    exclusions as the base runs.** The run folder is under the lead's scratch folder
    (`runs/base_mm_nd_leave_one/seed0`); the config is `config_leave_one.json` (the base config plus
    `mask_scheme: leave_one`, `mask_loo_prob: 0.25`).

12. **2026-12-18. Scoring arrays: 2 CPUs, 10 minutes a task.** A probe of the "all visible" level
    with the lead's kit took 3 min 12 s and reproduced the step 1 row of the same experiment to the
    last digit (0.797265, 0.829200, 0.888559, 0.845917), so the step 1 rows serve as the baseline
    for the 21 rich-cell experiments, and the baseline array covers the other 22 only. The two arm
    arrays wait on the training job (`afterok`). Reserved in all: 120.6 of 135 CPU-h.

13. **2026-12-18. The best visible set per mark group was added as section 3b of RESULT.md**
    (`best_set.py`, `best_set.tsv`), on the parent agent's request. H2A.Z is apart from the rare
    acetylation marks there, because the two behave in opposite ways.

14. **2026-12-18. One blocking wait, not a polling loop.** A 2-minute, 1-CPU job
    (`t434_masking_waitdone`, 0.1 CPU-h reserved) depends `afterany` on the training job and the two
    arm arrays, and `sbatch --wait` blocks on it. Options: a loop of `sacct` calls (forbidden).

15. **2026-12-18. The slow training job was left running, and nothing was resubmitted.** At 59
    minutes of training it ran 2.4 s a step (1,450 of 20,000 steps), so it will reach its limit of
    6 h 15 min near step 9,200. Options: cancel it now; leave it. Chose to leave it: the reservation
    counts against the cap either way, the checkpoint it leaves is resumable, and the rate may
    recover when the other tasks on its node end. The parent agent's order: on a failure or a
    timeout, report the cause and return without a resubmission. The rendered pilot board was not
    started, because its gate needs the step 2 table.
