# Decisions of the cross-cell statistics lead

Each entry: the choice, the options, the reason, the date. Entries 1 to 8 were written before any
score existed.

1. **2026-12-19. Variant B replaces the mean with the median.** Options: (a) median and
   interquartile range in place of the mean; (b) mean, median and interquartile range together.
   Chose (a): the PI named two pairs ("mean and standard deviation", "or median and IQR"), and (b)
   would be a third variant. The median goes through the existing reader of the average; the
   interquartile range goes through the new reader.
2. **2026-12-19. Standard deviation in the population form (divide by the number of other cell
   types).** Options: population form or sample form. With one other cell type the sample form is
   undefined; the population form gives 0. No value was chosen on validation data.
3. **2026-12-19. Quartiles by linear interpolation (the numpy default).** It is the common
   definition and has an exact leave-one-out form from three stored order statistics per quartile.
4. **2026-12-19. Exact leave-one-out from stored summaries, not a read of every track per window.**
   Options: (a) read all other cell types' tracks for each window (exact, no new file, but about 270
   track reads per window in training and in prediction); (b) a statistic over all cell types with
   the own cell type included (cheap, but it breaks the rule of the average input); (c) stored sum
   of squares and nine order statistics per assay and position, from which the leave-one-out value
   is exact. Chose (c).
5. **2026-12-19. The new reader starts at zero and draws no random numbers.** So Variant A starts
   as the unchanged model with seed 0 and sees the same training windows: the comparison with
   baseline seed 0 is paired. Variant B has the same starting weights but a different input (the
   median), so its first loss differs.
6. **2026-12-19. log(1 + x) on the spread channel.** It is the transform of the existing average
   input ("the same normalized space"). No other transform was tried.
7. **2026-12-19. Scoring on chromosomes 8 and 21 with the embedding probe's scoring script, plus
   1 kb measures.** Options: (a) chromosomes 1, 8 and 21 with the frozen scorer, about 50 CPU-h
   reserved per variant (the coarse-loss lead's record); (b) chromosomes 8 and 21, about 26 CPU-h
   reserved per variant, baseline cores already stored. With two training runs of 12 CPUs, (a) passes
   the cap of 230 CPU-h. Chose (b). The parent agent can raise the cap for (a).
8. **2026-12-19. Decision rule: `RESULT.md`, section "Decision rule".** It follows the brief's
   suggestion. My additions: the definition of the seed noise (standard deviation of the three
   per-seed means), the "harms" verdict, the fifth mark group of the project's group table (other
   acetylation and H2A.Z), and the check at 1 kb in conditions 2 and 3.
9. **2026-12-19. A cost probe before the genome-wide statistics build.** One job builds the
   statistics of chromosome 21 (1.5% of the genome) for all 35 assays. The genome-wide build is
   sized from its time.
10. **2026-12-19. Cost probe result and the size of the genome-wide build.** The probe built the
    statistics of chromosome 21 for all 35 assays in 85 s on 1 CPU (job log
    `logs/t434_xcell-stats_timing_11727095.out` on Fir scratch), 516 MB. The recomputed sums
    equaled the stored sums of the existing average in every bin (the builder refuses otherwise).
    Chromosome 21 is about 1.5% of the genome, so the genome-wide build is about 1.6 CPU-h and
    about 34 GB. Reserved: 12 array tasks of 3 assays, 1 CPU, 40 minutes each (8 CPU-h); the slowest
    group of three is about 19 minutes by this scale. The cost is small against the cap, so the
    build was submitted without a stop.
11. **2026-12-19. Smoke jobs: one per variant, 6 CPUs, 40 minutes (4 CPU-h each), after the build.**
    Each trains 300 steps, predicts one H3K9ac validation track on chromosome 21 and runs
    `smoke_check.py`. The mean and standard deviation job also runs the dataset check
    (`cross_stats.py check`: the reader against a direct computation on six random training
    windows, with the ranges of the channels), times the new channels per window, and predicts the
    stored baseline (seed 0) with this kit to prove the same code path.
12. **2026-12-19. The first smoke jobs failed after 1 s: my error.** The index of the smoke target
    was passed as an environment variable on the laptop, and it did not reach the job on Fir. It is
    now an argument of the job script. The 8 CPU-h of the two failed jobs stay counted as reserved.
    The new smoke jobs use 4 CPUs and 200 training steps (3 CPU-h each at 45 minutes).
13. **2026-12-19. The statistics folder holds 36 files, not 35.** The 36th is the control track
    (`chipseq-control`), which the existing average file also holds as its 36th group. The build
    took at most 13 min 36 s per task and 44 GB.
14. **2026-12-19. Rulings of the coordinator.** Scoring on chromosomes 8 and 21 inside the cap of
    230 CPU-h: approved. Training limit 6 h 30 min: approved; a run that times out is reported, not
    resumed.
15. **2026-12-19. Second comparison against the ridge blend, added at the PI's request before any
    score (`RESULT.md`, section "Second comparison").** Options for the scorer: (a) the blend-fix
    lead's script with the frozen scorer's eight measures and training-fitted shrinkage factors;
    (b) this lead's own scoring script with the same blend functions (`tools.t434.fusion.blend_v`,
    `ridge_core`), the same ridge files, the tag cap, and no shrinkage. Chose (b): (a) reads the
    three-seed ensemble core from a fixed path and scores three pilot chromosomes, so it does not
    score single seeds or the new runs without a patch, and its shrinkage factors were fitted for the
    unchanged model only. Cost: the scoring array grows from 5 to 20 renderings per experiment; it
    is reserved at 4 tasks of 1 CPU. A test job scores two experiments for the three baseline seeds
    now (0.7 CPU-h) to prove the script and to time it.
16. **2026-12-19. Smoke result: pass for both variants (`smoke/smoke_check_meanstd.json`,
    `smoke/smoke_check_medianiqr.json`, `smoke/dataset_check.json`, `smoke/timing.json`).** Each run
    has 993,631 parameters (baseline 993,615 plus 16). The loss of step 1 equals the baseline seed 0
    loss to the last digit (1.1745712757110596) for both variants, and the loss of step 50 of the
    mean and standard deviation run agrees with the baseline to six decimals (1.449911), so the runs
    start as the baseline and see the same training windows. The new reader's weights left zero
    (largest absolute weight 0.009 and 0.011 after 200 steps). The baseline core that this kit
    predicts equals the stored baseline core exactly (largest relative difference 0.0). The cores
    of the capped runs are finite and positive.
17. **2026-12-19. Speed measured in the smoke, and the risk that follows.** Training with 3 worker
    processes ran 2.72 s a step (mean and standard deviation) and 2.93 s a step (median and
    interquartile range); the unchanged model with 3 workers was never measured, so the slowdown at
    11 workers is not known. The unchanged model ran 0.58 to 0.76 s a step at 11 workers and 0.95 s
    a step with its held-out evaluations (18,995 s for 20,000 steps). If the new runs are bound by
    the worker processes, 11 workers give about 0.75 s a step for data, so about 1.1 s a step in
    all: about 6.1 h plus 0.2 h of start-up, against the limit of 6.5 h. A timeout is possible. The
    run checkpoints every 15 minutes and a resume is exact, so a timeout loses no work, but a resume
    needs budget above the cap. The first read of the new channels cost about 1.0 to 1.3 s a window
    on cold files (`smoke/timing.json`); this is a first-touch number, not the steady state.
    Prediction of chromosome 21 took 241 s at 4 CPUs (129 s per million bins, cold) against 89 s
    per million bins for the embedding probe at 2 CPUs. Predictions of four experiments per task
    may pass the limit of 1 h 5 min; finished experiments are kept, and the missing ones would need
    a small extra reservation.
18. **2026-12-19. Full chain submitted inside the cap: 228.4 of 230 CPU-h reserved.** Per variant:
    training 12 CPUs for 6 h 30 min (78), then 11 prediction tasks of 4 experiments at 2 CPUs and
    1 h 5 min (23.8). Scoring: 4 tasks of 1 CPU and 25 minutes (1.7). No retry fits under the cap.
19. **2026-12-19. Both training runs finished inside the limit (10,632 s and 14,523 s for 20,000
    steps), so risk 1 of entry 17 did not occur. Risk 2 occurred: 16 of 22 prediction tasks hit the
    limit of 1 h 5 min.** A target took 14 minutes on a fast node and about 31 minutes on a slow
    node. 33 and 27 of 43 cores were finished; 26 experiments had both variants and were scored.
20. **2026-12-19. Cap raised from 230 to 265 CPU-h by the coordinator for one rerun.** Submitted:
    one task per missing core (10 and 16 tasks, 2 CPUs, 40 minutes, nodes fc30556 and fc30557
    excluded) and the scoring array again. Reserved in total: 264.7 CPU-h.
21. **2026-12-19. Interim reading on 26 experiments (`interim26/`).** It is not the result: 17
    experiments are missing (7 sharp active, 5 broad active, 3 other acetylation and H2A.Z, 2
    repressive), and the rule is applied to all 43 only.
22. **2026-12-19. Height table added (`height.tsv`) at the coordinator's request**, for the open
    check of a common peak-height shift in this week's retrains: per model the median best slope,
    the mean correlation of the unrendered core, and the mean of the top 1% of the core.
23. **2026-12-19. Final tables on 43 experiments; amendment on squared error.** The coordinator's
    height rule is written in `RESULT.md` as a dated amendment. Squared-error guards are reported as
    provisional and decide nothing; a height-free squared error (at the best slope, 1 - r squared)
    was added. No verdict depends on the amendment.
24. **2026-12-19. The second-route check disagrees in sign for the mean and standard deviation
    variant** (rendered correlation -0.0045, unrendered-core correlation +0.0086). Reported as "sign
    not established"; the verdict "no measured value" does not depend on it.
