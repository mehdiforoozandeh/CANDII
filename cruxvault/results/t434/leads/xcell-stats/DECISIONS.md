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
