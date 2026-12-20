# Coarse-scale loss lead: decisions

All dated 2026-12-18. Each entry gives the choice, the options, and the reason.

1. **Reuse the existing multiscale term; do not write a new one.** Options: (a) the existing
   `loss_multiscale` key of `tools/minicandi/losses.py`, (b) a new Poisson term, (c) the Borzoi
   split into total count and shape. The existing key already computes the requested quantity:
   for each block size k it adds the mean Negative Binomial negative log-likelihood of the
   block sums of the observed counts under the summed predicted means. It is off in the base
   run (`run.json` of the base run has no such key). It has tests (`tests/test_minicandi_loss_arms.py`).
   A new term would duplicate it.

2. **Block sizes 8, 40 and 200 bins**, that is, 200 bp, 1 kb and 5 kb at 25 bp per bin. This is the
   brief. A window has 1,024 bins, so it holds 128, 25 and 5 whole blocks; the last 24 bins have
   no 1 kb or 5 kb block.

3. **Dispersion of a sum: the moment-matched size under independence, held fixed for the
   coarse term.** The sum of k bins gets mean S = sum(mu_i) and variance sum(mu_i + mu_i^2/n_i),
   which is the variance of a sum of independent Negative Binomial bins. One Negative Binomial
   with the same mean and variance has size n_pool = S^2 / sum(mu_i^2/n_i) (`pool_nb`). The new
   flag `loss_multiscale_detach_n = true` builds n_pool from the per-bin sizes with the gradient
   stopped. Options: (a) this, (b) the same with the gradient open (the existing behavior),
   (c) a Poisson likelihood of the sum, (d) a separate learned size per scale. Reasons: real
   neighboring bins are positively correlated, so the block sums are more dispersed than
   independence predicts. With the gradient open, the coarse term would lower the per-bin sizes
   to explain that, and so damage the per-bin calibration, which another lead studies. With the
   gradient stopped, the coarse term is a quasi-likelihood for the mean only: its gradient in the
   block mean is (S - Y) / (S (1 + S / n_pool)), which is zero in expectation at the true mean
   for any true dispersion. Poisson (c) has the same property but gives high-count blocks more
   weight than the per-bin term does; (d) adds parameters and a head change. The per-bin
   dispersion stays trained by the per-bin term alone.

4. **One weight for the three scales, new key `loss_multiscale_weight`.** Options: one common
   weight, or one weight per scale. One number is the smallest change and the brief asks for
   one coarse term. The value is in entry 7.

5. **Both new keys are off by default and bit-exact.** `loss_multiscale_weight` defaults to 1.0
   and `loss_multiscale_detach_n` to false; with the defaults the code path adds the same tensors
   in the same order as before. Test: `tests/test_minicandi_multiscale_weight.py` (4 tests).

6. **Replacement agent, review of the first agent's work.** The first agent committed and pushed
   one commit (loss flags, test, probe and scorer tool, job scripts, two recipe copies) and
   submitted no job (`sacct` on Fir, one check, and no `JOBS.tsv`). I read every changed line.
   Kept: all of it. Changed: (a) the scorer tool also writes five measures at block size 1 from
   its own numpy code, a second route to the frozen scorer's values; (b) the training config
   travels to the lead's scratch folder by itself, because its weight is known only after the
   probe and the kit holds code only. The kit of the first agent matched its commit by checksum;
   a new kit holds the changed tool.

7. **Weight of the coarse term: 0.05.** Rule: the weight that makes the three coarse terms
   together equal in value to the per-bin term on training data, at the trained unchanged model
   (seed 0). Measured on 16 training batches of 8 windows (`probe.json`, mean over batches):
   per-bin term 1.141; 200 bp term 3.607; 1 kb term 6.539; 5 kb term 11.040; sum of the coarse
   terms 21.185; 1.141 / 21.185 = 0.0538, rounded to 0.05. No validation score was used.
   Options: (a) this equal-value rule, (b) equal gradient norms, (c) one weight per scale equal
   to 1/k, which makes every scale a total log-likelihood per bin. Reasons: the brief asks for a
   weight from loss magnitudes; (b) is misleading at a trained checkpoint, where the per-bin
   gradient is near zero by construction; (c) needs a new key. Known consequence, from the same
   file: the gradient norms are 0.452 (per-bin), 3.82, 18.95 and 89.59 (200 bp, 1 kb, 5 kb, size
   held fixed). They grow in proportion to the block size (ratio to k: 0.48, 0.47, 0.45). So at
   weight 0.05 the 5 kb term gives about 4.5 against 0.45 for the per-bin term at this
   checkpoint, and the 5 kb scale dominates the 1 kb and 200 bp scales by about 24 to 5 to 1.
   This run is therefore a strong dose of the coarse term, mostly at 5 kb. A weaker dose, or
   option (c), is a next step if the sharp marks lose.

8. **Training config and budget.** The config is the base config plus
   `loss_multiscale = [8, 40, 200]`, `loss_multiscale_weight = 0.05`,
   `loss_multiscale_detach_n = true`
   (`tools/minicandi/configs/t434/base_mm_nd_trainonly_coarse.json`). Seed 0, 12 CPUs, no GPU,
   as the base run. Time limit 5:50 (70 CPU-h reserved); the three base runs took 2:06 to 5:29.
   Options: 6:00 without the seed-noise jobs of entry 9, or 5:50 with them. The cap of 130 CPU-h
   holds both only at 5:50. A run that passes the limit resumes exactly, at the cost of a cap
   increase that I would have to ask for.

9. **Seed-to-seed noise: score seeds 1 and 2 of the unchanged model on the same pilot path.**
   Options: (a) this, 2.4 CPU-h reserved, no training; (b) report the bootstrap over experiments
   only. One trained seed cannot separate the effect of the loss from the effect of the seed.
   The stored pilot predictions of seeds 1 and 2 give the size of a seed-only difference for
   every statistic in the report, at 2 percent of the cap.

10. **Scoring path.** Both arms: the stored prediction of one seed, rendered by the frozen
    recipe's renderer with no cross-cell blend and no ceiling, the height correction fitted
    leave-one-cell-out for the frozen recipe (the same file for both arms), chr1, chr8 and chr21,
    then the frozen scorer. The height correction was fitted for the unchanged model with the
    blend, so the squared-error measures of the coarse arm may carry a small handicap; the two
    correlations do not depend on it much. 43 of the 45 validation experiments have a model
    prediction; the other two are fills on the board and are unchanged here.

11. **The training job is slow; resume once, and score the coarse arm on chr21 only.** At
    2:07 of elapsed time the run was at step 4,400 of 20,000 (`log.jsonl` on Fir: 6,891 s of
    training, about 1.5 s per step; the base runs took 0.34 to 0.95 s per step). The job will hit
    its 5:50 limit near step 13,300. Training resumes exactly from the 15-minute checkpoint.
    Reserved so far 74.6 CPU-h. Options: (a) resume (12 CPUs x 3:15 = 39 CPU-h) and score the
    full pilot (54.5 CPU-h): 168 CPU-h, over the cap of 130; (b) resume and score chr21 only
    (43 tasks x 2 CPUs x 0:10 = 14.3 CPU-h), with the unchanged model, seeds 0, 1 and 2, rendered
    again on chr21 alone so that both arms share the code path (1.2 CPU-h): 129.1 CPU-h;
    (c) score the unfinished checkpoint. Chosen: (b). An unfinished run under a cosine schedule
    is not comparable to a finished one, and the cap is hard. chr21 has 1.87 million scored bins
    against 17.6 million for the three pilot chromosomes, so every statistic is noisier, and the
    projection onto the genome-wide board is weaker. Scoring chr1 and chr8 as well needs about
    40 CPU-h above the cap; that is a request in the report. The slow pace is not explained:
    the coarse term adds three small tensor operations per step.

12. **Comparison against the mean of three seeds, in units of seed noise.** Options: one seed
    against one seed with a bootstrap over experiments, or the coarse arm against the mean of
    seeds 0, 1 and 2 of the unchanged model with the seed standard deviation beside it. The
    second, on the coordinator's note and on the measured seed spread (`pilot_board.tsv`: 0.019
    on the projected board score, 0.047 on broad active marks). `analyze.py` states the statistic.

13. **A shape diagnostic of the stored predictions (0.25 CPU-h).** The 25 bp Pearson correlation
    of the coarse arm fell on every group while the 1 kb and 5 kb correlations did not. Options:
    report the fall without a cause, or read the stored chr21 predictions of four targets
    (`diag_shape.py`, numpy only). The diagnostic found the cause (`diag_shape.tsv`), which decides
    how the result is read, so it was worth the last of the cap.

14. **Finding on entry 3: holding the per-bin size fixed was not enough.** The pooled size
    n_pool = S^2 / sum(mu_i^2/n_i) still depends on how the predicted mean is spread inside a
    block. The gradient of the coarse term therefore reaches the mean through n_pool: a spiky
    mean inside a block lowers n_pool, which widens the pooled distribution and fits the
    over-dispersed block sums better. The trained model did exactly this. The correct form holds
    the whole of n_pool fixed (computed from stopped means and sizes), or uses a Poisson
    likelihood of the sum. This is a proposal in RESULT.md; it is not implemented or run here.

15. **The fix: a fixed pooled size, not a Poisson likelihood.** New key
    `loss_multiscale_fixed_size` (default false, bit-exact). Options: (a) the pooled size from
    stopped means and stopped sizes, (b) a Poisson likelihood of the block sum. Both make the
    term a function of the block sum only and both are unbiased for the block mean. (a) keeps the
    weighting of the per-bin Negative Binomial term, where a high-count block counts less, and
    keeps the logged values comparable with the first run; (b) would give high-count blocks more
    say than the per-bin term gives them. Chosen: (a).

16. **One weight per scale, 1 / block size: 0.125, 0.025, 0.005.** `loss_multiscale_weight` now
    accepts a list. Reason: each scale then counts as a total log-likelihood per bin, and the
    gradient check shows the result: gradient norms 0.475, 0.468 and 0.441 for the three scales
    against 0.452 for the per-bin term (`gradcheck_unchanged.tsv`).

17. **Entry 14 is corrected.** The gradient check shows that moving a whole block's mean onto
    one bin raises the first run's coarse term slightly on average, so "a spiky mean pays" is not
    true in general. The first run's term does have a gradient on the shape inside a block (0.6%
    to 1.8% of its squared gradient at the unchanged model), and it was also about 10 times the
    per-bin gradient. Both are candidate causes of the comb; the run does not separate them.
    RESULT.md section 4 states both. The retrain design has a shape gate for this reason.

18. **No fine-tune pilot.** A short fine-tune of the unchanged checkpoint under each form would
    separate the two causes for about 12 CPU-h. It is training, and the coordinator's order is
    no training before the PI rules. It is listed as an option, not run.

19. **Retrain submitted (PI ruling 2026-12-18), with an 8 h training limit and the full-pilot
    scoring held back.** The design reserved 144 CPU-h with a 6:30 training limit. The
    coordinator asked for at least 8 h, because one run of this size took over 9 h on a contended
    node. Options: (a) 8 h and all scoring now: 96 + 14.6 + 51.6 = 162 CPU-h, over the 144;
    (b) 6:30 plus a chained resume: more reserved than (a); (c) 8 h, the chr21 prediction and
    scoring and the shape diagnostic chained by dependency (110.6 CPU-h), and the chr1 and chr8
    scoring (51.6 CPU-h) submitted only after the shape gate is read. Chosen: (c). The gate must
    be read before the full scoring in any case, and the full scoring then needs 18 CPU-h above
    the 144, which the report asks for.

20. **The retrain's store reuses the first run's recipe copy.** The renderer finds a prediction
    by the run name in the recipe. The retrain's store (`store_fixed_chr21`) holds a link from
    the first run's name to the retrain's seed 0, so the same `recipe_coarse.json` in the kit
    renders it. Options: a new recipe copy (needs a new kit, 8 minutes), or the link. The
    rendered values do not depend on the run name. Scores go to `scores/fixed_s0_chr21`.

21. **The retrain's training job hit its 8 h limit (2026-12-19); nothing resubmitted.** Facts
    from Fir (`sacct`, `run.json`, `log.jsonl` of the run): node fc30625, checkpoint at step
    16,372 of 20,000 (130,976 windows), written one minute before the limit; 0.83 to 1.6 s per
    step up to step 11,000, then 1.7 to 6.5 s per step. The job used 78.8 of its 96 CPU-h (82%),
    the same share as the fast continuation job of the first run (86%), so the processes were
    busy, not waiting: the node gave less work per CPU-second. The node had 186 of 192 CPUs
    allocated. The cause is not proven. The chained chr21 array was cancelled by the scheduler
    and the diagnostic failed on the missing predictions. The coordinator decides the resume.

22. **Shape gate on the unfinished retrain (step 16,372 of 20,000): passed; resume submitted.**
    `diag_shape_fixedpartial.tsv` (in that file the arm named `coarse` is the retrain's
    checkpoint): lag-1 autocorrelation of the stored chr21 prediction 0.995 (H3K36me3), 0.992
    (H3K27me3), 0.995 (H3K4me3) and 0.992 (DNase-seq), against 0.994 to 0.996 for the unchanged
    model and 0.00 to 0.27 for the first coarse run. The variation of the mean with the position
    inside an 8-bin block is 0.0003 to 0.0008, as for the unchanged model. The gate was fixed
    at 0.9. Approved by the coordinator on 2026-12-19: resume at 12 CPUs x 4:00 with fc30606 and
    fc30625 excluded, then by dependency the chr21 scoring and the diagnostic on the finished
    model; cap of the retrain 225 CPU-h reserved.

23. **Full-pilot scoring of the retrain submitted (2026-12-19).** The shape gate passed on the
    finished model (`diag_shape_fixed.tsv`). One array predicts and scores chr1, chr8 and chr21
    together in its own store, at 0:35 per task (50.2 CPU-h), so that the retrain is rendered on
    the same three-chromosome path as the three baseline seeds of `pilot_scores.tsv`. Options:
    chr1 and chr8 only, merged with the chr21 scores (correlations do not add across renders, so
    this was rejected), or all three again (10% more prediction). The limit of 0:35 keeps the
    retrain at 225 CPU-h reserved; the earlier arrays of this size took at most 0:32.

24. **Rerun of three timed-out scoring tasks (2026-12-19).** Tasks 33, 34 and 35 of the
    three-chromosome array hit 0:35 during prediction on two slow nodes (chr1 alone took 1,320 s
    there), so no prediction of theirs was kept. They are one H4K20me1, one H3K36me3 and one
    H3K9me3 experiment. Rerun under a new name at 1:00 per task (6.0 CPU-h; the coordinator
    raised the retrain cap from 225 to 231). The interim tables `pilot40fixed_*.tsv` hold the 40
    scored experiments against the three baseline seeds restricted to the same 40.

25. **Final verdict (2026-12-19).** All 43 experiments scored on chr1, chr8 and chr21
    (`pilotfixed_*.tsv`). Rule of RESULT.md section 8: condition 1 met narrowly on the broad
    active marks (+0.0194 at 5 kb against 0.018), not on the repressive marks; condition 2 met;
    condition 3 failed (sharp-mark squared errors +31% to +42%). Outcome named by the rule: a
    trade, halve the weight, no more seeds. My recommendation in RESULT.md section 10 is not to
    spend the halved-weight retrain, because the projected board score is tied (0.279 against
    0.280) and the repressive marks did not move. The PI rules.
