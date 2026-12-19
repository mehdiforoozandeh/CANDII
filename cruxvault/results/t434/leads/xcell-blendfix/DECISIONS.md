# Decisions of the blend-fix lead (2026-12-18)

All entries were written before any score of this lead existed, except where an entry says otherwise.

1. **Sets.** Paired-end proxy set: the paired-end validation H3K9ac experiment (three-seed mean core), and the
   left-out training libraries of the existing fold model whose run type is paired-ended or mixed and that have a
   ridge prediction. Control set: the single-ended left-out training libraries with a ridge prediction (fold
   model, seed 0, pilot chromosomes). Options: add in-sample paired-end training libraries (rejected: the
   three-seed model fitted them). Reason: only never-fitted libraries give an honest test.
2. **Candidate forms and their rules.** v_m is the model's core, v_r the ridge's core, blend(w) =
   expm1(w log1p(v_m) + (1 - w) log1p(v_r)). All statistics are taken over the scored chromosomes pooled.
   - `model`, `blend_0.625`, `blend_0.25`, `ridge`: today's forms at model share 1, 0.625, 0.25, 0.
   - `coreridge`, `coreridge_blend_0.25`, `coreridge_blend_0.625`: the ridge refitted with every training count
     track first moved to the core scale (single-end deduplicated tracks: Poisson inverse of the kept share,
     mu0 = -2d ln(1 - mu / 2d), u = mu / 2d capped at 0.9; every track scaled to the reference extension
     200 bp); the prediction is a core at d = 200 and the model's rendering applies the target's processing.
   - `qmap_blend_0.25`, `qmap_blend_0.625`, `qmap_ridge`: shape from the blend, height from the model. The
     bins take the model's own core values by the rank of the blended core (quantile map onto the model's core
     distribution).
   - `top1scale_blend_0.25`: the blend multiplied by one number so that the mean of its top 1% bins equals the
     mean of the model's top 1% bins.
   - `lowonly_blend_0.25`: the model's core in the model's top 5% bins, the blend elsewhere.
   - Blend only for broad active and repressive marks: computed from `model` and `blend_0.25` by mark group.
   - `matchedridge_blend_0.25`: the ridge fitted only on fit cells whose track of the target assay has the
     target's run-type class (single-ended, or paired-ended/mixed). Run only on the proxies, because it is the
     unchanged ridge for almost every single-ended target. Run type as a covariate is not identifiable: each of
     the five regressors has one target library.
   - Own forms: `meanfix_blend_0.25` (the ridge's core multiplied so that its mean equals the model's core
     mean, then blended) and `qmapridge_blend_0.25` (the ridge quantile-mapped onto the model's core
     distribution, then blended).
   No form has a tuned hyperparameter. The fixed constants (5%, 1%, 0.9, 200 bp) were set here, before scoring.
3. **Measures.** Correlation, best slope (covariance over the variance of the rendering), squared error over
   the variance of the official track at the form's shrinkage factor, and the organizers' combined rank of the
   forms among themselves on the frozen scorer's eight measures. Differences are paired per library with the
   standard error over libraries.
4. **Shrinkage factor of a form.** The recipe's rule (mean of max(r, 0) per mark group) applied to the
   left-out training libraries of other cell types under that form. No validation experiment enters it. The
   error measures are exact quadratics in the factor, so each form is scored at factors 1, 0.6 and 0.3.
5. **Selection.** The best one or two forms are chosen on the training-library sets only (control set must not
   lose to `blend_0.25` beyond one SE; paired-end proxies must not lose to `model`). The validation experiments
   are scored after the choice.
6. **Compute plan.** Stage 1 (about 52 CPU-h reserved): ridge refits and scores of the 47 left-out training
   libraries and of the two validation experiments of the paired-end cell type. Stage 2: the pilot validation
   board of the chosen forms. Reason for staging: the cap of 90 CPU-h counts reserved time.
7. **Count-track check (added after the units probe, before any score).** The probe showed that one input
   track of the paired-end validation cell type (H3K4me3, ENCSR539TKY) is near empty on chr8. A scan of every
   pooled base training count track by chromosome was added (`scan.py`).
8. **After stage 1 (2026-12-18).** Facts from stage 1 and from two sibling leads: one training library (H3K4me3
   of the paired-end-rich myeloma cell line) has reads on 4 chromosomes only and the stored ridges read it; the
   official tracks were made from at most 30 million tags (ChIP-seq) or 50 million (accessibility). Choices:
   (a) every new ridge refit excludes the defective library (`--drop`); stored ridges are used only for targets
   whose fit rows do not name that cell type and whose assay is not H3K4me3; (b) forms carried to the validation
   pilot board, chosen on the left-out training libraries by rule 5: `meanfix_blend_0.25` and
   `coreridge_blend_0.25`, next to `model`, `ridge`, `blend_0.25` and the shape-only form `qmap_blend_0.25`;
   `top1scale_blend_0.25` failed rule 5 on the paired-end H3K4me1 library, `lowonly_blend_0.25` kept none of the
   gain; (c) each form is scored at the recorded depth and at the capped depth; (d) the genome-wide rerun of the
   two validation experiments of that cell type was dropped (the sibling design lead has the genome-wide
   numbers; the cap of 90 CPU-h does not allow both). Options not taken: refit all training-library ridges
   without the defective library (about 15 CPU-h more; instead the 15 affected training libraries are left out
   of the clean comparisons).
9. **No rerun of the two failed ridge tasks (2026-12-18).** 8 of 43 validation experiments lack the core-space
   ridge (5 sharp or other active marks, 2 broad active, 1 repressive). Options: rerun inside the raised cap, or
   compare on the 35. Choice: compare on the 35, paired. Reason: the core-space ridge is a tie or worse on the 35
   (board value +0.016, SE 0.015), on every mark group, and on the 29 clean training libraries; 8 more
   experiments of mixed groups cannot turn it into the proposal.
10. **Proposal form.** The mean-matched blend, chosen by rule 5 on the training libraries at both depths before
    the validation scores were read.
11. **Genome-wide board of the mean-matched blend: arms and decision rule (2026-12-18, written before any
    genome-wide score of this lead).**
    - Code path: `gwboard.py` (one path for all arms): three-seed mean core, the frozen recipe's control, no
      ceiling, shrinkage toward the mean of the scored bins, frozen scorer (`SE.score`, then `collect` with
      the two Average fills), 11 entries.
    - Arms: plain blend at model share 0.25; mean-matched blend at shares 0.25, 0.375 and 0.625; each at the
      recorded depth and at the capped depth (30 M tags ChIP-seq, 50 M accessibility). An experiment at or
      below the cap takes its recorded-depth score at the capped depth when the factor is the same.
    - Mean match: the ridge's core is multiplied by sum(model core) / sum(ridge core) over the 23 scored
      chromosomes. Both sums come from predictions; no number comes from the target experiment's signal.
    - Shrinkage factors: per form and per depth, the recipe's rule (mean of max(r, 0) per mark group) on the
      left-out training libraries of other cell types, pilot chromosomes (tables of `analyze2.py` and the new
      scores of the shares 0.375 and 0.625). No validation experiment enters.
    - Ridges: refitted genome-wide without the defective library for the 11 validation targets where it can
      enter as a single track (fit rows that name its cell type as target, fit cell or neighbor: 10; H3K4me3
      targets: 3, of which 2 are among the 10). The other 32 keep the stored genome-wide ridge; there the
      defective library can enter only as one of about 30 members of the H3K4me3 cross-cell average.
    - Model-alone arms: taken from the diagnosis lead's boards, not rescored.
    - Baseline check: one unaffected experiment scored on this code path as the plain blend with the stored
      board's own factors must equal the stored board's score file.
    - Decision rule: the mean-matched blend at share 0.25 is confirmed if, at both depths, its board mean is
      not above the plain blend's by more than the board noise (0.005) and the paired-end H3K9ac experiment
      does not rank worse than under the plain blend. Otherwise it is not confirmed and the plain blend or the
      shape-only blend stands. The share is not chosen on the validation board: the shares 0.375 and 0.625 are
      reported, and a change of share would have to win on the clean left-out training libraries (mean
      combined rank among the three shares, capped depth).
    - Second item (the mean match with the core-space ridge): pilot chromosomes only, because the core-space
      ridges exist only there; 35 validation experiments and the training libraries; scoring only.
12. **Changes to entry 11 before the genome-wide array (2026-12-18, still before any genome-wide score of an
    arm).** (a) The capped depth is the run-type cap of the diagnosis lead: 30 M tags for single-end and mixed
    ChIP-seq, 60 M for paired-end ChIP-seq, 50 M for accessibility. (b) Two arms without shrinkage were added
    at the capped depth: plain blend and mean-matched blend at share 0.25. (c) One set of training-fitted
    factors per form, fitted at the capped depth, is used at both depths (`factors_gw.json`); options: a
    separate recorded-depth set (rejected: the factor is a correlation, which moves by less than 0.01 with
    depth, and one set lets 17 experiments below the cap reuse their recorded-depth score). The factors come
    from training scores at the uniform 30 M cap; one paired-end training library would differ under the
    run-type cap. (d) The arm "mean-matched blend at share 0.375, recorded depth" was cut: at 5 CPUs per task
    (measured peak memory 17.7 GB) the full set would reserve 181 CPU-h against 176 free; the cut follows the
    stated priority (shares third, recorded depth second). (e) The memory probe agreed with the stored board
    to 1.2e-7 relative, not exactly, because the probe held the ridge's core in single precision; the code now
    reads it in double precision as the stored path does, and a second probe checks exact agreement.

## 13. Analysis of the genome-wide board (2026-12-19)

- Choice: the board means of section 8 come from `analyze3.py`, which ranks each arm's per-experiment score files among the 10 published entries with the ranking code of the room-for-improvement analysis (`room_diag/board_analysis.py`). The two experiments filled by the cross-cell average take the stored values, as on every stored board. Options: wait for the frozen scorer's own `collect` job (pending in the queue at the time), or compute locally. Reason: the local route reproduces the stored boards (0.2557, 0.2957) and the diagnosis lead's four means, and the collect job stays as a later check.
- Choice: the model-alone rows are the diagnosis lead's (uniform cap), not rescored at the run-type cap. Reason: the coordinator's instruction not to duplicate; the two caps differ on one validation experiment.
- Choice: the recommended recipe leaves the shrinkage rule open. Options: training-fitted factors, no shrinkage. Reason: the validation board may not choose it, and the left-out training libraries split (squared error lower without shrinkage in 29 of 45 libraries, mean log ratio +0.024).
- Choice: the decision rule of entry 11 is applied as written; the mean-matched blend at share 0.25 is confirmed.
