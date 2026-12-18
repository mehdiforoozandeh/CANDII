# Decisions of the cross-cell design agent (2026-12-18)

Each entry: the choice, the options, the reason.

1. **Run one measurement in a design round.** Options: design from the record only; or measure the
   split of the blend's gain into shape and height. Chosen: measure. Reason: the brief's central
   question (is the ridge in a processing-free space) had a code answer but no size, and the stores
   needed already existed. Cost 0.8 CPU-h used, 3.5 reserved, of a cap of 10.
2. **Quantile matching as the shape-only blend.** Options: match the mean and SD of the log core;
   scale to the model's top 1%; full quantile matching. Chosen: full quantile matching over the
   pilot chromosomes, ties broken by the model's value. Reason: it removes every difference of value
   distribution, so what is left is rank order only.
3. **Correlation as the shape measure, raw R2 with no shrinkage as the height measure, floored at
   -1.** Options: run the frozen scorer for a board value; or direct measures. Chosen: direct
   measures. Reason: the programme brief prefers paired direct measures to a one-seed board mean,
   and the scorer run would have passed the cap with the other reads. The board value is listed as
   not determined.
4. **Pilot chromosomes only, 43 experiments, the three-seed mean core, the recorded processing, the
   recipe's control, no ceiling.** Reason: the same setting as the blind-risk checks, so two of its
   numbers serve as the second route.
5. **Job shape.** 9 array tasks of 5 experiments, 1 CPU, 4000M, 20 minutes, after a one-task smoke
   run. Reason: 95 s per experiment in the smoke run; reserved time stays under the cap.
6. **Cell-type holdout set for the plan.** Options: both paired-end cell types out; one out. Chosen:
   NCI-H929 out and KMS-11 in, plus trophoblast cell, DND-41 and K562. Reason: with both out the
   model would keep one paired-end histone library, which is a harsher case than the blind set;
   with one out it keeps 6. A second fold can swap the two.
7. **Far end of the scale first.** Options: test the encoder (step 3) or the fitted row (step 4)
   first; or the lookup (step 5). Chosen: the lookup. Reason: the arm exists and needs no code, and
   a null result prunes three steps with one run.
8. **No helper agent was used.** Reason: the reading fitted in one context.
9. **The skills `slurm-hpc` and `hpc-workspace` were not loaded.** Reason: the job reused the
   header and environment lines of a job that had completed on Fir the same day
   (`/scratch/mforooz/t434/leads/blindrisk/code/job.sh`), and the memory notes on Fir were read.

## Follow-up round, 2026-12-18 (two experiments without training, cap 50 CPU-h)

10. **Rules of the processing test, fixed before any score.** They are the rules of DESIGN.md
    section 3.1 and round 1a, unchanged: the ridge is safe for processing when its paired-end
    minus single-end correlation difference is within 2 SE of zero and its mean log best-slope
    difference is below log 1.25 in size; the input contamination is real when the correlation
    rises by more than 2 SE after the paired-end inputs are replaced by their single-end views.
11. **The processing test scores the ridge alone.** Options: the ridge alone; the blend. Chosen: the
    ridge alone. Reason: the ridge never reads the target library, so every library is a clean
    test; a blend needs a model that never fitted the library, and such a model exists for 3 of
    the 20 (the sibling agent covers those).
12. **Truth of each view.** Chosen: the observed counts of the view, passed through the same frozen
    conversion and the same class-average control as the prediction. Reason: the training
    libraries have no scored truth track; the same conversion keeps the two sides comparable.
13. **Defective experiments are removed.** ENCSR539TKY and ENCSR806XIU (the run record's
    `dropped_defective` list) are never a target, an input, a fit track or a member of an average.
    This leaves 19 target libraries.
14. **The board comparison uses the pilot chromosomes and the projection on record.** Options:
    genome-wide (about 41 CPU-h reserved, 20 GB per task); pilot chromosomes (about 6 CPU-h).
    Chosen: pilot chromosomes, with the frozen scorer's pilot path and the projection to the
    genome-wide board of the bigger-model and attention leads. Reason: the cap; the projection
    error is at most 0.006 on the two arms with a known genome-wide board.
15. **Kit for the board comparison.** The kit of the bigger-model lead, because it holds the pilot
    scorer entry point; its recipe, blend and ridge files have the same md5 as the kit of the
    design round.
16. **A third small job was added.** The ridge of the two KMS-11 validation experiments was refitted
    without the defective H3K4me3 library (1.33 CPU-h reserved). Reason: the coordinator asked to
    check that fault before the cell type is interpreted, and the stored ridge of both experiments
    read the defective library.
17. **The attenuation control was added after the scores were seen.** It is marked as exploratory in
    RESULTS.md. It does not change the verdict of rule 10.
