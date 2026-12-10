# The synthetic-data idea

## Motivation

CANDI is conditioned on the experimental covariates of each track: depth, single-end or
paired-end, read length, deduplication, MAPQ threshold, pipeline, lab, platform, antibody and
donor. It can only learn a covariate effect that the training data shows. The EIC training data
is sparse in this covariate space. Most assays were sequenced with one or two setups. The blind
targets of the 2019 EIC use a setup (100 bp, paired-end, Snyder lab) that few training tracks
have. miniCANDI loses most blind rank on broad marks and DNase-seq. The model therefore meets
covariate values at test time that it has rarely or never seen in training.

Real data cannot fill this space. Under the EIC-fair rules we may not add outside experiments.
Reprocessing real experiments (the augmented views) covers only the knobs that a pipeline can
change after sequencing.

## Idea statement

Take one biological ground truth per assay type: the average signal of that assay over the
training set. Pass it through a set of controlled, science-based transforms, one per covariate
that CANDI accepts. Then sample counts from the result, with realistic noise. Each pass gives
one synthetic track whose covariates are known exactly. Many passes with different covariate
values fill the covariate space densely, with no sparsity and full coverage of every assay.

The ground truth is the eta of the negative binomial (NB) model, i.e. its mean before the
covariates act. In Max's formula-head work it is the fold enrichment before deduplication: the
core value that fixed formulas then render at a processing (sprint 27, EIC recipe report).

## Why start from the training average

1. The average already holds the real relation between DNA sequence and the epigenome:
   motifs, promoters, CpG islands, enhancers, broad domains and repeats are all in it. A
   generator that invents its own biology on real DNA (the planted generator of December 2026)
   holds only GC, CpG and repeat effects, and no motif grammar.
2. A synthetic track is then at least as good as the Average, which is a strong baseline on the
   EIC (it ranks first on the board for H3K4me3 in Max's sprint 27).
3. The generator then has one job: model the covariate effects. All of its design effort goes
   to the part that CANDI must learn and the real data lacks.

The average holds nothing specific to a cell type. Synthetic tracks teach covariate effects, and
the real tracks keep teaching cell-type effects.

## Vision

For every covariate that CANDI takes as input, the generator can render the ground truth as a
track at any value of that covariate, with the size of the effect measured on real EIC data. A
CANDI trained on real + augmented + synthetic data then handles a test track at any setup,
including setups absent from the real training data. Success is a decisive, seed-robust gain on
both selectors (sparse validation and the paired-end hold-out fold), then a better blind rank.

## Rules in force

- Fairness: train only on EIC training data, its augmentations, and synthetic data from priors.
  The average is an aggregate of training rows, so it is a prior. Choose everything on
  validation; never score the blind board.
- The 15 experiments of the paired-end hold-out fold, with every view and replicate, stay out
  of the average, the priors and every training set.
- A fix must pass two selectors: sparse validation and the paired-end hold-out fold.
- The final model trains on train + validation; choices are made on the train-only model.
- Report on three axes (imputation, correction, calibration) and the headline metrics, with
  seed noise.
- Quality: synthetic tracks must match real tracks on their count distribution (CDF), their
  aggregate profiles, and their correlation with real tracks (inside the range of real tracks'
  correlations with each other).
- Speed: the design, optimization and test loop must be fast enough to converge on a decisive
  answer in days.
