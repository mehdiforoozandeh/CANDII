# t434 C12 decisions (eDICE on the ICC board)

2026-12-14, builder of chunk C12. Code: `competitors/edice/icc/run_icc.py` (reuses
`competitors/edice/edice_torch` unchanged), launcher `slurm/t434/rival_edice.sh`, store and metric
jobs through `slurm/t434/rival_score.sh` with kit T434C12.

1. **Panel columns: the scorer's training base views** (`ds.train_base` of the identity run, every
   row `in_eic == train`). Options: these, or every training row (replicates and views). Chosen:
   base views, because plan I9 says "base views" and the Average reads the same set.
   `build_panel` refuses a non-training column and any column that is an item target; a test
   records every read and checks that no validation library is read.
2. **Panel rows: every bin of the 256 scored regions and the 16 fit_regions** (272 x 16,384 =
   4,456,448 bins), the plan's position panel. Validation libraries never enter, on any region.
3. **Value: arcsinh(count x REF / depth)**, depth = 2**log2_depth of the row's C' (as the
   position average scales), REF = median depth of the panel. Options: this, or eDICE's own
   arcsinh(-log10 p). Chosen: counts, because plan I9 trains rivals on extension counts and the
   store needs a mean count. Prediction: mu = sinh(max(pred, 0)) x depth_target / REF. The model
   minimises MSE in arcsinh space, so mu is closer to a median than a mean on skewed bins; the
   per-assay NB size fitted by `rival_store` absorbs part of this. This is eDICE's own loss, kept.
4. **Supports at prediction: every panel column**; targets: the (cell, assay) of each item target
   and control target. The target cell's other validation libraries (the scorer's job inputs) are
   not supports, so no validation value enters the model at any stage. Every target's cell and
   assay have training columns (checked on Fir: 44 targets, none missing).
5. **Masking: round(N x 120 / 1032) targets per bin**, the paper's rate (the PI's 2026-08-25 EIC
   ruling gave 31 of 267 by this rule).
6. **Training length: a step count fitted to the cap, not the paper's 50 epochs.** 50 epochs over
   4.46 M bins is about 870,000 steps; the cap (107 CPU-h, `tools/t434/budget_caps.tsv`; the
   brief says 110) holds a few thousand on CPU. `runall.sh` sizes the batch from the probe's
   measured s/step and projected prediction time, after reserving 16 CPU-h for the store and
   35.7 for the metric phase, and stops when fewer than 4,000 new steps fit. Final weights, no
   selection (as the Roadmap gate). This is a deviation and travels with the row.
7. **One seed (211, the reference's).** The ICC board's tie rule gives a one-seed rival the other
   row's seed SD (plan I8).
8. **Identity run: t408 train-only seed 0**, as the Average (C10 D2), so the request list, the
   training set and the pair files match; the store copies the Average's pair files
   (`--pairs-from`) when its store is finished.
9. **CPU form: 8 CPUs, 32000M** for every eDICE job (4000 MB per core); the probe reads the panel
   with 8 forked readers.
