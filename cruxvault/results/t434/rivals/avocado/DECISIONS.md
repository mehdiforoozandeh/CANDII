# t434 C11 decisions (Avocado on the ICC board)

2026-12-14, builder of chunk C11.

1. **Training columns are the scorer's training base views** (`ds.train_base` of the identity
   run, the t408 train-only seed 0, as C10). Options: those, or every train-split view. Chosen:
   the base views, because they are the tracks the Average is built from and plan I9 names "base
   views, extension counts". Every column must be an `in_eic == train` row, else `FairnessError`;
   the control assay is a column too, because the dispersion fit and the store need a prediction
   for the control target.
2. **One reference depth.** Avocado fits one value per (cell, assay, position), and the libraries
   differ in depth. Each column is rescaled to the median training depth (counts x ref / 2**C'
   depth); a prediction is rescaled to the target's own C' depth. This is the depth rule of the
   Average (`PositionAverage`), so the two rivals differ only in the model.
3. **Position panel = 256 scored regions + 16 fit regions**, packed by the rule of
   `index.region_layout` (5 kbp grid kept, no coarse factor shared by two regions): 4,456,448
   trained slots (272 x 16,384).
4. **No checkpoint selection.** `train.py --select-every` would score validation libraries, which
   the ICC board scores. The last epoch is kept.
5. **Epochs: 60** (README section 3, the joint-fit recipe), overridable by `T434_C11_EPOCHS`.
6. **The probe is a rate probe, not a full epoch.** A laptop timing (4 threads, 300 tracks, batch
   128) gave 1.6 s per step, i.e. about 13 s per 1,024-position step: one epoch of 4,352 steps is
   about 60 CPU-h, so a one-epoch probe would spend most of the cap to learn one number. The probe
   runs `train.py --smoke-steps 40` on 16 CPUs after building the panel and records steps/s;
   `runall.sh` projects the training cost from it and stops when it is above 130 CPU-h.
