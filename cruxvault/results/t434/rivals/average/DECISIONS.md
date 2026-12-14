# t434 C10 decisions (rival store adapter, the Average on the ICC board)

2026-12-14, builder of chunk C10.

1. **The Average's means come from the scorer's own position average.** Options: the scorer's
   `PositionAverage` (main `position_average`, leave-one-cell-out training base views, scaled to
   the target's C' depth), or a new average from the tables. Chosen: the scorer's, because the plan
   defines the Average as "the scorer's position average at the target's depth". The job's input
   tracks are dropped before the call; a test shows the means are equal with and without them.
2. **Identity run: t408 train-only seed 0** (`runs_t408/rcp_combo_w2x_unet_ext_mm/seed0`).
   Options: that run, or a t434 base run. Chosen: t408, because its config has the standard base
   views (the t434 base runs read pooled nodedup DNase-seq views, C7), so the scorer's training
   set equals the one behind `eval/eic_v1_3/baselines/position_average`. The run decides the
   request list and the tables hash; its checkpoint is never read.
3. **The NB size is fitted per assay on every scored item target and the control target**, not
   only the 43 leave-one-assay-out targets, because the store needs a size for the control item
   (assay `chipseq-control`). An assay carried only by a defective row is fitted on that row and
   listed in `fit.json` (`fit_on_defective_rows`). All fit targets must be validation libraries.
4. **Pair requests hold the scorer's depth-only scaling** (n, mu), so the rival's correction
   columns are the "no correction" reference by construction (gap closed 0). A later rival copies
   these files with `--pairs-from` (the arrays do not depend on the rival); the Average's store is
   kept on Fir for this (`ONION_KEEP_PRED_STORE=1`).
5. **Interface I9 gains `--run`, `mu_fit` and `prepare`.** `build` needs the run for the store's
   identity; the dispersion fit needs the rival's means at `fit_regions` (`mu_fit` in each
   `<track>.npz`); `prepare` runs average, fit and build in one job.
6. **Cost against the cap.** The plan's cap (30 CPU-h) is the t408 metric phase alone (28.5 CPU-h,
   16 CPUs at 125 GB, i.e. 8 GB per core). At the plan's 4000 MB-per-core rule the metric phase
   needs 20 CPUs (80000M) for 16 workers: about 35.7 CPU-h. The store job adds its own cost (at
   most 32 CPU-h by its limit). `runall.sh` submits the store job first, then stops before the
   metric phase when the measured store cost plus 35.7 is above the cap (`T434_C10_CAP` raises it).
