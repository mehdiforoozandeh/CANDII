# t434 C21 decisions (scoring of the fork 5 enrichment-strength arm)

The arm is the trained model of `../fork5_strength/` (`tools/minicandi/strength_input.py` over
`tools/minicandi/mm_head.py`): each library's normalized strand cross-correlation, standardized on
the training base rows, fed as an output covariate. This chunk scores it; it trains nothing.

D1, 2026-12-15. The assay-median mode is predicted from a copy of the run directory, not from the
environment variable. Options: (a) set `T434_STRENGTH=assay_median` in the job environment, (b) copy
`O/runs_t434/strength_trainonly/seed0` to `O/runs_t434/strength_trainonly_median/seed0` with the same
`ckpt.pt` and a `run.json` whose `config.strength_mode` is `assay_median`. Reason: the one submitter
of core stores is `slurm/t434/submit_core.sh` (plan interface I2), which this chunk does not own, and
it passes only `CHECK_COUNTS`, `CHECK_OUT` and `STATS_TABLES` to the job. `strength_mode` is a
documented config key that `strength_input.py` reads at model build (line 163), so option (b) changes
no repository file outside this folder and needs no environment plumbing. The two run directories
share one checkpoint, so the two modes differ in the fed z and in nothing else. The separate run name
also keeps the two core stores apart, which `core predict` requires.

D2, 2026-12-15. The ICC board is submitted by this folder's `runall.sh`, not by
`slurm/t434/submit_icc.sh`. Options: (a) the plan's interface `submit_icc.sh`, (b) this folder's own
submitter, as `../fork13/runall.sh` does. Reason: `submit_icc.sh` hard-codes kit `T434C9`, which does
not hold `tools/minicandi/strength_input.py` (checked on Fir, 2026-12-15), so the predict shards of
the strength run would fail to build the model; it also hard-codes its ledger to
`cruxvault/results/t434/icc/JOBS.tsv`, outside this chunk's owned set. Option (b) uses kit `T434C21`
(this branch) and the same job bodies `slurm/onion_eval/predict.sh` and `slurm/onion_eval/score.sh`
with the same environment that `submit_icc.sh` sets, so the scores stay comparable with
`../../icc/scores/`.

D3, 2026-12-15. The assay-median arm is compared at seed 0 against the strength arm's own seed 0, not
at the 3-seed ensemble of I7. Options: (a) train-free prediction of all 3 seeds under the median mode
(2 more core arrays, about 92 CPU-h of reservation), (b) seed 0 only. Reason: the chunk's scope is
seed 0 for the median mode, and the C21 cap of 500 CPU-h does not hold (a) beside the ICC board. The
seed-0 pair is the exact contrast anyway: one checkpoint, two fed values of z. `ARM.tsv` labels the
median rows with their own set string, so they are never read as an I7 ensemble verdict.

D4, 2026-12-15. A one-member `core mean` writes the median run's `ens_arithmetic` store.
Options: (a) a symlink from `ens_arithmetic` to `seed0`, (b) `core mean --seeds 0 --rule arithmetic`.
Reason: `tools.t434.arms score` always reads an `ens_<rule>` core, and `submit_core.sh` submits a mean
job only for 2 or more seeds. Option (b) uses the real tool, writes the real `members` attribute, and
costs about one CPU-minute per track. The median grid's `seed0` rows are the ones the report reads.

D5, 2026-12-15. Per-seed tables are scored for the own-strength run (`--seeds 0,1,2`), the median run
at seed 0 only. Reason: the seed noise of the delta against the default needs the arm's and the
default's per-seed entries, and `../default/grid/` already holds the default's seeds 0, 1 and 2. The
grid step costs about 18 CPU-h for 43 targets with 3 seeds (measured: `../default/cost.tsv`), so the
per-seed renders are cheap next to the cores.

D6, 2026-12-15. Caps are reserved from measurement, not from the plan's table. Core arrays: the base
core probe measured 1.022 CPU-h per target on 2 CPUs (`../../valpilot/probe.tsv`, job 10528296_0,
MaxRSS 5.10 GB), so 43 targets cost about 44 CPU-h per seed; this chunk reserves 46. ICC: the base's
seed-0 ICC measured 261.6 CPU-h (Fir jobs 10527932, 10528557-87, 10528668; shards 25.9 to 36.7 CPU-h,
mean 29.1; metrics 29.0), so the 8 shards are reserved at 31 each and the metrics job at 31. This
folder's `runall.sh` stops before any submission whose cap would push the sum of this folder's
`JOBS.tsv` `cpu_h_cap` column above 500, the C21 row of `tools/t434/budget_caps.tsv`.

The reservation is tight. Measured, the chunk needs about 498 CPU-h of caps: ICC 279 (8 x 31 plus
31), cores 189 (4 arrays x 45, two core means, one progress check, one probe), grid 29, ICC progress
check 1. Expected actual spend is about 456 CPU-h (ICC 262, cores 176, grid 18), so the overflow risk
is in the safety margin, not in the work. Step 2 of `runall.sh` stops the chunk if the core probe
measures more than about 1.03 CPU-h a target, because then 4 core arrays no longer fit beside the ICC
board. If that stop fires, the C21 row of `budget_caps.tsv` has to rise or a core array has to go;
this folder changes neither on its own.

D7, 2026-12-15. No step of this chunk touches the blind split. The core jobs run `--split val`, and
the ICC board's eval set `eval/eic_v1_3/evalset.json` has `include_blind` false (read on Fir,
2026-12-15). The PI ruling of 2026-12-15, that a blind library takes its assay's training median
strength, therefore binds no step here; it is a rule for the blind entry of a later chunk.
