# t434 C21 decisions (scoring of the fork 5 enrichment-strength arm)

The arm is the trained model of `../fork5_strength/` (`tools/minicandi/strength_input.py` over
`tools/minicandi/mm_head.py`): each library's normalized strand cross-correlation, standardized on
the training base rows, fed as an output covariate. This chunk scores it; it trains nothing.

D1, 2026-12-15. The assay-median mode is predicted from a copy of the run directory, not from the
environment variable, and the mode is written into the CHECKPOINT, not into `run.json`. Options: (a)
set `T434_STRENGTH=assay_median` in the job environment, (b) copy the run directory and set
`config.strength_mode` to `assay_median` in its `run.json`, (c) copy the run directory and set that
key inside its `ckpt.pt`, keeping `state_dict` and every other key unchanged. Reason: the one
submitter of core stores is `slurm/t434/submit_core.sh` (plan interface I2), which this chunk does
not own, and it passes only `CHECK_COUNTS`, `CHECK_OUT` and `STATS_TABLES` to the job, so (a) needs
plumbing outside the owned set. Option (c) is the one that works. Option (b) does not: `load_run` of
`tools/minicandi/registry.py` builds the model from `config = dict(ck["config"])`, the checkpoint's
own config, and never opens `run.json`, so a run directory whose `run.json` says `assay_median`
still predicts in `own` mode. `tools/minicandi/strength_input.py` line 163 is right in itself; the
config it receives comes from the checkpoint. The rewritten checkpoint keeps all 204 state-dict
tensors equal tensor for tensor, the same `param_count` of 993,647, and the same `git_sha`,
`tables_sha256` and `windows_seen`, so `contract.check_ckpt` and the parameter-count check of
`load_run` both pass; only `config.strength_mode` differs. `run.json` is kept in step for a reader.
The fixed directory is `O/runs_t434/strength_trainonly_assaymedian/seed0`, a new name, so that the
first try's core store cannot be mistaken for it and `core predict` recomputes every track.

D1a, 2026-12-15, the record of the first try. `O/runs_t434/strength_trainonly_median/seed0`, its
43 cores under `/scratch/mforooz/t434/cores/strength_trainonly_median`, and the grid
`/scratch/mforooz/t434/fork5_strength_scores/grid_median` were produced under option (b) and are
therefore the `own` mode under another name. They are superseded, not deleted; `MANIFEST.tsv` names
them. The review caught it: the two per-target tables agreed on every column but `seconds`, and 10
of the 43 targets have a recorded strength of their own and should have differed. `report.py` now
refuses that output outright (D11).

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
seed 0 for the median mode, and the C21 cap of 700 CPU-h does not hold (a) beside the ICC board: two
more core arrays would add about 120 CPU-h of worst case to a plan that already reserves 695. The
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

D6, 2026-12-15, rewritten after the C21 review. Every gate request is the honest worst case, tasks x
CPUs x the job's own time limit, never the expected cost. This is the run-wide rule recorded the same
day as longrun decision D37. The first version of this folder reserved the expected cost (a core
array at 1.02 x the probe's measured CPU-h x 43) while giving the array a time limit of 1.5 x the
measured elapsed, so one hung array could have spent 87 CPU-h against a 45 CPU-h reservation; the
review measured the whole chunk's worst case at about 860 CPU-h against the 500 cap of the time (the
C21 row has since gone 500 to 560 to 700). The fix is not a
larger reservation. It is a tighter time limit: each step computes its limit as about 1.2 x its own
measurement, clamps that limit until the worst case fits the step's slice of the cap, and stops
rather than shrink the limit below 1.15 x the measurement.

The slices, and the arithmetic of each (also in the header of `runall.sh`): sunk 52 (core probe 1 x 2
CPUs x 1:30 = 3; ICC probe shard 8 x 6:00 = 48; log check 1 x 0:40 = 0.67); cores 246 (4 arrays x 43
tasks x 2 CPUs x a limit of at most 2,511 s, plus 2 core means at 2 x 1:00 and 2 checks); ICC 359 (14
shards x 8 CPUs x a limit of at most 10,350 s, plus the metrics job at 20 x 1:49:29 = 36.5); grid 38
(2 probes at 2 x 0:45, 2 batches of 42 tasks x 2 CPUs x a limit of at most 643 s, 2 checks, 1 mean).
The sum is 695 of the 700 CPU-h of the C21 row of `tools/t434/budget_caps.tsv`. `runall.sh` refuses
any submission that would take the sum of this folder's `JOBS.tsv` `cpu_h_cap` column above 700.

The measurements the limits come from. Core arrays: the base core probe ran 1,839 s on 2 CPUs,
MaxRSS 5.10 GB (`../../valpilot/probe.tsv`, Fir job 10528296_0), so 43 targets cost about 44 CPU-h a
seed and a limit of 1.2 x 1,839 + 300 = 2,507 s makes the worst case 60. ICC: the base's seed-0 board
measured 261.6 CPU-h over 8 shards and one metrics job (Fir jobs 10527932, 10528557 to 10528587,
10528668). Shards ran 25.9 to 36.7 CPU-h; the reservation uses the measured maximum, 36.7, not the
mean of 29.1, which is why a 16-way shard (half the work) is reserved at 23 and not at 15. The
metrics job ran 5,224 s on 20 CPUs (29.0 CPU-h); its limit of 1:49:29 is 1.2 x that plus 300 s.

D8, 2026-12-15. The ICC board runs in 16 shards, not 8. Options: (a) 8 shards at 8 CPUs and 32,000 MB,
as `submit_icc.sh` does, (b) 8 shards on more cores and more memory, (c) 16 shards at the same 8
cores. Reason: the base's 8-way shards peaked at 99.97 % of their 32,000 MB, and the strength arm adds
a covariate path, so (a) invites an out-of-memory kill. Fir allows 4,000 MB a core, so (b) would mean
more cores a shard and a worse worst case. Each 16-way shard holds about half the working set at the
same 8 cores, and its worst case under D6 is 23 CPU-h, so the board fits its slice. The split nests:
`slurm/onion_eval/predict.sh` gives request j to shard `j mod N`, so shard 0 of 8 is exactly shards 0
and 8 of 16. The probe shard already submitted under the 8-way split therefore covers 2 of the 16, and
`runall.sh` submits only the other 14. No request is predicted twice.

D9, 2026-12-15, a foreman ruling I am recording, not a choice of mine. `runall.sh` writes the
assay-median run directory (`O/runs_t434/strength_trainonly_median/seed0`) outside this results
folder. That is allowed, because a checkpoint and the prediction store it feeds cannot live inside a
tracked results folder: the vault contract caps a tracked file at 1 MB and `ckpt.pt` is 4 MB, and the
core store it produces is far larger. `MANIFEST.tsv` names both cluster paths in its `where` column,
so the folder still says where every byte it depends on lives.

D7, 2026-12-15. No step of this chunk touches the blind split. The core jobs run `--split val`, and
the ICC board's eval set `eval/eic_v1_3/evalset.json` has `include_blind` false (read on Fir,
2026-12-15). The PI ruling of 2026-12-15, that a blind library takes its assay's training median
strength, therefore binds no step here; it is a rule for the blind entry of a later chunk.

D10, 2026-12-15. `MANIFEST.tsv` names the software kit that ran every job. Options: (a) trust that
the kit on Fir matches this branch, (b) record the kit's commit sha. Reason: step 0 of `runall.sh`
pushes kit `T434C21` only when Fir lacks it and never refreshes it, so an edit here after the first
push leaves a kit that is not the reviewed body. Every run now copies the kit's own `.kit_stamp`
(written by `tools/onion_kit/push_kit.sh`: kit id, the commit sha, the count of uncommitted files at
push time, and the push time) into `kit_stamp.txt`, which `MANIFEST.tsv` hashes; `MANIFEST.tsv` also
carries a `kit` row whose sha256 column holds that commit sha. A reader can therefore name the code
that produced every number in this folder.

D11, 2026-12-15. `report.py` refuses to write a verdict it cannot have earned. Two guards, both
from the first try of the assay-median mode (D1a). First, if the two per-target tables it is about
to compare agree on every numeric column of every target, it stops: a comparison of a thing with
itself is not a result, and the first try wrote one with every delta exactly 0.0000 and identical
bootstrap intervals. Second, `mode_targets.tsv` records, for each of the 43 targets, whether its
library has a recorded normalized strand cross-correlation (`modes_differ` 1, ten targets) or takes
its assay's training median under both modes (`modes_differ` 0, thirty-three targets, which must
agree because both modes feed them the same z). The mode pair is written only when all ten of the
first group give a different raw R2; fewer means the mode is not reaching the model. The count of
differing targets goes into `FORK5S.md` beside the table, so a reader sees how much of the table is
a real contrast.

D12, 2026-12-15. The cap counts a finished job at its measurement and every other job at its
worst case. Options: (a) charge every job its worst-case reservation forever, (b) charge the
measurement once the job has finished. Reason: (a) is right at the moment of the gate, which is why
`JOBS.tsv` records the worst case and D6 keeps it, but it is wrong afterwards. The jobs of this
chunk finished at about 40 % of their time limits, so (a) charged 339 CPU-h for 188 CPU-h of work
and would have refused the ICC board under a 700 cap that the real work fits easily. `runall.sh`
writes `ledger_cost.tsv` each run, one row a job with its state, its measured CPU-h and what it
charges, and the guard sums the charge column. No gate request is ever an expected cost; only the
accounting of work already done is a measurement.

D13, 2026-12-15. `JOBS.tsv` was rebuilt from `sacct` on 2026-12-15, because the run that produced
the cores and the grids wrote its ledger in a checkout that never reached this branch. The 18 rows
carry the job names, ids, array shapes, CPU counts and time limits that `sacct` reports, and a
`cpu_h_cap` that is the worst case of each (tasks x CPUs x time limit) under D6. The ledger is
therefore a reconstruction, not a contemporaneous record; `ledger_cost.tsv` holds the measured cost
beside it.

D14, 2026-12-15. The calibration probe shard is rerun at 16 CPUs and 64000M on shard 1 of 16, a
shard no earlier job touched, for 2:00:00 rather than for a whole shard. The 8-CPU probe
(10802263, shard 0 of 8) ended TIMEOUT at 21,627 s of its 6:00 limit with MaxRSS 32,758,332 K,
99.97 % of its 32000M request, having stored 194 of its 197 requests. Its own log gives the rate:
50 requests at 5,237 s, 100 at 10,388 s, 150 at 16,934 s, so 104.7, 103.0 and 130.9 s a request
over the three windows. The rate got worse as the job ran, and two base shards of the same shape
(10527932, 10528587) peaked within 112 K of the same ceiling at 64 to 84 s a request. A ceiling the
job spends wall clock reclaiming against explains both readings; work that simply grew does not
explain the slowdown inside one job. Three choices of this rerun, with the reason for each.
First, shard 1 of 16 rather than 0 or 8, because `predict.sh` resumes request by request and the
timed-out job already stored almost all of shards 0 and 8 of 16, so those two would measure the
remainder and not a shard. Second, a 2:00:00 window rather than a whole shard, because the reading
wanted is MaxRSS and seconds a request, and the log prints a progress line every 50 requests, so a
window gives both for 32 CPU-h instead of the 72 that a full shard at 1.2 x its worst observed rate
would reserve. Nothing the window computes is thrown away: the store keeps it and the batch shard
skips it. Third, the batch is sized from that rate and stops rather than overrun the slice.
`runall.sh` step 3 refuses to submit if the peak again exceeds 99.9 % of the request, because a job
that grows into whatever memory it is given is not fixed by a larger node, and refuses if the slice
of 385 CPU-h allows a shard limit below 1.15 x the measured shard. The arithmetic to beat: the
board has 1,380 of its 1,574 requests left, so 15 shards at 16 CPUs cost 15 x 16 x 1.2 x 99 x
(s a request) / 3600 CPU-h, which is 348 at 40 s a request, 522 at 60, and 696 at 80, against a
slice of 385 less the probe's 32 and the metrics job's 37. Only a rate near 40 s a request fits,
which is what the probe measures.

D15, 2026-12-15. The calibration split stays 8 and the memory comes from the CPU count. The 16-way
probe of D14 (10850787) died after 112 s, exit 2, on a guard of the prediction store: "a prediction
store of another scoring (n_shards differ); use another --pred-store". The store was written under
n_shards 8, so no 16-way job may touch it, and a 16-way run would have discarded the 194 requests
the timed-out job stored. D14 treated the shard count as the way to relieve the ceiling. It is not.
On Fir memory follows the CPU count at 4000 MB a core, and the shard count only says how the 1,574
requests are divided. They are separate knobs, so a job can be shard 1 of 8 and still ask for 16
CPUs, which gives 64000M and 16 threads against the same shard of work and leaves the store valid.
That failed job also settled the memory reading. It peaked at 35,452,780 K, 33.8 GiB, during
staging alone, before it ran a single request. The 32000M those earlier shards were given is
31.25 GiB, below what this work touches at rest, so the three peaks within 112 K of that figure
were the cgroup ceiling and not a measurement of need. What the ceiling cost in rate is still
unmeasured; that is what the window probe reads.
The window probe is therefore shard 1 of 8, not shard 0. Shard 0 has about 3 of its 197 requests
left, so it would finish in minutes and report no rate; it gets a short limit of its own in the
batch instead. Shard 1 is untouched and gives a clean rate at 16 threads.
The threshold the rate must clear: the 7 full shards have 385 CPU-h less the probe's 32, shard 0's
8 and the metrics job's 37, which is 308. Seven shards of 197 requests at 16 CPUs, gated at 1.2 x
the measured shard under D37, cost 7 x 16 x 1.2 x 197 x r / 3600 = 7.355 r CPU-h, so r must be
41.9 s a request or better. The 8-thread job gave 103 to 131 s a request, so the board fits only if
16 threads and the lifted ceiling together buy a factor of 2.5 to 3.1. The equivalent threshold at
8 CPUs and 32000M is 83.8 s a request, which is where the base shards ran before this arm hit the
ceiling. If the measurement does not clear 41.9, step 3 stops and prints the number; the scope is
not trimmed to make it fit.
