# t396 iteration 2, chunk A6: probe reading, GPU form and training budget

Date: 2026-11-29. Kit: `/project/def-maxwl/mforooz/onion_kit/SC2A6` (git 99b191e8, clean). The probes ran from kit `SC2A5`.

## Probe state

Read with `sacct -X -j 6934774,6934775,6934776,6934777` on 2026-11-29 00:30 UTC.

| job | arm | form | state |
|---|---|---|---|
| 6934775 | start_in_count_out (kernel head) | slice | COMPLETED, 00:34:33 |
| 6934777 | count_in_count_out | slice | COMPLETED, 00:14:24 |
| 6934774 | start_in_count_out (kernel head) | full | PENDING (Priority), never started |
| 6934776 | count_in_count_out | full | PENDING (Priority), never started |

Each slice probe trained 2000 windows (250 steps, batch 8, seed 0, lr 1e-3, 1 worker). Every loss was finite. Measurements are in `budget.tsv`. Sources: `run.json`, `log.jsonl` and `train_<job>.out` under `/scratch/mforooz/sc396/it2/probe/<arm>__slice/`, and `sacct`.

## Gate (g): the slice form is ruled out

The projection uses training seconds only (`log.jsonl` `wall_seconds` at 2000 windows; staging happens before training and is not in it). The full run is 160,000 windows, i.e. 80 x the probe's 2000 windows.

- Kernel head, slice: 1422.41 s x 80 = 113,793 s = 31.61 h per run. This is over the 12 h bar of gate (g).
- count_in_count_out, slice: 452.96 s x 80 = 36,237 s = 10.07 h per run.

The slowest arm projects to 31.61 h > 12 h, so gate (g) picks the `full` form. Slice totals for reference: 9 kernel-head runs = 284.5 slice-h; 9 count-count runs = 90.6 slice-h.

## Settings of the 36 runs (decision D28)

- Form: `full`, i.e. `--gres=gpu:h100:1`.
- `--time=12:00:00` (b2 band). Neither full probe has started, so no full-form measurement exists. A task that times out resumes from `ckpt.pt` when the foreman resubmits the same command; each resubmission is a new row in `train_jobs.tsv` with `resume_of` set.
- `--cpus-per-task=12`. `train_arm.sh` sets `--workers` to allocated CPUs - 1, so 12 CPUs give 11 data-loader workers, the `full` form of the plan. The slice probes used 2 CPUs at 10-16% CPU efficiency, but they ran 1 worker on a 1/7 GPU; the full GPU is faster, so the loader must feed more windows per second.
- `--mem=48000M`. The slice probes hit 10,194,824 KB MaxRSS, i.e. 99.6% of their 10000M limit, so their true need is unknown and at least 10 GB with 1 worker. Each extra worker holds its own open h5 handles and batch buffers. 48000M is 4.7 x the slice cap and equals 12 CPUs x 4000 MB, the per-core rule.
- `--exclude=fc10713,fc10715`, `--account=def-maxwl`, `--export=ALL`, job names `sc_train_<arm>`.
- Staging per task (from the slice probes): kernel head 129.28 GB in 138.8 s; count arm 63.55 GB in 68.8 s, into `$SLURM_TMPDIR`.

## Budget against the stop bar

The full-form wall per run is pending. The stop bar is 400 GPU-h in total for `full`.

- If the full GPU gives no speed-up over the slice (worst case), the arms with measurements need 9 x 31.61 = 284.5 GPU-h (kernel head) and 9 x 10.07 = 90.6 GPU-h (count-count). The two unmeasured arms would then add more, and the total would exceed 400 GPU-h.
- One submission round with every task at its 12 h limit costs 36 x 12 = 432 GPU-h, which is over the bar.
- The plan's estimate was 36 x 3 h = 108 GPU-h.

The foreman must read the real full-form rate from the first tasks and recheck the 400 GPU-h bar before any resubmission.

## Progress check (first 30 minutes of each array's first task)

```bash
ssh -o BatchMode=yes fir 'for d in /project/def-maxwl/mforooz/t396/factorial/runs/*__lr3e-4/seed0; do echo $d; tail -1 $d/log.jsonl 2>/dev/null | cut -c1-200; done'
```

Rate = `windows_seen / wall_seconds` from the last line; projected wall = 160,000 / rate. Job logs: `/project/def-maxwl/mforooz/t396/factorial/logs/<arm>/train_<array>_<task>.out`.

## CPU reference

The read-start run trained on 12 CPUs took 39,212 s for 80,000 windows = 130.7 CPU-h, so 160,000 windows = 261 CPU-h per read-start run on CPU (plan ground truth).

## Observations

- The first logged train loss (step 1, one batch) is lower than the step-250 loss in both probes (0.7734 to 1.0522; 0.6813 to 0.9308). Two log points of single batches are not a trend; `log.jsonl` holds no `heldout_loss` entry in 250 steps.
- GPU peak memory was 836 MB (kernel head) and 502 MB (count-count), far under one slice's 10 GB.
