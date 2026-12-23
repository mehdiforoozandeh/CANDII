# t434 gz2: full-scale trainings of the variants from the second gazing session

Queued on Fir on 2026-12-22 (evening, MST), before the two-week outage. Branch
`exp/t434-gz2-variants`. Evidence for each variant: `git show
origin/exp/t434-gaze2:cruxvault/results/t434/next/gaze2/GAZE2.md`. Choices: `DECISIONS.md` (G1 to
G17). Jobs: `JOBS.tsv` (budget columns) and `CHAIN.tsv` (name, job id, depends on, purpose).
No job had started when this file was written. Every result below is a plan, not a result.

## Terms

- **Baseline**: the holiday `base` config, i.e. the final recipe (`context_bins` 1024, 4 levels,
  `batch_size` 8, 160,000 windows = 20,000 steps).
- **Twin**: the train-plus-validation copy of a training. Only a blind entry reads it.
- **Validation board**: the challenge's validation board (45 experiments), recipe v2, model alone
  and blended with the neighbor-cell ridge. **Board (4)**: our imputation, correction and
  calibration board, one row per seed.
- **Core**: the genome-wide prediction of one experiment by one model, before rendering.

## The variants, in the order they were queued

Each variant has seeds 0 and 1, and each seed has a train-only run and a twin. Variants 1 to 4 also
have seed 2. Every config is the baseline plus the keys named.

| # | name | the change, in plain words | config keys | evidence (gazing report) | seeds |
|---|---|---|---|---|---|
| 1 | `longctx` | The model reads 102 kb per window in place of 25.6 kb, with one more down-sampling level. | `context_bins` 4096, `n_levels` 5, `batch_size` 4, `windows_seen` 80,000 | Conjecture 3: the model loses most to the ridge at 5 to 25 kb on long-domain marks; 33 of 51 blind targets are broad histone marks. Never trained before. | 0, 1, 2 |
| 2 | `coreassay` | The loss counts the 8 blind assays and the control fully, and the other 27 assays at one tenth. The 27 stay as inputs. | `loss_track_scale` | Conjecture 2: the blend's gain on validation sits in assays that are not on the blind boards. | 0, 1, 2 |
| 3 | `blindtask` | Variant 2, and in half of the training windows the visible inputs follow the blind boards' input profile (mostly 1 to 3 assays). | variant 2 + `mask_scheme` profile, `mask_profile`, `mask_profile_prob` 0.5 | Conjecture 1: 43 of 51 blind targets have at most 3 input assays. The mask alone was a tie once (crux t407). | 0, 1, 2 |
| 4 | `longctx_coarse` | Variant 1 with the coarse loss and the multi-scale inputs of the queued `coarse_ms` variant. | variant 1 + `multiscale_input`, `loss_multiscale`, `loss_multiscale_weight`, `loss_multiscale_fixed_size` | Conjecture 3, limits: window length and the 25 bp loss are the two candidate causes. | 0, 1, 2 |
| 5 | `avgdrop` | In 30% of the training windows the cross-cell Average input is hidden (set to zero). | `average_drop_prob` 0.3 | Conjecture 5 (weak): blind cell types are further from every other cell type. | 0, 1 |
| 6 | `reqdrop` | In training, each track's covariates are replaced by one learned "unknown" vector with probability 0.3. | `covariate_dropout` 0.3 | Conjecture 4: 48 of 51 blind targets are outside the training range on read length, lab or platform. | 0, 1 |
| 7 | `longctx2048` | Variant 1 at half the length: 51 kb per window. | `context_bins` 2048, `n_levels` 5 | Report: "a second copy at `context_bins` 2048". | 0 |

Not queued, by instruction: a larger model alone.

Two variants differ from the report's text. (1) `longctx` trains 80,000 windows at batch 4, not
160,000 at batch 2 (DECISIONS G1): the optimizer steps equal the baseline's and a slow node still
fits the time limits. (2) `reqdrop` uses the existing, tested key that drops a track's whole
covariate row on both sides; the report describes four output-side fields (DECISIONS G12).

## What was tested on the laptop

- `python tools/golden.py check` gave 0 ULP against a recording made on `origin/exp/t434-holiday`.
- `tests/test_minicandi_gz2_keys.py` (27 tests): `loss_track_scale` absent equals the default loss
  bit for bit, the weighted mean is correct, a scale of 0 gives zero gradient, bad values are
  refused; `average_drop_prob` 0 leaves the batches unchanged, 1 hides only the Average, 0.3 hides
  it in about 30% of the windows; every config differs from the baseline only in its named keys
  and names no old table; the long-context model fills a board (4) prediction store at the
  relation of the real run (4 windows per region, inference batch 4).
- The loss, dataset, mask-profile and golden test files that the change touches: 123 passed.
- `build_check.py` (output `build_check.txt`), all 14 configs: the model builds at the real
  context length and batch size, runs two forward and backward steps with finite loss and
  gradients, and `tools/minicandi/train.py` trains 2 steps, stops, resumes from `ckpt.pt` plus
  `train_state.pt` for 2 more steps and writes `DONE`. Synthetic tables.
- Step time, 4 threads: baseline 0.41 s, long context 0.84 s (2.05 times). Peak memory of the model
  process: 1.07 GB and 1.52 GB.
- The pack script on a temporary folder tree.

## What is unverified on Fir

No gz2 job ran before access closed, and there is no smoke job (DECISIONS G5). Unverified:
(1) the real-data keys of every config (`nodedup_base_view`, `average_h5`, the track table,
`train_on_validation`), which are the baseline's and which the final trainings used; (2) the
wall time of a long-context training (estimate 7.6 h on a normal node, over 33 h on a slow one;
limits 24 h + 24 h + 12 h with exact resume); (3) the cores of a long-context model with the stride
2048 (the option is new; the tiling function and a stride of half the context are covered by
existing tests at small size); (4) 5 levels on real data; (5) `covariate_dropout` with the
measurement-model head at full scale; (6) the seed-2 board (`cores3` links) and the pack job.
A failed variant fails alone: no job of one variant waits on another variant's success.

## Where each result will be in January

All under `fir:/scratch/mforooz/t434/gz2`. `<V>` is a variant name, `<k>` a seed.

| result | file |
|---|---|
| training | `runs/<V>_{trainonly,trainval}/seed<k>/` (`ckpt.pt`, `run.json`, `log.jsonl`, `DONE`, `train.out`) |
| validation board, seeds 0 and 1 and their mean | `board/<V>/BOARDS.tsv`; per entry `board/<V>/entry/{seed0,seed1,ens_arithmetic}_{alone,blend}/board_validation.tsv` and `entry_files.tar` (the 45 per-experiment score files) |
| validation board, seed 2 and the 3-seed mean (variants 1 to 4) | `board/<V>_3seed/BOARDS.tsv`, entries `seed2_*` and `ens_arithmetic_*` |
| board (4), one row per seed | `runs/<V>_trainonly/seed<k>/p256_sv/scores.json` |
| cores | `cores/<V>_trainonly/{seed<k>,ens_arithmetic}.tar` (one tar per source after the last job; a folder with 92 files if that job did not run); 3-seed mean in `cores3/<V>_trainonly/ens_arithmetic.tar` |
| logs | `logs/` (one appended file per job group), `guard/guard.log` |

Check first: `ls runs/*/seed*/DONE | wc -l` (34 when every training finished) and
`cat board/*/BOARDS.tsv`.

## Advice of the gazing session for January

Read every variant on two more readings, because variants 2 and 3 lower the plain validation board
on the 24 other-assay experiments by design.

1. **The 18 core-mark validation experiments.** The kept files are enough: each
   `entry_files.tar` holds the 45 per-experiment score files (`scores/validation_<track>.tsv`).
   Take the rows of H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3 and H3K36me3. No new job.
2. **The thinned validation set of t406** (`cruxvault/results/t406/sparse/`, inputs cut to the
   blind profile). The kept files are enough to compute it, but it needs new prediction jobs: the
   cores here were predicted from all inputs. The checkpoints (`runs/<V>_trainonly/seed<k>/ckpt.pt`)
   and the kit are kept for that. For a long-context model pass `CORE_STRIDE=2048`
   (`longctx2048`: 1024).

Also read `longctx`, `longctx_coarse` and the holiday `coarse_ms` by mark group at 1 kb and 25 kb,
not only at 25 bp (report, conjecture 3).

## Blind boards

Nothing blind was registered or queued. `BLIND_COMMANDS.txt` holds the ready commands and the look
names for the PI to register.

## What is queued (verified by one `squeue` at 18:14 MST, 2026-12-22)

459 jobs, 2,527 queued tasks, 80,835 CPU-h of reserved time (sum of the caps in `JOBS.tsv`; the cap
for this work is 97,000). Every ledger id was in the queue and no queued `t434_g_` job is missing
from the ledger: 34 trainings waited on priority, 424 jobs waited on a dependency, the guard ran.
34 trainings = (6 variants x 2 seeds + 4 third seeds + 1 copy at 2048) x 2 (train-only and twin).
The listing is on Fir: `/scratch/mforooz/t434/gz2/logs/squeue_after_submit.txt`.
`longctx2048` has one seed, so its "seed mean" is a mean of one; that case is unverified.

## Second passes

`longctx` and `coreassay` (seeds 0 and 1) have second-pass arrays, as the holiday chain. Every chain
queued later has one sweeper job per second pass: the same job body over the task ids in a serial
loop (`slurm/t434/gz2_sweep.sh`, DECISIONS G18). Reason: the cluster's job table was full that
evening and every array task needs a slot at submit time. A sweeper's log lines start with
`--- sweep`.

## Budget and files

- CPU-h: the sum of the `cpu_h_cap` column of `JOBS.tsv`; the submitter refuses above
  `GZ2_CAP` = 97,000 (coordinator, after the PI raised the limit to 260,000), and every submission
  passed `python -m tools.t434.budget gate`.
- Files on Fir scratch (estimates from the holiday chain's counts): the kit is 1,130 entries.
  Before the last job, 28 core stores of 92 files exist (2,576). Board (4) keeps at most one
  store (1,705 files) and the validation-board phase runs one variant at a time (about 1,100
  unpacked files). Worst case about 8,000 files if every collect succeeds, more if collects fail.
  After the pack job about 2,700 remain. The gz2 guard holds pending `t434_g_` jobs at 975,000
  files on the project and releases them below 950,000.

## Old tables

Every table path of the chain is passed by the submitter and is under
`/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34` (training tables) or the fixed
`eic_v1_7_acc34of34` evaluation set, Average and track table. `grep -E "t434_rebuild/|eic_v1_[0-6]"`
gives 0 hits in the gz2 configs and in `submit_gz2.sh`. The kit as a whole is NOT at zero: 114 of
its files hold such a string (old tools of other tasks, docstrings, comments). In the job bodies
that this chain runs, the hits are comments, plus two defaults of `fusion_job.sh` (`TABLES`,
`AVERAGE`) that the submitter always overrides (DECISIONS G14).
