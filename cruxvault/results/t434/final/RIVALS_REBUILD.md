# Rivals of the imputation, correction and calibration board: rebuild on the complete dataset

Written 2026-12-21 by the scoring-chain agent, on the coordinator's ruling: every board result
comes from models trained on the complete dataset (tables `eic_v1_7_acc34of34`). All four rivals
in `../rivals/` were fitted on tables `eic_v1_3` (`../next/EVIDENCE.md` section 9), and the new
board version `icc.p256.v1_7` refuses their rows. This file lists what each rival needs, what it
cost before, and what was started.

## 1. Shared inputs, all present or queued on Fir

| input | old value (`eic_v1_3`) | new value |
|---|---|---|
| evaluation set | `/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json` | `/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json` (sha256 `f2b197f2...`) |
| identity run (decides the request list and the tables hash; its checkpoint is never read) | `runs_t408/rcp_combo_w2x_unet_ext_mm/seed0` | `/scratch/mforooz/t434/final/runs/final_mm_nd_trainonly/seed0` (its `run.json` exists since training started) |
| pair reference baselines | `eval/eic_v1_3/baselines` | `/scratch/mforooz/t434/final/icc/baselines` (Fir jobs 12316563, 12316615) |
| kit | `T434C10` to `T434C13`, `T434C11G` on `/project` | `/scratch/mforooz/t434/final/kit_T434F2` (Fir `/project` is at its file limit) |
| work root | `/scratch/mforooz/t434/rivals/<rival>` | `/scratch/mforooz/t434/final/rivals/<rival>` |
| ledgers | `../rivals/<rival>/JOBS.tsv` | `rivals/<rival>/JOBS.tsv` in this folder |

`slurm/t434/rival_score.sh` (the store and metrics submitter that every rival uses) now reads these
from `T434_RIVAL_*` variables. Its defaults are the old values. The settings for the new tables:

```bash
export T434_RIVAL_KITDIR=/scratch/mforooz/t434/final/kit_T434F2
export T434_RIVAL_EV=/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
export T434_RIVAL_BASE=/scratch/mforooz/t434/final/icc/baselines
export T434_RIVAL_RUN=/scratch/mforooz/t434/final/runs/final_mm_nd_trainonly/seed0
export T434_RIVAL_ROOT=/scratch/mforooz/t434/final/rivals
export T434_RIVAL_LEDGERS=cruxvault/results/t434/final/rivals
export T434_RIVAL_PREFIX=t434_frival_
export T434_RIVAL_STORE_TIME=6:00:00 T434_RIVAL_STORE_CAP=48
```

The other four submitters (`rival_chromimpute.sh`, `rival_edice.sh`, `rival_avocado.sh`,
`rival_gpu.sh`) still hard-code the kit, the evaluation set, the identity run and the work root of
`eic_v1_3`. They need the same seven variables before any training below can run. That edit was
not made, because no training was started.

## 2. Per rival

Costs are measured (`cost.tsv` = `sacct` ElapsedRaw x AllocCPUS over the rival's `JOBS.tsv`). The
new evaluation set is larger (74 imputation targets against 63; 1,588 correction pairs against
1,480), and the training tables hold 350 training tracks against 305, so expect 10 to 20 % more.

| rival | must be rebuilt | commands (`../rivals/<rival>/runall.sh`) | measured cost on `eic_v1_3` | cluster | status |
|---|---|---|---|---|---|
| the Average | the position average over the new training base views; per-assay dispersion fit on the new validation targets; prediction store; metrics | `bash slurm/t434/rival_score.sh store average --average`, then `bash slurm/t434/rival_score.sh metrics average <store id>` | 77.81 CPU-h | Fir, CPU | **STARTED**: store 12352492, metrics 12352504 |
| ChromImpute | position panel from the new tables (256 scored regions plus the fit regions, training libraries only); Convert and ComputeGlobalDist of every mark; GenerateTrainData, Train, Apply per target; dispersion fit; store; metrics | `bash slurm/t434/rival_chromimpute.sh probe`, then `... full`; `rival_score.sh store chromimpute --pairs-from <Average store>`; `rival_score.sh metrics chromimpute` | 66.88 CPU-h (cap 80) | Fir, CPU | not started |
| eDICE, CPU path | position panel; training (probe 1,000 steps, then the steps that fit the cap); prediction; dispersion fit; store; metrics | `bash slurm/t434/rival_edice.sh probe`, `train`, `predict`; `rival_score.sh store edice`, `metrics edice` | 80.22 CPU-h | Fir, CPU | not started; superseded by the GPU path |
| eDICE, published length | the same panel; 50 epochs (870,400 steps) on one GPU slice; prediction; dispersion fit; store; metrics | `bash slurm/t434/rival_gpu.sh probe edice`, `train edice`, `predict edice <train id>`, `store edice`, `metrics edice` | part of 132.95 CPU-h and 33.46 GPU-h (one 10 GB H100 slice) for both GPU rivals; eDICE train limit 24 h | Fir, GPU slice | not started |
| Avocado, published length | position panel; 60 epochs (261,120 steps) on one GPU slice; prediction; dispersion fit; store; metrics | `bash slurm/t434/rival_gpu.sh probe avocado`, `train avocado`, `predict avocado <train id>`, `store avocado`, `metrics avocado` | part of the 132.95 CPU-h and 33.46 GPU-h above; Avocado train limit 17 h | Fir, GPU slice | not started |
| Avocado, CPU path | as above on CPU | `bash slurm/t434/rival_avocado.sh probe`, `train`, `predict` | stopped at the probe on `eic_v1_3`: the projected training was above 130 CPU-h | Fir, CPU | not started; do not use |

Totals for the three trainings at their published lengths: about 67 CPU-h (ChromImpute) plus
about 133 CPU-h and 33.5 GPU-h (Avocado and eDICE on the slice), before the 10 to 20 % increase.
Each rival's own dispersion fit needs that rival's predictions, so no dispersion fit other than
the Average's can run before its training.

## 3. What was started, and why only that

The Average is the only rival with no training. Its two jobs reserve 84 CPU-h in the ledger
(`rivals/average/JOBS.tsv`: store 8 CPUs x 6 h = 48, metrics 36), CPU only, under the 150 CPU-h
allowance, and passed `python -m tools.t434.budget gate`. The metrics job waits `afterok` on the
store and on the two reference baselines. The store is kept on Fir, because every later rival
copies its pair files with `--pairs-from /scratch/mforooz/t434/final/rivals/average/store`.

ChromImpute was not started. Its measured cost (67 CPU-h) with the Average's (78) is 145 CPU-h,
under the allowance by 5 CPU-h before the expected increase, and it is a training, which the
ruling reserves for the PI.

## 4. Stamping the row

After the Average's metrics job ends:

```bash
rsync -a -e 'ssh -o BatchMode=yes' fir:/scratch/mforooz/t434/final/rivals/average/score/scores.json \
  cruxvault/results/t434/final/rivals/average/scores/average.json
python -m tools.t434.board_rows icc --board icc.p256.v1_7 \
  --scores cruxvault/results/t434/final/rivals/average/scores/average.json \
  --method <the Average's method slug on icc.p256> --kind <its kind there> --label "<label>" --out row.json
python tools/leaderboard.py add row.json --board icc.p256.v1_7 --method <slug> --version t434 --date <YYYY-MM-DD>
```

## 5. For the PI

1. Approve or decline the three trainings: ChromImpute (about 67 to 80 CPU-h), and Avocado and
   eDICE at their published lengths (about 133 to 160 CPU-h and 34 to 40 GPU-h on one slice).
2. Until they run, board 4 at version `icc.p256.v1_7` holds our model, the two reference
   baselines and the Average only.

## 6. Update 2026-12-21: trainings approved by the coordinator and started

The PI's standing rule (every board result from models trained on the complete dataset) covers
the three trainings. Sections 3 and 5 item 1 are superseded by this section.

- The four training submitters (`rival_chromimpute.sh`, `rival_avocado.sh`, `rival_edice.sh`,
  `rival_gpu.sh`) and the four drivers under `cruxvault/results/t434/rivals/` take the kit, the
  evaluation set, the tables, the identity run, the output root, the ledger folder and the job-name
  prefix from `T434_RIVAL_*`. With none set, every default is as before (`tests/test_t434_rival_env.py`).
- One command drives all three: `bash cruxvault/results/t434/final/rivals/runall.sh`. Each pass
  submits the next step of each rival, gated by the budget tool, and exits. The steps after a
  probe cannot be chained at submission, because each driver sizes the next job from the probe's
  measured rate.
- Settings are those of the first build: ChromImpute at its defaults; Avocado 60 epochs and eDICE
  50 epochs on one GPU slice. The CPU paths of Avocado and eDICE stop after the probe, which
  builds the position panel that the GPU jobs read.
- Submitted on Fir, job names with the prefix `t434_frival_`: ChromImpute probe 12353730
  (24 CPU-h reserved), Avocado probe 12353734 (48), eDICE probe 12353753 (32). Ledgers:
  `final/rivals/<rival>/JOBS.tsv`.
- GPU-h is recorded beside CPU-h in `final/rivals/gpu/GPU.tsv` and in each rival's `cost.tsv`.
- Scoring and the dispersion fit of each rival run through `rival_score.sh` on evaluation set
  `f2b197f2...`, and the row goes on board `icc.p256.v1_7` (section 4).
- Not yet done at this update: every step after the probes. Repeat the one command after each
  step ends.
