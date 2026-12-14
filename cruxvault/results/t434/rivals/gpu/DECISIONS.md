# t434 C11g decisions (Avocado and eDICE on one GPU, plan decision D25)

2026-12-14, builder of chunk C11g. Code: `competitors/edice/icc/gpu.py`, launcher
`slurm/t434/rival_gpu.sh`, driver `runall.sh` here. Kit T434C11G.

1. **GPU: one MIG slice `gpu:nvidia_h100_80gb_hbm3_1g.10gb:1`, 1 CPU, 40000M.** Options: the
   slice, or a full H100. Chosen: the slice, because AGENTS.md invariant 13 permits no other gres
   spec. The Fir slice carries 1 CPU and 41G, so a larger request would bill as a bigger slice.
2. **GPU-h = walltime hours of one slice.** The budget ledger (`JOBS.tsv`) must keep the plan-I6
   header (`tools/t434/budget.py` rejects any other), so the GPU-h are in `GPU.tsv` (cap = time
   limit) and in `cost.tsv` (measured ElapsedRaw). `JOBS.tsv` counts the slice's 1 CPU, which the
   gate sees.
3. **The same panels as the CPU paths, never rebuilt.** Avocado reads C11's panel dir
   (`fir:/scratch/mforooz/t434/rivals/avocado/panel`, built by `icc.py panel` with the
   `panel_columns` guard). eDICE's GPU work dirs hold symlinks to C12's `panel.npy` and
   `panel.json`; `gpu.py` re-runs `run_icc.check_tracks` against the scorer's rows before any
   step. So no validation library, on a scored region or elsewhere, enters training.
4. **Avocado needs no new code.** `competitors/avocado/train.py` picks CUDA when it is present;
   `icc.py train` passes through. Its prediction stays on CPU (`icc.py predict` pins the CPU) with
   the C11 resources. eDICE needs `gpu.py`, because `run_icc.train_cmd` pins the CPU; it keeps the
   CPU checkpoint format, so `run_icc.py predict` (CPU, C12 resources) reads it unchanged.
5. **Length rule.** The probe measures s/step on the slice. Each model trains its recipe (Avocado
   60 epochs, eDICE 50 epochs = 50 x 17,408 steps) when (projection x 1.15 + 0.5 h load) fits
   24 GPU-h; otherwise the largest number of whole epochs (Avocado: `train.py` saves a checkpoint
   only at the end of the run) or steps (eDICE) that fits. The walltime is that projection rounded
   up, at most 24 h. `probe.tsv` holds the arithmetic.
6. **Row label = epochs read from the train log**, not the request: Avocado's final
   `after <step> steps` line over its steps/epoch; eDICE's final `steps_run` record. The score
   file is `scores/<rival>_e<epochs>.json`; `TRAINED.tsv` holds steps, steps/epoch and epochs.
7. **Store and metrics as C10's `rival_score.sh`** (same commands, kit T434C11G), under
   `fir:/scratch/mforooz/t434/rivals/gpu/<rival>/`, so the CPU rows of C11/C12 are not
   overwritten. The ledger is this folder's, so the names start `t434_gpu_`.
