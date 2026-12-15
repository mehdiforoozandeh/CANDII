# t434 C23 decisions (blind entry 1, build phase)

Builder decisions, 2026-12-14. Each entry gives the choice, the options and the reason. No blind
row was read and no job was submitted in this phase.

1. **The registration is staged in `REGISTRATION.md`, not as draft rows.** Options: rows with
   status `draft` in `../prereg/LOOKS.tsv`; a staging file. Reason: `tools/t434/prereg.py` knows
   only `registered`, `submitted` and `reported`, so a `draft` row makes `prereg check` (A9) fail.
   The go step runs `prereg register` once per look (two dated sections, two rows), because the
   gate needs one marker per look.
2. **Gate stamp for compute nodes** (`tools/t434/core.py`: `stamp`, `check-look`, `read_stamp`).
   `core stamp --look ID` runs the existing git check (origin reachable, after `prereg gate` and the
   push of `LOOKS.tsv`) and writes `$T434_GATE_DIR/<look>.json` (default
   `/scratch/mforooz/t434/gate`). When that file exists, `check_look` reads it instead of git.
   Options for how the job finds it: an environment variable only (submit_core.sh passes no
   environment to sbatch); a path beside the targets file (`fusion blend` calls `check_look(look)`
   with no path); a fixed directory with an override. Chosen: the fixed directory. The stamp
   carries a sha256 of its own content, which detects an edit, not a forgery; the audit stays
   `prereg check` (registration commit on origin, before the gate, before every sacct Submit).
3. **The order check is `order.py`** (read-only), run by every blind mode of `submit_blind.sh`
   before any ssh. Rows named `t434_b1_ridge*` and `t434_b1_prep*` are exempt from the
   "registration older than the ledger" rule: they read training rows, the Average and the blind
   tables' metadata only, never a blind signal or truth (D3, D14).
4. **Class-typical C' of the blind cores = tables `eic_v1_3`** (D29, option a). `core_job.sh`
   passed no `--stats-tables`, so `core predict` would have taken the class-typical covariates
   from the training rows of the blind tables `eic_v1_3_blind_t399_cap50M` (2,394 rows; 66 more
   than `eic_v1_3`'s 2,328, first ENCSR000ENI; measured on Nibi 2026-12-14). Retry 1 adds a
   STATS_TABLES pass-through to `submit_core.sh` and `core_job.sh` (unset = unchanged; the
   dry-run output of three existing command lines is byte-identical, and a test checks the job's
   `core predict` line with and without it). `submit_blind.sh` passes `STATS_TABLES=eic_v1_3`, as
   the validation board and t406 E6 did.
5. **Slow Nibi nodes.** The 21 nodes of Max's sprint 27 handoff (section 4; all present in
   `sinfo` on 2026-12-14) are `--exclude`d on every sbatch of this folder. Retry 1 gives
   `submit_core.sh` an EXCLUDE pass-through (unset = no exclude, as before), so the cores get
   `--exclude` at submission; the `scontrol update` workaround of the first build is removed.
6. **Run copies `runs_t434/base_mm_nd_trainval_blindavg/seed<k>`** (`tools/t399/blind_run_dir.py`,
   the t406 E6 route): the checkpoint reads the blind Average, weights checked unchanged. A new run
   name because `submit_core.sh` needs `<run>/seed<k>`. The fusion and `recipe materialize` read a
   store view that names the ensemble `base_mm_nd_trainval` (the recipe's `trainval_run`).
7. **FREEZE.md lists none of these runs** (Nibi, 2026-12-14). `runall.sh` writes
   `FREEZE_ADDITION.md` (paths and checkpoint sha256) after the run copies exist; a person appends
   it under the PI's approval, as for the earlier entries.
8. **The Fir ridge was not run in this phase.** Expected about 153 CPU-h genome-wide (C22's
   estimate of about 3 CPU-h per target); worst case 383 CPU-h (51 x 6 CPUs x 1:15). Not cheap,
   and no genome-wide ridge rate is measured yet. It is the first job of the go step.
9. **Scoring = the scoring half of `fair_protocol score-raw`.** `score-raw` converts counts and
   then scores; here `recipe materialize` makes the raw track (the recipe's render) and the job
   calls the frozen scorer's `score` on `moesm2` and `moesm4`, then `score_ext.py collect --board
   blind`, `fair_protocol relabel-moesm4` and `tools/t399/board_stats.py` (the repository copy;
   md5 equal to the scorer's copy, 7516b958).
10. **Mixed control = `/scratch/mforooz/t406/F3/avg_control.h5`**, the file C22 used (each cell's
    own controls left out). Nibi has only `E5/avg_sum.h5`, which has no per-cell groups, so F3
    must be moved to Nibi by Globus (12.6 GB), with the blind Average (9.3 GB).
11. **One LOOK value for the jobs.** The cores, the blend and the scores serve both looks, so the
    jobs name `blind1_moesm2` and both LOOKS.tsv rows list every blind job id.
12. **Cores: 3 arrays at a throttle of 4** (at most 12 torch imports at once), seed 0 from task 1
    (task 0 is the probe). CPUs, memory and time come from the probe as in C22. STOP when the
    expected total is above the cap (1,750 CPU-h, entry 15).
13. **Checkpoints go Fir -> laptop -> Nibi** (4 MB each, as t406 E6 did); the Averages, the
    control file and the ridge outputs go by Globus.
14. **Fork 4 skip rule** (D30): read over the MOESM4 arm actually scored, the raw track. The
    quantile-normalized arm lost on validation and is not entered (`moesm4_qn` false).
15. **Cap 1,750 CPU-h** (D31; the build projection was about 1,690). `runall.sh` stops when the
    probe's projection is above it.

Blind looks so far: 30

## 2026-12-15, foreman: the first blind probe failed and was retried

Probe job 30424898 on Nibi ended FAILED after 48 s with
`FileNotFoundError: /project/def-maxwl/mforooz/ONION/runs_t434/mm_tracks_eic_v1_3_nd.tsv`.
The checkpoints' config names that measurement-model track table, 129,289 bytes, and step P2
copied only `ckpt.pt`, `run.json` and `DONE`, so the table was never on Nibi. Nothing was
predicted and no blind data was read: the job died while building the model.

Fixed by adding step P2b, which copies the table the same way as the checkpoints and checks its
md5 on both sides (Fir and Nibi now both read `39a359cabc385b409bfe2b4ec177f8c2`). The failed row
keeps its place in `JOBS.tsv` under the name
`..._blind_probe_attempt1_failed_missing_track_table`, so its reservation stays counted and the
canonical name is free for the retry.

The look is not spent twice. `prereg` counts a look, not a job, and both looks were already
`submitted` before this probe ran.
