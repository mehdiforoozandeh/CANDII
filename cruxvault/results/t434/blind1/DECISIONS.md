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
4. **Blocker: class-typical C' of the blind cores.** `core_job.sh` passes no `--stats-tables`, so
   `core predict` would take the class-typical covariates from the training rows of the blind
   tables `eic_v1_3_blind_t399_cap50M` (2,394 rows) instead of `eic_v1_3` (2,328 rows, as the
   validation board; t406 E6 passed `--stats-tables eic_v1_3`). The blind tables have 66 more
   training rows (first: ENCSR000ENI), measured on Nibi 2026-12-14. Options: (a) a STATS_TABLES
   pass-through in `submit_core.sh` and `core_job.sh` (owned by C8); (b) accept the difference;
   (c) an own core submitter. `submit_blind.sh` refuses the cores until (a) lands, or until
   `ALLOW_BLIND_STATS=1` records choice (b). Recommended: (a).
5. **Slow Nibi nodes.** The 21 nodes of Max's sprint 27 handoff (section 4; all present in
   `sinfo` on 2026-12-14) are `--exclude`d on every sbatch of this folder. `submit_core.sh` has no
   exclude, so after it returns `submit_blind.sh` runs `scontrol update ExcNodeList` on each core
   array. Tasks that start in the seconds before that update can land on a slow node.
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
    expected total is above the cap of 1,590 CPU-h.
13. **Checkpoints go Fir -> laptop -> Nibi** (4 MB each, as t406 E6 did); the Averages, the
    control file and the ridge outputs go by Globus.
14. **Fork 4 skip rule note.** `../arms/RULES.md` reads the skip rule over both MOESM4 arms (raw,
    and quantile-normalized). Recipe v1 has `moesm4_qn` false, so this entry scores only the raw
    arm. The rule cannot be applied to the QN arm from this look alone.

Blind looks so far: 30
