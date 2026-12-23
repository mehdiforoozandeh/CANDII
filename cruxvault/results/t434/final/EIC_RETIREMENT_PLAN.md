# Retirement plan for the old versions of the challenge dataset

Date: 2026-12-22. Status: the PI approved the RETIRE NOW rows ("Yes, archive those"); they were
executed on 2026-12-22 between 17:25 and 17:30 MST. See "Execution record" at the end. Every other row is untouched.

## The current version

The current version is `eic_v1_7_acc34of34`. Its tables hash is
`00b1d61e53d75f2a874d32907cffdfdcc5cdf0aa5e318157d265b10d2a4f7f60`
(read from `fir:/scratch/mforooz/t434/final/runs/final_mm_nd_trainonly/seed0/run.json`,
key `tables_sha256`). I recomputed the hash from the 12 files on Fir with the rule of
`tools/minicandi/dataset.py::tables_sha256`; the result is equal. The sha256 of its `measurements.tsv` starts `ed7258e8`
(recomputed on Fir and on Nibi; equal to the value in its `CHANGES.md`).

The current version is 5 parts. All 5 parts stay.

| part | path on Fir | size | files |
|---|---|---|---|
| tables | `/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34` | 4.6 MB | 12 |
| evaluation set | `/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34` | 0.6 MB | 3 |
| counts, 2,816 measurement folders | named under `/scratch/mforooz/onion/measurements_ext`, `measurements_ext_v2`, `measurements_ext_t403` | 199.8 GB | 11,264 |
| averages | `/scratch/mforooz/t434/aux/eic_v1_7_acc34of34_nd_average.h5`, `..._nd_trainval_average.h5`, `/scratch/mforooz/t434_rebuild_v2/aux/eic_v1_7_acc34of34_average.h5` | 25.9 GB | 3 |
| genome | `/project/def-maxwl/mforooz/CANDI_STORE/genome` (through 2 links) | 0.9 GB | 8 |

Fact that limits the plan: 987 of the 2,816 measurement folders are symbolic links.
The links resolve into 5 count stores: `measurements_ext` (1,567), `measurements_ext_e3` (864),
`measurements_ext_v2` (270), `measurements_ext_audit` (100), `measurements_ext_t403` (15).
All 5 count stores are part of the current version. None of the 5 can be retired.

Copy on Solar: `/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root/<path on Fir>`
(links resolved to real folders). See the README in `solar:/project/compbio-lab/mfa76/eic`.

## How readers were searched

1. `squeue -u mforooz -h -o "%i|%j|%T|%o|%Z"`, one call per cluster. Fir: 416 queued or running
   job records. Nibi: only jobs of the other session (`epi4d_*`, `e4redo_*`, `cromwell_*`). Solar: none.
2. Fir job scripts in use (28 distinct): `holiday/kit` (329 records), `final/jobs` (25),
   `onion_kit/T434AUDITFIX` (22), `final/kit_T434F2` (10), `proto/train/kit` (4), `proto/render` (2),
   `holiday_blind/jobs` (1), guards, and the other session's `epi4d_build` scripts.
3. Every `run.json`, config json, `JOBS.tsv`, `*_job.sh` and `submit*.sh` under
   `fir:/scratch/mforooz/t434/{final,holiday,proto,next,holiday_blind,blind2}` (34 files, kits excluded):
   all dataset paths are of the current version, except one mention of
   `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3` in `proto`.
4. The executed scripts of each kit (`slurm/t434`, `slurm/onion_eval`, `slurm/minicandi`, `slurm/onion_kit`).
5. The repo on `origin/exp/t434-final-recipe`, `-holiday`, `-proto-train`, `-proto-render`:
   `cruxvault/results/t434/**/JOBS.tsv` (no dataset path in any), `tools/minicandi/configs/t434/`.
6. Symbolic links: `find -type l` in the current tables (0), in the resolved count folders (0),
   in `t434_rebuild_v2` (4 links into `t434_rebuild` and `/project`).

Limit of the search: the environment of a queued job is not readable (`sacct --env-vars` returned
nothing). `fusion_job.sh` has the defaults `TABLES=$O/tables/eic_v1_3` and
`AVERAGE=/scratch/mforooz/onion/aux/eic_v1_3_average.h5`. 24 queued jobs use `fusion_job.sh`.
A job that was submitted without `TABLES` in its environment reads the old version.
Each path that is a script default or that a kit config names is therefore "RETIRE AFTER THE OUTAGE".

## Fir (owner mforooz in all rows)

| # | path | what it is | size | files | readers found | action |
|---|---|---|---|---|---|---|
| F1 | `/scratch/mforooz/t434_rebuild_v2/tables/{eic_v1_4,eic_v1_4f,eic_v1_4fd,eic_v1_5,eic_v1_5r}` | intermediate tables of the second rebuild (2,870 rows each) | 3.5 to 4.5 MB each | 8 to 11 each | none found, searched: 1 to 6 above. `eic_v1_5r` is the base that `build_info.json` of the current version names (a record, no read). | RETIRE NOW |
| F2 | `/scratch/mforooz/t434_rebuild_v2/run1_aside`, `run2_aside`, `run3_aside` | three earlier attempts of the second rebuild. RISK: `run2_aside` and `run3_aside` hold tables with the current NAME and a different content (measurements sha `11e2ed72`, 2,771 rows). | 7.8 GB each | 55, 28, 55 | none found, searched: 1 to 6 | RETIRE NOW |
| F3 | `/scratch/mforooz/t434_rebuild/tables/{eic_v1_4,eic_v1_4f,eic_v1_4fd,eic_v1_5,eic_v1_5_acc30of34,eic_v1_6,eic_v1_6_acc30of34,eic_v1_6r}` and `/scratch/mforooz/t434_rebuild/eval/eic_v1_6_acc30of34` | tables and evaluation set of the first rebuild (30 of 34 accessibility experiments) | 30 MB in total | 98 | only the rebuild scripts in `holiday/kit/slurm/t434` name them (`eic_rebuild_all.sh` and others); no queued job runs these scripts | RETIRE NOW |
| F4 | `/scratch/mforooz/t434_rebuild` (the rest: `eic`, `catalog`, `work_snapshot_2026-11-17.json.gz`, `encode3*`, `aux`) | work folders of the first rebuild | 25 GB | 366 | `t434_rebuild_v2` links to `eic`, `catalog` and the snapshot | KEEP (the folder name must not change). Decide `aux` (16 GB, 3 files) in January. |
| F5 | `/scratch/mforooz/t406/pefold/tables/eic_v1_3_2_pf0` ... `pf4` | 5 fold tables of an old experiment on version 1.3.2 | 20 MB | 55 | none found, searched: 1 to 6 | RETIRE NOW |
| F6 | `/scratch/mforooz/t412/subset`, `/scratch/mforooz/t412/subset_work` | subset `eic_v1_3_1_c3` (source of the Solar copy of the synthetic-data work) | not measured (du timed out at 60 s) | 10,318 and 12 | none found, searched: 1 to 6 | RETIRE NOW by rename; tar in January as a job (10,318 files, size unknown) |
| F7 | `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3` and `/project/def-maxwl/mforooz/ONION/eval/eic_v1_3` | version 1.3 tables and the old evaluation set (`evalset.json`) | 4.2 MB and 28.6 MB | 11 and 21 | default `TABLES` of `fusion_job.sh` (24 queued jobs: `t434_b2_ridge`, `t434_fboard_*`, `t434_h_*`); named in `proto` | KEEP FROZEN (old evaluation set) |
| F8 | `/project/def-maxwl/mforooz/ONION/tables/{eic_v1,eic_v1_1,eic_v1_2,eic_v1_2_1,eic_v1_3_1,eic_v1_3_2,pilot_eic}` and `ONION/eval/{eic_v1,eic_v1_1,eic_v1_2,eic_v1_3_2,pilot_eic}` | tables and evaluation sets of versions 1.0 to 1.3.2 | tables 1.1 to 3.9 MB each; evaluation sets 0.5 to 39 MB each | 4 to 45 each | kit scripts name `eic_v1_3_2` and `eic_v1_2`; no run record names them | RETIRE AFTER THE OUTAGE |
| F9 | `/scratch/mforooz/onion/aux/eic_v1_3_average.h5`, `/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5`, `eic_v1_3_nd_trainval_average.h5`, `eic_v1_3_nd_trainval_blind_average.h5` | average tracks of version 1.3 | 8.6 to 9.3 GB each | 4 (+3 digests) | default `AVERAGE` of `fusion_job.sh`; 5 configs in `tools/minicandi/configs/t434` name the `nd` files | RETIRE AFTER THE OUTAGE (the blind one: KEEP FROZEN) |
| F10 | `/scratch/mforooz/onion/aux/{eic_v1_average.h5,eic_v1_2_1_average.h5,eic_v1_3_1_average.h5,eic_v1_3_2_average.h5,pilot_average.h5,t401_gate_eic_v1_2_average.h5}` | average tracks of older versions | 6.3 to 8.6 GB each, 46 GB in total | 6 | kit texts name them; no executed script default, no run record | RETIRE AFTER THE OUTAGE (a rename in January is instant; these are single h5 files, so no tar) |
| F11 | `/scratch/mforooz/onion/measurements` | count store of versions 1.0 to 1.3 (2,942 folders) | 264 GB | 15,079 | kit scripts name it (15 lines in `holiday/kit/slurm`); the current tables and the current blind tables do not | RETIRE AFTER THE OUTAGE; the tar must be a job (264 GB, about 30 to 60 min) |
| F12 | `/scratch/mforooz/onion/measurements_superseded`, `/scratch/mforooz/onion/measurements_t403` | replaced count folders | 2.8 GB and 1.7 GB | 184 and 78 | none found, searched: 1 to 6 | RETIRE AFTER THE OUTAGE (low value, same store family as F11) |
| F13 | `/scratch/mforooz/onion/{measurements_ext,measurements_ext_audit,measurements_ext_e3,measurements_ext_t403,measurements_ext_v2}` | count stores of the current version | about 200 GB used by the current rows | | all current jobs | KEEP (current) |
| F14 | `/project/def-maxwl/mforooz/DATA_CANDI_EIC` and `/project/def-maxwl/mforooz/CANDI_STORE/eic` | the dataset of the pre-CANDII model (npz tree, about 110 GB) and its chromosome store (54.94 GB per `STORE.md`) | not measured (/project) | about 1 M and 3 top entries | kit texts name them; `STORE.md` documents the store as live for `candi.store` | RETIRE AFTER THE OUTAGE, and only after the PI rules on it (see Decisions) |
| F15 | `/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE` | the published 2019 challenge tracks (scoring truth) | | | `holiday_blind` scorer, `score.sh` | KEEP (not a version of our dataset) |
| F16 | `/scratch/mforooz/t434/holiday_blind` (tables `eic_v1_7_acc34of34_blind_t434_cap50M`) | current blind tables | 5.4 MB | 12 | `t434_h_blind_*` | KEEP (current) |
| F17 | `/scratch/mforooz/t399` (`entry`, `val_pred`) | old blind entry code and validation predictions; no `blind` folder on Fir | | | kit scripts name `t399/entry/code` | KEEP FROZEN |
| F18 | `DATA_CANDI_EIC_H5`, copies of `DATA_CANDI_EIC` in `~/scratch` | | | | | not found: `ls /project/def-maxwl/mforooz` and `ls /scratch/mforooz` on 2026-12-22 |

## Nibi (owner mforooz in all rows; no t434 job is queued on Nibi)

| # | path | what it is | readers found | action |
|---|---|---|---|---|
| N1 | `/scratch/mforooz/t399/blind` (all: `tables/eic_v1_3_blind_t399`, `tables/eic_v1_3_blind_t399_cap50M`, `eval_tv`, `eval_tv_cap50M` with `FREEZE`, `store`, `cap`, `pred`, `v13`) | old blind tables, old blind evaluation set, old freeze file | the current blind tables read `t399/blind/store` (11 rows) | KEEP FROZEN |
| N2 | `/scratch/mforooz/t399/blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M`, `/scratch/mforooz/t399/blind/eval_tv_cap50M_v17`, `/scratch/mforooz/t434/final_blind` | current blind tables, evaluation set and freeze header | | KEEP (current) |
| N3 | `/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34` (2 files) | partial copy of the current tables; `measurements.tsv` sha `ed7258e8`, equal to Fir | | KEEP (current) |
| N4 | `/project/def-maxwl/mforooz/ONION/tables/{eic_v1_3,eic_v1_2_blind,eic_v1_2_blind_attempt1}`, `ONION/eval/eic_v1_2_blind*`, `/scratch/mforooz/onion/aux/{eic_v1_3_average.h5,eic_v1_2_blind_average.h5,eic_v1_3_blind_t399_average.h5}` | inputs of the old blind entries | none queued | KEEP FROZEN |
| N5 | `/project/def-maxwl/mforooz/ONION/tables/{eic_v1,eic_v1_1,eic_v1_2,eic_v1_2_1,eic_v1_3_1}`, `ONION/eval/eic_v1`, `/scratch/mforooz/onion/aux/eic_v1_average.h5`, `/scratch/mforooz/onion/evt_smoke/{tables,eval}/eic_v1` | old tables, one old average, one smoke set | none found: the Nibi queue holds only the other session's jobs; its job scripts name none of these | RETIRE NOW |
| N6 | `/scratch/mforooz/onion/measurements`, `measurements_superseded`, `measurements_t403` | old count stores | none queued; size not measured | RETIRE AFTER THE OUTAGE (job needed) |
| N7 | `/scratch/mforooz/onion/{measurements_ext,measurements_ext_t403,measurements_ext_v2}`, `/scratch/mforooz/t404/store` | count stores that the current blind tables read | | KEEP (current) |

## Solar (user mfa76)

| # | path | what it is | readers found | action |
|---|---|---|---|---|
| S1 | `/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34` | the complete current version (this task) | | KEEP (current) |
| S2 | `/project/compbio-lab/mfa76/t434_iter` | pilot subset of the current version (another agent) | that agent | KEEP, not mine |
| S3 | `/project/compbio-lab/mfa76/t412/data` (tables `eic_v1_3_2_c3`, 2,531 measurement folders, `arms`, `aux`), and the `tables` folders under `t412/synth`, `t412/fastloop*`, `t412/v6_work` | subset of version 1.3 and the synthetic arms built from it (synthetic-data work, 2026-12-08 to 12-11) | no job queued on Solar (`squeue --me` empty); the kits on Fir name these paths in texts only | RETIRE NOW by rename only (see below) |
| S4 | `/project/compbio-lab/EIC` | the 2019 challenge files (group data) | | NOT OURS: listed only |
| S5 | `/project/compbio-lab/CANDI`, `/project/compbio-lab/encode_data` | 2025 model folders and group data; no version of the challenge dataset | | NOT OURS / out of scope |

## Commands for the RETIRE NOW rows

Common form (run on a login node only where the tar takes seconds; `D` is the date 2026-12-22):

```bash
retire() {  # $1 = parent folder, $2 = folder name
  cd "$1" || return 1
  A="ARCHIVE_DO_NOT_USE_${2}_2026-12-22.tar"
  tar -cf "$A" "$2"                                              # no compression: tsv is small, h5 is compressed
  [ "$(tar -tf "$A" | grep -vc '/$')" = "$(find "$2" -type f -o -type l | wc -l)" ] || return 2   # entry count equal; reads the tar to the end
  tar -df "$A" -C "$1" || return 3                               # every byte equal to the folder
  rm -rf "$2"
  printf 'Archived 2026-12-22 as %s.\nDo not use. The current version is eic_v1_7_acc34of34\n(fir:/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34, tables sha256 00b1d61e...).\n' "$A" > "README_ARCHIVED_${2}.txt"
}
```

| row | commands | time | job needed |
|---|---|---|---|
| F1 | `for v in eic_v1_4 eic_v1_4f eic_v1_4fd eic_v1_5 eic_v1_5r; do retire /scratch/mforooz/t434_rebuild_v2/tables $v; done` | under 10 s | no |
| F2 | instant safeguard now: `cd /scratch/mforooz/t434_rebuild_v2 && for r in run1_aside run2_aside run3_aside; do mv $r ARCHIVE_DO_NOT_USE_$r; done`. Tar in January (23 GB, about 2 to 4 min). | rename: instant | tar: yes |
| F3 | `for v in eic_v1_4 eic_v1_4f eic_v1_4fd eic_v1_5 eic_v1_5_acc30of34 eic_v1_6 eic_v1_6_acc30of34 eic_v1_6r; do retire /scratch/mforooz/t434_rebuild/tables $v; done; retire /scratch/mforooz/t434_rebuild/eval eic_v1_6_acc30of34` | under 20 s | no |
| F5 | `for i in 0 1 2 3 4; do retire /scratch/mforooz/t406/pefold/tables eic_v1_3_2_pf$i; done` | under 10 s | no |
| F6 | instant safeguard now: `cd /scratch/mforooz/t412 && mv subset ARCHIVE_DO_NOT_USE_subset_eic_v1_3_1_c3 && mv subset_work ARCHIVE_DO_NOT_USE_subset_work_eic_v1_3_1_c3`. Tar in January. | rename: instant | tar: yes |
| N5 | `retire` for each folder in its parent on Nibi; `mv eic_v1_average.h5 ARCHIVE_DO_NOT_USE_eic_v1_average.h5` for the single h5 file | under 1 min | no |
| S3 | `cd /project/compbio-lab/mfa76/t412 && mv data ARCHIVE_DO_NOT_USE_data_eic_v1_3_c3_2026-12-22`, then a `README_ARCHIVED_data.txt`. No tar: Solar `/project` is 90% full and has no file-count limit, and a tar needs the same space again. The `synth`, `fastloop*` and `v6_work` folders stay (results of finished work); their tables point into `data` and stop resolving after the rename, which is the intent. | instant | no |

Effect on the Fir scratch file count (849K of 1,000K): F1, F3 and F5 remove about 250 files and add
about 36 (18 tar files, 18 README files). The renames add none.

Rows that cannot finish before access closes: every row marked "RETIRE AFTER THE OUTAGE", and the
tar steps of F2 and F6. The Fir queue does not start a new job for us today.

## Decisions I made (the brief left them open)

1. 2026-12-22. "The complete version" on Solar is the 5 parts in the first table, with symbolic
   links resolved. Options: tables only (4.6 MB, useless without counts); tables and counts.
   Reason: a training run needs the counts, the averages and the genome.
2. 2026-12-22. Layout on Solar is `<root>/<absolute path on Fir>`. Options: a flat `measurements/`
   folder; a mirror. Reason: the tables hold absolute Fir paths, and the pilot staging in
   `t434_iter` already uses the same prefix rule, so one prefix serves both.
3. 2026-12-22. The first route (a pipe through the laptop) measured 1.4 MB/s. I stopped it after
   0.1 GB and used Globus (coordinator's instruction), with one batch item per resolved folder.
4. 2026-12-22. A path that is a script default or that a kit config names is "RETIRE AFTER THE
   OUTAGE", because the environment of a queued job is not readable.
5. 2026-12-22. `ONION/tables/eic_v1_3`, `ONION/eval/eic_v1_3` and the version 1.3 blind averages are
   "KEEP FROZEN": the old blind tables and the old evaluation set were built on them.

## For the PI

- F14: `DATA_CANDI_EIC` and `CANDI_STORE/eic` are the dataset of the pre-CANDII model. `STORE.md`
  documents the store as live. Retiring them changes what `candi.store` and `candi.bench` can run.
  Recommendation: keep both until the miniCANDI paper no longer needs a CANDI baseline rerun.
- F2: two folders hold tables with the current name and old content. Recommendation: approve the
  rename today.

## Execution record, 2026-12-22

Reader check before the actions: one `squeue` per cluster (Fir 565 records, Nibi 56, Solar 3), the
job scripts of every queued job, and the new kits `/scratch/mforooz/t434/iter/kit` and
`/scratch/mforooz/t434/gz2/kit`. Each archive was verified before the folder was removed: the
sorted entry list of the tar equal to `find` of the folder, `tar -tf` read to the end, and
`tar -d` (byte comparison of every file) without a difference. Each `rm -rf` used a literal path.

| row | status | result |
|---|---|---|
| F1 | DONE | `fir:/scratch/mforooz/t434_rebuild_v2/tables/ARCHIVE_DO_NOT_USE_{eic_v1_4,eic_v1_4f,eic_v1_4fd,eic_v1_5,eic_v1_5r}_2026-12-22.tar` (9, 11, 11, 12, 12 entries); folders removed; `README_ARCHIVED.txt` beside them. The current folder was read after the action: 12 files, measurements sha `ed7258e8`. |
| F2 | DONE (rename only) | `fir:/scratch/mforooz/t434_rebuild_v2/ARCHIVE_DO_NOT_USE_run{1,2,3}_aside`; no link pointed into them; the 4 links of `t434_rebuild_v2` resolve. Tar in January (23 GB, a job). |
| F3 | DONE | `fir:/scratch/mforooz/t434_rebuild/tables/ARCHIVE_DO_NOT_USE_{eic_v1_4,eic_v1_4f,eic_v1_4fd,eic_v1_5,eic_v1_5_acc30of34,eic_v1_6,eic_v1_6_acc30of34,eic_v1_6r}_2026-12-22.tar` and `fir:/scratch/mforooz/t434_rebuild/eval/ARCHIVE_DO_NOT_USE_eic_v1_6_acc30of34_2026-12-22.tar`; folders removed. `t434_rebuild`, `eic`, `catalog` and the snapshot keep their names. |
| F5 | NOT DONE, moved to RETIRE AFTER THE OUTAGE | The reader check found `/scratch/mforooz/t406/pefold` in queued job scripts: `proto_render_job.sh` (`t434_pr_modes_r1`, running; it reads `pefold/pavg` and `pefold/truth`) and the default `PAVG` of `fusion_job.sh` (25 queued jobs). No script names `pefold/tables`, but the parent folder is in use, so the row waits. |
| F6 | NOT DONE, recorded only | The other session's pending job 12619269 (`epi4d_pack_cold`) will tar and remove the whole `/scratch/mforooz/t412`. At 17:27 MST `t412` was intact and no pack was running. I did not touch `t412/subset*`. |
| N5 | DONE | `nibi:/project/def-maxwl/mforooz/ONION/tables/ARCHIVE_DO_NOT_USE_{eic_v1,eic_v1_1,eic_v1_2,eic_v1_2_1,eic_v1_3_1}_2026-12-22.tar`; `nibi:/project/def-maxwl/mforooz/ONION/eval/ARCHIVE_DO_NOT_USE_eic_v1_2026-12-22.tar`; `nibi:/scratch/mforooz/onion/evt_smoke/{tables,eval}/ARCHIVE_DO_NOT_USE_eic_v1_2026-12-22.tar`; folders removed. `nibi:/scratch/mforooz/onion/aux/eic_v1_average.h5` renamed to `ARCHIVE_DO_NOT_USE_eic_v1_average.h5`. Version 1.3 and the blind folders are untouched. |
| S3 | DONE (rename only) | `solar:/project/compbio-lab/mfa76/t412/ARCHIVE_DO_NOT_USE_data_eic_v1_3_c3_2026-12-22`. The 3 running pilot jobs (`t434_i_*`) do not name `t412`. |

Fir scratch file count effect: 148 files removed, 17 added (14 tar files, 3 README files).

DANGER found during the check (reported to the coordinator at 17:25 MST): the pending Fir job
12619269 (`epi4d_pack_cold`, `/scratch/mforooz/epi4d_build/pack_cold.sh`, the other session) will
tar and then remove `/scratch/mforooz/onion`. That folder holds the 5 count stores of the current
version (row F13). I did not cancel, hold or change the job.

## The copy on Solar, state at 2026-12-22 19:15 MST

- Globus task `d20e50c4-fe63-11f1-be9f-02ffd6d4f209` SUCCEEDED at 19:09 MST with per-file checksum
  verification: 11,296 files, 226,579,520,173 bytes sent, 0 failed. One file (`genome/dna.h5`) was
  denied 17 times because a read-only partial copy from the first route was in its place; I made
  that file writable and the retry passed.
- File list and every file size are equal between Fir and Solar: 11,296 files, 226,591,490,451 bytes.
- sha256 of the 21 small files is equal between Fir and Solar. The tables hash recomputed on the
  Solar copy is `00b1d61e...`.
- Not finished: Solar job 523456 (`eic17_verify`) computes sha256 of every file and compares each
  `counts.h5` with the sha256 column of `measurements.tsv`. It was pending behind the pilot jobs.
  Result file: `solar:/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/verify/RESULT.txt`
  (`mismatched=0` and `DONE` mean a pass). No sha256 of the `pr1.h5` and `pr2.h5` files was taken
  on Fir (226 GB of hashing needs a job, and the Fir queue did not start jobs for us); for those
  files the evidence is the Globus checksum and the equal size.
- Job 12619269 (`epi4d_pack_cold`) was no longer in the Fir queue at 19:00 MST, and
  `/scratch/mforooz/onion` was intact (2,760 entries in `measurements_ext`, no `onion.tar`).
