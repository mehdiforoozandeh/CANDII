# Final EIC entry: train+val model, 3-seed average, truth-matched render (t406 E6)

PI choice 2026-12-11 (`DECISIONS.md`, "PI: train the final EIC entry now"). Rebuild: `bash runall.sh`. Status (2026-12-11 21:30 UTC): **training done on Fir (3 seeds); blind prediction round 2 running on Nibi (predict 30119855/59/61, average 30119866, render 30119869, collect 30119880; see JOBS.txt); no blind score yet.** The round-1 prediction chain was refused by the blind freeze guard before it read any blind data, because the runs were not listed in FREEZE.md. Round 1 failed at its pre-flight (below). This file holds the setting, the checks and the pre-registration. The result section is written after the one score.

## Setting

- Model: the t401 extended-counts recipe (`rcp_combo_w2x_unet` on tables `eic_v1_3`, kit `RCP9`, the `train.sh` line of `slurm/t401/submit.sh` on `origin/implementation/t401-retrain-extended-counts`). Seeds 0, 1 and 2. Fir runs: `/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval_r2/seed{0,1,2}`.
- Config: `tools/minicandi/configs/t406/final_combo_w2x_ext_trainval.json`. It is the t401 config (sha256 `d9c062ad…`, the same bytes as the Fir copy that trained seed 0) plus two keys, `train_on_validation: true` and `final_model: true`, and a new `average_h5` (below). Every other key is the same (`diff`), so steps (20,000), windows (160,000), learning rate and batch size are the same.
- Split: column `in_eic` of `tables/eic_v1_3/measurements.tsv` on Fir. Train-only training set: 2,328 rows, 305 tracks, 52 cells. Validation: 334 rows, 46 tracks, 26 cells. Blind: 78 rows, 7 tracks. With `train_on_validation`, mode `train` reads the `train` and `val` rows (`tools/minicandi/dataset.py`, `train_roles`). Blind rows stay unreadable in mode `train`.
- Average input (foreman decision 2026-12-11, after round 1 failed): the train-only file cannot be kept (see "Pre-flight, round 1"). The training Average is rebuilt under the final config with the kit's own `build_average_h5` (`tools/t406/final_average.py build`; Fir `/scratch/mforooz/t406/E6/aux/eic_v1_3_trainval_average.h5`), so it also sums the other cells' validation tracks, as the dataset documents for `train_on_validation`. The blind Average is the same build minus the 11 ids that the blind tables do not count as training base views under the final config (10 DNase-seq single-end views and 1 H3K9ac br1 view; the t399 blind pass dropped 9 DNase-seq cells for the same reason). This is a second change against the train-only recipe.
- Blind prediction: per seed, the fair protocol of the current entry (`tools/t406/fair_protocol.py predict`; class-typical covariates from the training rows of `eic_v1_3`, 50 M reads, predicted control, class-median extsize), on a run copy whose checkpoint reads the blind Average (frozen `tools/t399/blind_run_dir.py`, as for `t401_seed0_blindavg`).
- Seed average: the per-bin arithmetic mean of `mu` over the 3 seeds, for the counts and for the predicted control (`tools/t406/final_avg.py`). The render reads only `mu`.
- Render and score: the truth-matched render with the mixed control of E5 (`tools/t406/truthmatched.py run`, the same class-level settings and the same class-average control `/scratch/mforooz/t406/E5/avg_sum.h5`), then MOESM2 and MOESM4 on the raw track and the E5 collect. Nibi entry: `/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched`.

## Checks before the score

0. Role check over all 36 Average groups (not stop-at-first; `tools/t406/final_average.py check`). Train mode, train-only Average against the final config (Fir 9905260): 1 conflict, chipseq-control ENCSR828HXJ (`rolecheck_fir_trainonly_avg_vs_final_train.tsv`). Blind mode, the train+val sums against the blind tables under the final config (Nibi 30092136): 11 conflicts in 2 groups, DNase-seq (10) and H3K9ac (1) (`rolecheck_nibi_final_avg_vs_final_blind.tsv`). Positive control: the current blind Average under the train-only config has 0 conflicts (`rolecheck_nibi_posctl_current_blindavg.tsv`).
1. Pre-flight on Fir (`tools/t406/final_smoke.py`, job `smoke`, after the Average build): the configs differ only in `train_on_validation`, `final_model` and `average_h5`; the tables hash equals the hash in the train-only seed-0 `run.json` (`8a1b1b32…`); the final training tracks are the train-only tracks plus every validation track; no blind row is in the training set; two batches draw.
2. Each seed's `run.json`: the same tables hash, `train_on_validation` true, 20,000 of 20,000 steps.
3. Blind targets are absent from the training set. None of the 51 blind experiment accessions occurs in any `train` or `val` row of `eic_v1_3` (all columns searched; 7 rows hold them, all `blind`). Checked on Fir on 2026-12-11.
4. The blind Average on Nibi has the Fir digest, and the blind role check of it gives 0 conflicts.
5. The fair covariates of the final entry equal those of the current fair entry, except the path of the predicted control.

## Pre-registration (written before any score; not changed after)

- Reference: the current entry, the truth-matched render of the train-only seed-0 model (`../truthmatched`): position 11 of 26 on MOESM2 and 9 of 26 on MOESM4; median gwcorr 0.440 (MOESM2) and 0.443 (MOESM4).
- Reported for both boards: position (scope `all_published`), median gwcorr, median rank of mse1obs, median ranks of the background squared errors (mse, mseprom, msegene, mseenh, mse1imp), combined rank.
- One blind score only, of the averaged entry. It is never rescored with changed settings. The result is reported either way.
- Seed spread: the blind truth is scored once, so a per-seed blind spread is not measured. The spread quoted is prediction against prediction (no truth): per target, the Pearson r of log1p(mu) between each pair of seeds, and the coefficient of variation of the genome-wide mean mu over seeds (`spread_summary.tsv`).

## Cost

Training: 3 jobs of 12 CPUs. The train-only seeds measured 40 to 62 CPU-h each (`run.json` wall_seconds x 12). The fair predict measured 483.8 CPU-h for one seed on Nibi (arrays 29905882 and 29953856, `sacct`). Three seeds are about 1,450 CPU-h. The PI approved about 1,450 CPU-h for the 3-seed predict on 2026-12-11 (stop limit about 1,500 CPU-h for predict, render and score). The two Average builds measured 0.5 CPU-h each for the train-only file (t401 job 7968902: 934 s x 2 CPUs).

## Pre-flight, final (2026-12-11)

Smoke 9917869 passed (`smoke.json`, ok true): 350 final training tracks = 305 train-only + 45 validation tracks; the one mixed-role track, the C02 control, is an allow-list of one in `final_smoke.py`. The train+val Average sums ENCSR815BDB for C02, which is also the final dataset's base view; no group of the Average sums an id outside the final base views; two batches drew. Earlier smokes: 9905871 failed on the then-unlisted C02 track; 9917349 failed on a name clash in the smoke code. Their training jobs were cancelled by the dependency and never ran.

## Pre-flight, round 1 (2026-12-11)

The pre-flight (Fir 9904239) failed with `RoleError`: `eic_v1_3_average.h5` sums the control `ENCSR828HXJ.pooled.uniform.base` (cell C02, `train`), which the final dataset may not average over. Cell C02 has two control experiments: ENCSR828HXJ (`train`) and ENCSR815BDB (`val`). With `train_on_validation`, the dataset takes the smallest id, ENCSR815BDB, as the base view of the C02 control, so the train-only Average file no longer matches the training set. The check stopped at the first conflict, so other conflicts can exist. The 3 training jobs (9904242, 9904244, 9904245) were cancelled by the dependency and never ran. The kept-Average setting above is therefore not possible with this kit.

## Result

Pending.
