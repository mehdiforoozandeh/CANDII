# Final EIC entry: train+val model, 3-seed average, truth-matched render (t406 E6)

PI choice 2026-12-11 (`DECISIONS.md`, "PI: train the final EIC entry now"). Rebuild: `bash runall.sh`. Status: **blocked at the pre-flight; no training ran; no blind score.** This file holds the setting, the checks and the pre-registration. The result section is written after the one score.

## Setting

- Model: the t401 extended-counts recipe (`rcp_combo_w2x_unet` on tables `eic_v1_3`, kit `RCP9`, the `train.sh` line of `slurm/t401/submit.sh` on `origin/implementation/t401-retrain-extended-counts`). Seeds 0, 1 and 2. Fir runs: `/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval/seed{0,1,2}`.
- Config: `tools/minicandi/configs/t406/final_combo_w2x_ext_trainval.json`. It is the t401 config (sha256 `d9c062ad…`, the same bytes as the Fir copy that trained seed 0) plus two keys, `train_on_validation: true` and `final_model: true`. Every other key is the same (`diff`), so steps (20,000), windows (160,000), learning rate, batch size and the `average_h5` file are the same.
- Split: column `in_eic` of `tables/eic_v1_3/measurements.tsv` on Fir. Train-only training set: 2,328 rows, 305 tracks, 52 cells. Validation: 334 rows, 46 tracks, 26 cells. Blind: 78 rows, 7 tracks. With `train_on_validation`, mode `train` reads the `train` and `val` rows (`tools/minicandi/dataset.py`, `train_roles`). Blind rows stay unreadable in mode `train`.
- Average input: the train-only file `eic_v1_3_average.h5` is kept. The blind pass of the current entry also used a train-only Average (`eic_v1_3_blind_t399_average.h5`, the same file with the DNase-seq group replaced). So training and blind prediction read the same kind of Average as the current entry.
- Blind prediction: per seed, the fair protocol of the current entry (`tools/t406/fair_protocol.py predict`; class-typical covariates from the training rows of `eic_v1_3`, 50 M reads, predicted control, class-median extsize), on a run copy whose checkpoint reads the blind Average (frozen `tools/t399/blind_run_dir.py`, as for `t401_seed0_blindavg`).
- Seed average: the per-bin arithmetic mean of `mu` over the 3 seeds, for the counts and for the predicted control (`tools/t406/final_avg.py`). The render reads only `mu`.
- Render and score: the truth-matched render with the mixed control of E5 (`tools/t406/truthmatched.py run`, the same class-level settings and the same class-average control `/scratch/mforooz/t406/E5/avg_sum.h5`), then MOESM2 and MOESM4 on the raw track and the E5 collect. Nibi entry: `/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched`.

## Checks before the score

1. Pre-flight on Fir (`tools/t406/final_smoke.py`, job `smoke`): the configs differ only in the two keys; the tables hash equals the hash in the train-only seed-0 `run.json` (`8a1b1b32…`); the final training tracks are the train-only tracks plus every validation track; no blind row is in the training set; two batches draw.
2. Each seed's `run.json`: the same tables hash, `train_on_validation` true, 20,000 of 20,000 steps.
3. Blind targets are absent from the training set. None of the 51 blind experiment accessions occurs in any `train` or `val` row of `eic_v1_3` (all columns searched; 7 rows hold them, all `blind`). Checked on Fir on 2026-12-11.
4. The fair covariates of the final entry equal those of the current fair entry, except the path of the predicted control.

## Pre-registration (written before any score; not changed after)

- Reference: the current entry, the truth-matched render of the train-only seed-0 model (`../truthmatched`): position 11 of 26 on MOESM2 and 9 of 26 on MOESM4; median gwcorr 0.440 (MOESM2) and 0.443 (MOESM4).
- Reported for both boards: position (scope `all_published`), median gwcorr, median rank of mse1obs, median ranks of the background squared errors (mse, mseprom, msegene, mseenh, mse1imp), combined rank.
- One blind score only, of the averaged entry. It is never rescored with changed settings. The result is reported either way.
- Seed spread: the blind truth is scored once, so a per-seed blind spread is not measured. The spread quoted is prediction against prediction (no truth): per target, the Pearson r of log1p(mu) between each pair of seeds, and the coefficient of variation of the genome-wide mean mu over seeds (`spread_summary.tsv`).

## Cost

Training: 3 jobs of 12 CPUs. The train-only seeds measured 40 to 62 CPU-h each (`run.json` wall_seconds x 12). The fair predict measured 483.8 CPU-h for one seed on Nibi (arrays 29905882 and 29953856, `sacct`). Three seeds are about 1,450 CPU-h. This is above the 100 CPU-h limit of the brief, so stage 2 of `runall.sh` waits for `BUDGET_OK=1`.

## Pre-flight result (2026-12-11)

The pre-flight (Fir 9904239) failed with `RoleError`: `eic_v1_3_average.h5` sums the control `ENCSR828HXJ.pooled.uniform.base` (cell C02, `train`), which the final dataset may not average over. Cell C02 has two control experiments: ENCSR828HXJ (`train`) and ENCSR815BDB (`val`). With `train_on_validation`, the dataset takes the smallest id, ENCSR815BDB, as the base view of the C02 control, so the train-only Average file no longer matches the training set. The check stopped at the first conflict, so other conflicts can exist. The 3 training jobs (9904242, 9904244, 9904245) were cancelled by the dependency and never ran. The kept-Average setting above is therefore not possible with this kit.

## Result

Pending.
