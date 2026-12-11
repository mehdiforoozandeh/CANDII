# t406 CT: control-filtered tables eic_v1_3_2

Rule (PI ruling, 2026-12-08, DECISIONS.md; amended the same day): miniCANDI trains only on ChIP controls that an EIC experiment cites. The tool drops a control experiment, with all of its rows, when no row's `control_measurement_id` names any of its measurements. A cited control stays, with or without a cell. No row loses its control citation. Code: `tools/t406/filter_controls.py`. Rebuild or check: `bash runall.sh` (skip-if-exists; last line `BUILT eic_v1_3_2 2683`).

The first build (2026-12-08, commit 239937d8) also dropped cited controls with no cell (130 rows). The PI amended the rule. That build was never consumed, and this build overwrote its files.

## Audit of eic_v1_3_1 (Fir, 2026-12-08)

- 2,737 rows. 408 are control rows (assay `chipseq-control`) from 64 control experiments.
- 9 control experiments (54 rows) are cited by no row: ENCSR110LEG, ENCSR456XCT, ENCSR529SWW, ENCSR572KLD, ENCSR645QVG, ENCSR664SHQ, ENCSR704GTT, ENCSR985CHJ (no cell), and ENCSR814EAU (cell C17). The audit of eic_v1_3 gives the same counts. `dropped_controls.tsv` lists every dropped row.
- 20 control experiments have no cell. The 12 of them that are cited stay (76 rows). `OnionDataset` still groups them under an empty cell "", so train mode has 52 training cells, "" included.

## Rows per assay class

| assay_class | eic_v1_3_1 | eic_v1_3_2 | dropped |
|---|---|---|---|
| accessibility_atac | 30 | 30 | 0 |
| accessibility_dnase | 147 | 147 | 0 |
| broad_histone | 901 | 901 | 0 |
| control | 408 | 354 | 54 |
| narrow_histone | 1251 | 1251 | 0 |
| all | 2737 | 2683 | 54 |

Lines removed: covariates_fill.tsv 54, ext.tsv 54, measurements.tsv 54, pairs.tsv 279. missing.tsv, withheld.tsv, evaluation_only.tsv, pairs_shared_reads.tsv and covariates.json are byte copies. Every kept row of measurements.tsv equals its eic_v1_3_1 row. 0 control citations changed, and 0 citations name a missing row.

## Products (Fir)

| product | path | sha256 |
|---|---|---|
| tables | `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/` | CHANGES.md bc11ce3bb27d..., build_info.json 83665c10ad75..., measurements.tsv 10822e3afbfa... (CHANGES.md lists every file) |
| Average | `/scratch/mforooz/onion/aux/eic_v1_3_2_average.h5` | 0062de8c49f0... (equal to eic_v1_3_1_average.h5) |
| dense eval set | `/project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json` | e39b6c43783d... (scorable.tsv and non_scorable_assays.tsv equal eic_v1_3's) |
| sparse eval set | `/scratch/mforooz/t406/sparse_v132/evalset_sparse.json` | 8bd23a9ae8bf... (build/assignment.tsv 05ff6477df44...) |

## Checks

- Tables: `filter_controls verify` rebuilt eic_v1_3_2 from eic_v1_3_1 byte for byte.
- Average: the builder of eic_v1_3_1's Average is `onion_data/patch_average.py`. It keeps the reference's summed sets. `filter_controls average` derives the sets by the rule of `minicandi.dataset.build_average_h5` (`train_base` of the new tables). All 36 tracks' sets equal eic_v1_3_1's, so the Average is a byte copy (sha256 checked). The sets do not change because no dropped control was a training base view. ENCSR814EAU is not C17's base view, and the empty cell's base view ENCSR000AMI is cited and stays.
- Role check: `OnionDataset(eic_v1_3_2, "train")` with the t401 run config and the new Average drew one batch, and `average` ran for all 52 training cells with no `RoleError`. The eic_v1_3_1 Average also raises no `RoleError` on the new tables, because it is the same file.
- Dense eval set: built with the eic_v1_3 arguments (`--strata /project/6014832/mforooz/ONION/eval/strata/masks.h5 --n-regions 256 --n-fit-regions 16 --seed 0`). These arguments reproduce eic_v1_3's evalset.json except `tables_dir`: the builder resolves the path to `/project/6014832/...`, and the old file holds `/project/def-maxwl/...`. Against eic_v1_3, only `tables`, `tables_dir` and `tables_sha256` differ.
- Sparse eval set: `sparse_set build` with the committed `../sparse/blind_profile.tsv` gave an assignment.tsv identical to `../sparse/assignment.tsv`. The 43 targets and their kept inputs (102 ids) equal the eic_v1_3 sparse set's. Only `tables`, `tables_dir` and `tables_sha256` differ. No target and no kept input is a dropped control.
