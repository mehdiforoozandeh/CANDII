# t406 CT: control-filtered tables eic_v1_3_2

Rule (PI ruling, 2026-12-08, DECISIONS.md): miniCANDI trains only on ChIP controls that an EIC experiment cites. The tool drops a control experiment, with all of its rows, when (1) no row of it has a cell, or (2) no row's `control_measurement_id` names any of its measurements. Code: `tools/t406/filter_controls.py`. Rebuild or check: `bash runall.sh` (skip-if-exists; last line `BUILT eic_v1_3_2 2607`).

## Audit of eic_v1_3_1 (Fir, 2026-12-08)

- 2,737 rows. 408 are control rows (assay `chipseq-control`) from 64 control experiments.
- 20 control experiments have no cell (124 rows). 12 of them are cited by kept rows.
- 9 control experiments are cited by no row. 8 have no cell: ENCSR110LEG, ENCSR456XCT, ENCSR529SWW, ENCSR572KLD, ENCSR645QVG, ENCSR664SHQ, ENCSR704GTT, ENCSR985CHJ. ENCSR814EAU has cell C17.
- Union: 21 experiments, 130 rows. The audit of eic_v1_3 gives the same counts. `dropped_controls.tsv` lists every dropped row.
- The dataset grouped the 124 cell-less rows under an empty cell "". `OnionDataset` train mode had 52 training cells, "" included; on eic_v1_3_2 it has 51.

## Rows per assay class

| assay_class | eic_v1_3_1 | eic_v1_3_2 | dropped |
|---|---|---|---|
| accessibility_atac | 30 | 30 | 0 |
| accessibility_dnase | 147 | 147 | 0 |
| broad_histone | 901 | 901 | 0 |
| control | 408 | 278 | 130 |
| narrow_histone | 1251 | 1251 | 0 |
| all | 2737 | 2607 | 130 |

Lines removed: covariates_fill.tsv 130, ext.tsv 130, measurements.tsv 130, pairs.tsv 698. missing.tsv, withheld.tsv, evaluation_only.tsv, pairs_shared_reads.tsv and covariates.json are byte copies.

340 kept ChIP rows (304 train, 36 val) cited one of the 12 cited cell-less controls. Their `control_measurement_id` is now empty, so a count-to-p-value conversion of these rows uses the predicted control. build_info.json lists them under `cleared_control_measurement_id`.

## Products (Fir)

| product | path | sha256 |
|---|---|---|
| tables | `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/` | CHANGES.md 986cacae64e6..., build_info.json e88192d17137..., measurements.tsv bbc248a86c79... (CHANGES.md lists every file) |
| Average | `/scratch/mforooz/onion/aux/eic_v1_3_2_average.h5` | d6eba130f305... |
| dense eval set | `/project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json` | 7f08fdfaa941... (scorable.tsv f622c559c3a1..., non_scorable_assays.tsv 18ccbd194d86...) |
| sparse eval set | `/scratch/mforooz/t406/sparse_v132/evalset_sparse.json` | 5e28058700ba... (build/assignment.tsv 05ff6477df44...) |

## Checks

- Tables: `filter_controls verify` rebuilt eic_v1_3_2 from eic_v1_3_1 byte for byte.
- Average: the builder of eic_v1_3_1's Average is `onion_data/patch_average.py`. It keeps the reference's summed sets, so it cannot drop an id. `filter_controls average` applies the rule of `minicandi.dataset.build_average_h5` (sets from `train_base` of the new tables). 35 tracks are group copies. Only `chipseq-control` changed: it lost `ENCSR000AMI.pooled.uniform.base` (the empty cell's base view), so n_cells went from 38 to 37 and 111,840,469 bins changed. On chr1 bins 0 to 4,000,000, |old - ENCSR000AMI rate - new| was at most 4.1e-6 (relative 6.2e-8, float32 rounding).
- Role check: `OnionDataset(eic_v1_3_2, "train")` with the t401 run config and the new Average drew one batch, and `average` ran for all 51 training cells. The old Average on the new tables raised `RoleError` (track chipseq-control sums ENCSR000AMI.pooled.uniform.base).
- Dense eval set: built with the eic_v1_3 arguments (`--strata /project/6014832/mforooz/ONION/eval/strata/masks.h5 --n-regions 256 --n-fit-regions 16 --seed 0`). These arguments reproduce eic_v1_3's evalset.json except `tables_dir`: the builder resolves the path to `/project/6014832/...`, and the old file holds `/project/def-maxwl/...`. Against eic_v1_3, the regions, fit regions, 63 imputation targets, 1 control target and 1,480 correction pairs are equal. 43 control replicate pairs left (3,134 to 3,091). In scorable.tsv the chipseq-control cell count went from 38 to 37.
- Sparse eval set: `sparse_set build` with the committed `../sparse/blind_profile.tsv` gave an assignment.tsv identical to `../sparse/assignment.tsv`. The 43 targets and their kept inputs (102 ids) are equal to the eic_v1_3 sparse set. No target and no kept input is a dropped control.
