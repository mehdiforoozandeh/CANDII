# t406 PF1a: PE fold tables, count-space Averages and eval sets

The rules are in `PASS_RULES.md` (sections "Fold rule" and "Out-of-fold rule for the stack (arm A)"). The code is `tools/t406/pe_fold.py`, the job body is `slurm/t406/submit_pefold_build.sh`, and `runall.sh` rebuilds this folder. The cluster root is Fir `/scratch/mforooz/t406/pefold/`.

## Products

| product | Fir path | built by |
|---|---|---|
| fold tables j = 0 to 4 | `tables/eic_v1_3_2_pf<j>/` | `pe_fold tables` (login node, standard library) |
| count-space Average | `aux/eic_v1_3_2_pf<j>_average.h5` | `pe_fold average` (job, kit RCP9) |
| role check | `PF1a/rolecheck_pf<j>.json` | `pe_fold rolecheck` (job, kit RCP9) |
| dense eval set | `eval/pf<j>/evalset.json` | `tools.onion_eval.evalset build`, the `ctables/runall.sh` arguments (job) |
| PE fold eval set (14 targets) | `eval/pf0/evalset_pefold.json` | `pe_fold evalsets --members` (job) |
| fold-0 sparse eval set (43 targets) | `eval/pf0/evalset_sparse.json` | `pe_fold sparse-pf0` (job) |
| genome link | `genome -> /project/def-maxwl/mforooz/ONION/genome` | `runall.sh` |

The genome link is needed because `minicandi.dataset` and `onion_eval.evalset` read the genome at `<tables>/../../genome`.

## Fold tables

Fold tables j are `eic_v1_3_2` with every row of the listed experiments set to `in_eic = val`. For j = 0 the list is the 13 PE training experiments. For j = 1 to 4 it is the 13 PE experiments plus the experiments of k-fold j in `kfold_assignment.tsv`. No row is deleted. The `in_eic` field changes in `measurements.tsv` and in `covariates_fill.tsv`, which is the only other table with an `in_eic` column. Every other file is a byte copy, and `build_info.json` is new. `pe_fold verify` rebuilds a table from `eic_v1_3_2` and compares it byte for byte.

Measured on the login node (dev copy, 2026-12-08): fold 0 changed 137 rows of `measurements.tsv`, and it has 471 `val` rows (334 in `eic_v1_3_2` + 137). Fold 1 changed 693 rows. A `diff` of `measurements.tsv` without column 7 (`in_eic`) was empty.

`pairs.tsv` keeps its `split` column unchanged. Training does not read `pairs.tsv`. The dense fold eval sets therefore list the same correction pairs as `eic_v1_3_2`. No chunk of this round scores a correction pair.

## Members and inputs

`fold_members.tsv` has 15 rows: 13 training and 2 validation experiments. 14 are scored. ENCSR536SZD (H3F3A) is not scored, because its assay has no training track after the hold-out. The inputs follow fold rule item 6. In `eic_v1_3_2`, H2AFZ is a `narrow_histone` assay. So the C25 H2AFZ target reads H3K4me1 + control, and the C31 H2AFZ target has slot (2, 1). The input ids are the preferred base views (the rule of `minicandi.dataset._base_rank`). The job checks each target and each input against the dense fold-0 eval set and stops on a difference.

`has_pe_row_v132` is 1 for 13 experiments. ENCSR539TKY and ENCSR806XIU have single-end rows only in `eic_v1_3_2` (task t403). `se_view` is the pooled `se` view when one exists, else the pooled base when its `run_type` is `single-ended`, else empty. PF1b uses it for the normalized-truth analog.

## K-fold assignment

The pool has 249 pooled base non-control training experiments in 35 assays. Without the 13 PE experiments, 236 remain. The fold sizes are 74, 60, 54 and 48. They are unequal because fold = 1 + (index within the assay mod 4), and many assays have fewer than 4 experiments, so their experiments fall in folds 1 and 2 first. This is the pinned rule, and it is unchanged.

## Fold-0 sparse eval set

The fold-0 sparse eval set is not built by `sparse_set.build`. It is a copy of the stored `/scratch/mforooz/t406/sparse_v132/evalset_sparse.json` with two changes. First, `tables`, `tables_dir` and `tables_sha256` are those of the dense fold-0 eval set. Second, every input whose experiment is a fold experiment is removed. Only C31M25 (ENCSR339FOO) changes: from 5 inputs to 2, the control ENCSR409FGC and H3K4me3 ENCSR082NQB (`sparse_pf0_changes.tsv`). The regions are those of the stored set.

C31M25 is therefore not the same target as in the stored sparse set. A retrained arm reports the sparse set with 43 targets and with the 42 unchanged targets. The 42-target result decides P2.

## Count-space Average

`pe_fold average` follows the rule of `minicandi.dataset.build_average_h5`, with the kit RCP9 `OnionDataset` on the fold tables. A track whose summed set equals that of `eic_v1_3_2_average.h5` is copied as an h5 group. Any other track is summed again over its new set, on the reference's chromosome grid, with the same chunks and compression. A reference track with no training track left (H3F3A) has no group, as `build_average_h5` writes none. Before it writes, the tool sums one copied track again on chr21 and stops unless the result equals the reference bit for bit. `filter_controls.write_average` was not reused, because it refuses a removed id that is still a row of the tables.

## Jobs

`runall.sh` submits fold 0 as a smoke (with a 30-minute progress job), and then folds 1 to 4 only after the smoke COMPLETED and only when 5 x the smoke's CPU-h stays under the 50 CPU-h cap. The job ids are in `JOBS.txt`.
