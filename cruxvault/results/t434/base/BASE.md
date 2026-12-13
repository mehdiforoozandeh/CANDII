# t434 base model: Max's head, undeduplicated DNase-seq core (chunk C7)

Status (2026-12-13 22:17 UTC): 10 jobs submitted on Fir (`JOBS.tsv`). There are no results yet. `bash runall.sh --status` shows the job states. `bash runall.sh` pulls the evidence when it exists.

## Setting

- Model: Max's measurement-model head (`tools/minicandi/mm_head.py`) on our U-Net, with extended counts (tables `eic_v1_3`). Config base: `tools/minicandi/configs/t408/combo_w2x_ext_mm.json`.
- Configs: `tools/minicandi/configs/t434/base_mm_nd_trainonly.json` and `base_mm_nd_trainval.json`. Each config differs from the t408 config only in `nodedup_base_view: ["DNase-seq"]`, `average_h5` and `mm_track_table`. The train+val config also has `train_on_validation: true` and `final_model: true`. `tests/test_t434_nd_views.py` checks this.
- Runs (Fir): `/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed{0,1,2}` and `.../base_mm_nd_trainval/seed{0,1,2}`. Kit: `T434C7`.

## DNase-seq view rule

The rule is the dataset config key `nodedup_base_view` (`tools/minicandi/dataset.py`). It applies to each pooled unit of DNase-seq that has a `nodedup` view in the run's own training split. In such a unit, the `nodedup` view is the target, the Average member and the base view of the track. The unit's deduplicated pooled base view is then not a training target, but it stays an input. The rule changes no knob, so `withheld.tsv` still refuses nodedup <-> mapq0, and that correction combination stays never trained. Without the key, the dataset is bit-identical to the base commit: `tests/test_t434_dataset_ndview.py` checks a plan digest recorded on 8658e43c, and `tools/golden.py check` gave 0 ULP.

Counts from Fir `tables/eic_v1_3/measurements.tsv`, read by `tools/t434/nd_views.py count` (`viewrule_trainonly.json`, `viewrule_trainval.json`):

| | train-only | train+val |
|---|---|---|
| DNase-seq experiments | 34 | 37 |
| pooled units converted to the `nodedup` target | 16 | 17 (adds val unit C03 ENCSR080PZL) |
| replicate base rows (br1 8, br2 8), unchanged | 16 | 16 |
| replicate rows with the head's SE dedup formula on | 15 | 15 |
| experiments with no `nodedup` view, unchanged | 18 | 20 (adds val ENCSR437AYW, ENCSR489NAM) |

ENCSR000FJH br1 is paired-end, so the head's deduplication formula is off for it (the formula needs single-end and deduplicated). PI ruling (foreman, 2026-12-13): the train+val config also converts the val unit C03.

## Side table and Averages

- Track table: `runs_t434/mm_tracks_eic_v1_3_nd.tsv`, built by `tools/minicandi/mm_track_table.py` over `eic_v1_3` (2,740 rows). The rule leaves the tables unchanged, so the file is byte-identical to the t408 table (`cmp`; md5 `39a359ca...`).
- Averages (`tools/t406/final_average.py` build, digest, role check over every group in train mode): `/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5` (train-only config), `eic_v1_3_nd_trainval_average.h5` (train+val config), and `eic_v1_3_nd_trainval_blind_average.h5`. The blind Average is the train+val build minus the 11 ids of the t406 blind role check (`cruxvault/results/t406/final/BLIND.md`: 10 DNase-seq `se` views and 1 H3K9ac br1 view). None of the 11 ids is in a converted unit.
- Blind tables (C23): the blind prediction must read the blind tables under the same rule, i.e. the same config key, so that the converted `nodedup` ids are base views there. The blind role check of the blind Average against the Nibi blind tables was not run here.

## Probe and batch

- Probe `t434_base_smoke`: `tools/t434/nd_views.py smoke`. It runs `tools/t406/final_smoke.py` with the train-only config as the base config and the train+val config as the final config. The tables hash is compared with t408 seed 0's `run.json`. The view-rule checks then run for both configs: 16 and 17 converted units equal to `count`; each Average sums only base views and every converted `nodedup` id; the track table covers every training id; 200 plans never target a converted deduplicated base view; two batches draw. Outputs: `smoke.json`, `ndcheck.json`.
- Chain: three Average jobs, then the smoke (afterok the two training Averages), then 6 trainings (afterok the smoke). Each training uses 12 CPUs, 48000M and a 16 h limit.
- Budget: caps 3 x 9 + 2 + 6 x 88 = 557 CPU-h, of the chunk cap 560. The caps of the trainings follow the plan's estimate (4 x 45 + 2 x 131 = 442), not the 16 h limit (192 CPU-h per job).

Blind looks so far: 30
