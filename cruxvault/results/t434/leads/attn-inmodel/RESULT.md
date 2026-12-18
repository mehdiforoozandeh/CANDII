# Cross-cell-type attention inside the model: status and design (training run held)

Date: 2026-12-18. Scope: code, tests, two smoke runs and three probes on Fir. No full training run.

## 1. The answer

There is no comparison yet: the training run was not submitted, on the coordinator's instruction, after a new measurement showed that the 5 nearest cell types add only 0.002 to the ridge regression's board score (`../../xcell_attn/RIDGE_SPLIT.md` on the programme branch). The attention pathway is built, tested and measured for cost, and one command starts the experiment. My recommendation is to run it only as a low-priority check, because both inputs that carry the ridge's gain (same-cell assays and the cross-cell mean) already enter the model.

## 2. What exists and what was measured

No board number exists for the attention model. The table holds the cost and correctness measurements.

| Quantity | Unchanged model | With attention | Source |
|---|---|---|---|
| Parameters | 993,615 | 994,543 (+928) | `run.json` of both runs on Fir |
| Operations per training window | 1.66e9 | 1.83e9 (+10%) | `run.json`, key `flops_per_window` |
| Time per training step, first 300 steps, 12 CPUs, dense form | 0.66 s | 1.09 s | `log.jsonl`: (74.18 - 8.47) / 99 and (335.55 - 10.12) / 299 |
| Peak memory of the training job | 46.9 GiB (full run) | 29.0 GiB (300 steps only) | `sacct` MaxRSS, jobs 10449789 and 11463442 |
| Prediction of one target, chromosome 1, 2 CPUs, dense form | 875 s | not finished in 3,600 s | probe logs |
| Attention forward pass, 8 windows, laptop, 2 threads | - | 0.270 s dense, 0.106 s per-track | timing in this session |

Terms. The dense form holds, per bin, a table of 36 assays by 52 cell types. The per-track form holds only the measured tracks. The two forms give the same output (test `test_per_track_attention_equals_the_dense_table_form`). The per-track form is the committed one. Its time per training step and its prediction time on Fir are not measured.

Checks that passed:
- The unchanged configuration is bit-exact: a new prediction of the unchanged model (seed 0, H3K4me3 in adrenal gland, pilot chromosomes) with this lead's code equals the stored prediction bit for bit, for all three stored arrays (probe job 11461028). The model built without the flag equals the base model in every weight and output (test 1).
- The first training loss with the flag on equals the unchanged model's first loss (1.1746), as designed: the new pathway starts with no effect on the output.
- The panel of a window never holds the cell type being predicted, and holds training experiments only (test 2).

## 3. The design

- Data. For each window the dataset adds the rates of every training track (about 305 tracks over 52 cell types, per the post-prediction attention report; I did not count them myself) at the window's bins, with the assay and cell-type index of each track. The tracks of the window's own cell type are zeroed and masked. The data path reuses the reader of the cross-cell mean (`OnionDataset._rate`, `train_base`).
- Query and keys. The query is the predicted cell type's own visible assays. The keys are the same assays in each reference cell type. The attention logit is minus a learned weighted squared distance between the two, at a 9-bin scale and at the window scale (25.6 kb), with 4 learned metrics and 2 readouts of different sharpness per target assay.
- Values and entry point. For each target assay the model receives the attention-weighted mean of that assay over the reference cell types, in two readouts, plus the attended distance. These features are added to the per-assay input features, beside the plain cross-cell mean.
- Zero-shot use. No parameter is indexed by a cell type. A new cell type is served from its own measured assays and the same panel. A test confirms that added, masked panel tracks of new cell types do not change the output.
- Flag. `xcell_panel` in the configuration, off by default.

What must ship at inference: the panel, that is, the training tracks at 25 bp. The post-prediction attention report gives 305 tracks, 52 cell types and 10.8 GB as stored counts; the ridge regression reads the same store.

## 4. What this means for the recipe or the model (proposal)

No recipe change is proposed. Evidence from the two sibling experiments lowers the expected gain of this lead: (1) the attention module that works after prediction lost to the ridge blend (0.283 against 0.256); (2) the ridge's gain comes from the per-target fit on same-cell assays plus the cross-cell mean, and individual neighbour cell types add 0.002, inside the noise of 0.005; (3) an earlier attention over 8 neighbour tracks at the model input (closed 2026-12-12) gave a gain inside the noise. The model already has both useful inputs, so the open question moved from "which input is missing" to "why the model uses these inputs worse than a per-target regression".

## 5. Next steps, ranked

1. **PI ruling: run this lead's experiment or drop it.** If run: one more 300-step smoke for the per-track form (6 CPU-h), then training (12 CPUs, 7 to 10 hours, 84 to 120 CPU-h reserved), prediction of 43 targets on the pilot chromosomes (about 65 CPU-h reserved), scoring (22 CPU-h reserved). Total 177 to 213 CPU-h reserved; 203.8 remain under the cap, so the training time limit must come from the smoke run. Wall time about 12 hours.
2. **If it runs, add the ablation the coordinator asked for.** At prediction time, set the attention to uniform weights, so the pathway delivers the plain mean. The difference between the two predictions is the part of any gain that comes from choosing cell types. Cost: one more prediction pass, about 65 CPU-h reserved, which does not fit under the present cap together with step 1; it needs about 60 CPU-h more.
3. **Report by set.** The analysis script already splits by mark group, by assays carried by 3 or fewer training cell types, and by cell types with more than 12 training assays, and scores seeds 1 and 2 of the unchanged model as the seed spread.
4. **Alternative use of the same budget (my recommendation):** a run that targets the model's use of same-cell assays and the mean, for example the masking lead, because that is where the measured gain of the ridge lies.

## 6. What I could not determine

- Whether the attention pathway improves the model. No run exists.
- The time per training step and the prediction time of the per-track form on Fir.
- The peak memory over a full training run. The 300-step figure is a lower bound, and the unchanged model already reached 46.9 GiB of the 46.9 GiB allowed.
- The panel size (305 tracks, 52 cell types, 10.8 GB) by my own count.
- One existing test fails on the programme branch without my change (`tests/test_minicandi_recipe_keys.py::test_defaults_are_bit_identical_to_the_tree_before`, a `dropped_defective` key in the run record). I did not fix it.

## Files

- Module and model: `tools/minicandi/xcell_panel.py`. Dataset hook: `tools/minicandi/dataset.py` (two guarded blocks). Configuration: `tools/minicandi/configs/t434/attn_inmodel_trainonly.json`. Tests: `tests/test_t434_xcell_panel.py` (6 pass).
- Jobs: `slurm/t434/submit_attn_inmodel.sh` (smoke, probe, train, predict, score), `slurm/t434/attn_inmodel_job.sh`. Ledger: `JOBS.tsv`. Analysis: `analyze.py` (not yet run; it needs `pilot_scores.tsv`).
- Compute: 16.2 CPU-h reserved, about 9.9 CPU-h used (12 x 0.351 + 12 x 0.232 + 2 x 1.0 + 2 x 0.46 + 0.004).
