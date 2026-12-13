# t406 C1: dedup-off pre-test on the sparse validation set (arm C of the PE fold round)

Rebuild: `bash runall.sh`. Tool: `tools/t406/dedup_pretest.py`. Job body: `slurm/t406/submit_dedup.sh`. Rule: `../pefold/PASS_RULES.md`, "Dedup-off rule".

## Results

Pending. The jobs are in `JOBS.txt`. When they finish, `bash runall.sh` writes `dedup_per_target.tsv` and `dedup_summary.tsv`. Write the results here from those two files only.

## Design (fixed before any result)

- Question: does the model's `dedup_on` covariate move the predicted mean toward a library with the duplicates kept? The blind targets come from paired-end libraries, whose duplicate removal keeps more reads, so their peaks are higher. A covariate that raises the predicted peaks on request is a cheap lever on the blind shift.
- Model: run `runs_t401/rcp_combo_w2x_unet_ext/seed0`, tables `eic_v1_3`, sparse eval set `/scratch/mforooz/t406/sparse/evalset_sparse.json`, kit `onion_kit/T399`.
- Unit: the 42 scored sparse validation targets that hold a pooled `nodedup` validation view (same experiment and layer, `arm_knob nodedup`, `unit pooled`, `in_eic val`). C25M26 has none (its target is the `se` view of ENCSR521AIV) and is left out. `units.tsv` on Fir lists the units.
- Decodes, mu only, chr1, chr8 and chr21, inputs unchanged: `on` feeds the fair C' (`fair_protocol.class_typical`; its `dedup_on` is the class mode, 1). `off` feeds the same C' with the one column `dedup_on` set to the encoder's value of dedup "0" (`cf_predict.apply_override`).
- Bins: blacklisted bins deleted, each chromosome cut to the shortest of the four tracks (on, off, nodedup counts, base counts).
- Metrics per target: `rlog_<arm>_nodedup` and `rlog_<arm>_base`, i.e. Pearson r of log1p(mu) and log1p(counts) of the nodedup view and of the target's own base view. `top1_mu_ratio_off_on` is mean mu_off / mean mu_on over the top 1 % bins of the nodedup counts.
- D1 = paired median of rlog_off_nodedup - rlog_on_nodedup, with `common.paired_bootstrap` (10,000 resamples, seed 0). D2 = paired median of the top-1 % ratio. `responsive` when the D1 interval is above 0 and D2 >= 1.10; else `not_responsive`. `D1_base` (the same difference against the base view) is reported and does not enter the verdict.
- Groups: per assay, per assay class and per cell. A group with fewer than 5 targets gets its median and n and no interval.

## Decisions and deviations

- The `on` decode is read from the stored fair prediction (`/scratch/mforooz/t406/FP/pred`, Fir array 9296980). It is the same decode: same kit, run, tables, eval set and fair C', mu from the same forward pass (the control pass is a separate forward). The smoke re-predicts `on` for C09M20 on chr21 and checks it against the stored file (gate b, r >= 0.999). Only the `off` decode is predicted for every unit. This halves the predict cost. Units with no stored file when that array ends get an `on` array of their own.
- The job lookup is by track, not by target id. `cf_predict` looked up by target id and missed the C25M26 job.

## Not checked

- Seed noise: there is one model seed. The bootstrap over targets is the only noise estimate.
