# t412 data subset: Fir to Solar

The staged copy is on Fir at `/scratch/mforooz/t412/subset/`. It holds chr1, chr8 and chr21 of
every non-blind row of the `eic_v1_3_1` tables, minus the dropped controls (see "Rows" below). It
was written by `tools/t412/subset.py` (build, average, manifest, verify) in Fir job 9295886 (2026-12-08; verify passed). Its
paths already name the Solar root `/project/compbio-lab/mfa76/t412/data`, so the copy works on
Solar with no edits.

## Pull command (PI, on the Solar head node, interactive)

Fir cannot reach Solar, so Solar pulls. The command asks for the Fir password and a Duo push.
Run it inside `tmux` or `screen`, because the copy takes a while. A rerun resumes the copy.

```bash
mkdir -p /project/compbio-lab/mfa76/t412/data
rsync -a --no-owner --no-group --partial --info=progress2 \
    mforooz@fir.alliancecan.ca:/scratch/mforooz/t412/subset/ \
    /project/compbio-lab/mfa76/t412/data/
cd /project/compbio-lab/mfa76/t412/data && sha256sum -c --quiet SHA256SUMS && echo "t412 subset: all files OK"
```

`sha256sum -c --quiet` prints only the files that fail. `SHA256SUMS` lists every file except
itself and `MANIFEST.tsv`. `MANIFEST.tsv` holds the path, size in bytes and sha256 of each file.

Size: 31.08 GB (29 GiB by `du -sh`) in 10,317 files. The h5 counts are 25.42 GB, the truth cache 3.03 GB, the rebuilt Average 1.24 GB. Solar `/project` had 11 TB free on 2026-12-08, and user mfa76 has no
quota there.

## Layout (paths relative to the data root)

| path | what |
|---|---|
| `genome/{dna.h5, mask.h5, chrom_sizes.json}` | chr1, chr8, chr21 only; `chrom_sizes.json` lists only these, so the dataset samples only them |
| `measurements/<mid>/{counts,pr1,pr2}.h5`, `provenance.json` | one uint32 dataset per kept chromosome; source chunks, gzip level, shuffle and root attrs unchanged |
| `tables/eic_v1_3_1_c3/` | `measurements.tsv` (kept rows; `counts_path` = `h5:<root>/measurements/<mid>/counts.h5`), `pairs.tsv`, `withheld.tsv`, `covariates.json` (byte copy of the source), `ext.tsv`, `covariates_fill.tsv`, `evaluation_only.tsv`, `pairs_shared_reads.tsv`, `missing.tsv`, `CHANGES.md`, `build_info.json`, `dropped_controls.tsv` |
| `aux/eic_v1_3_1_c3_average.h5` | the Average for these tables (the run config's `average_h5`), rebuilt by `dataset.build_average_h5` over the kept rows |
| `aux/eic_v1_3_1_average_c3.h5` | the source `eic_v1_3_1_average.h5` cut to the three chromosomes; for reference only (it sums dropped controls, so the dataset refuses it) |
| `aux/eic_v1_fraglen.tsv` | byte copy of Fir `ONION/e2/eic_v1_fraglen.tsv` (`predict.py --fraglen-table`) |
| `eval/eic_v1_3_1_c3/evalset.json` | the dense validation eval set; the train loop's `heldout_loss` reads it by default |
| `eval/eic_v1_3_1_c3/evalset_sparse.json` | the t406 sparse validation eval set (43 targets) |
| `eval/eic_v1_3_1_c3/{assignment.tsv, scorable.tsv, non_scorable_assays.tsv}` | byte copies |
| `eval/eic_v1_3_1_c3/tracks_sparse.tsv` | the t406 index; staged paths rewritten to the Solar root |
| `score/val_truth/truth/<track>/<chrom>.npy` | validation truth cache of the 43 scored sparse targets, three chromosomes |
| `score/covariates_sparse.tsv` | the scorer covariates of the sparse entry; staged paths rewritten |
| `score/frozen_code/` | copy of the frozen t399 scorer code (Fir `/scratch/mforooz/t399/entry/code`) |
| `BUILD.json`, `MANIFEST.tsv`, `SHA256SUMS` | build record and checksums |

## Rows

Kept: every row with `in_eic` other than `blind`. The blind rows' files were never opened.
The PI ruling of 2026-12-08 on controls also drops a `chipseq-control` row when (1) no non-blind
row cites its experiment through `control_measurement_id`, or (2) its `cell` is empty. Citation is
matched by experiment, so the depth, MAPQ and nodedup views of a cited control stay.
`tables/eic_v1_3_1_c3/dropped_controls.tsv` lists the dropped rows with the reason.

Counts (job 9295886): the source has 2,737 rows, of which 78 are blind. The ruling dropped 130
control rows over 21 experiments: 20 experiments have no cell (8 of them are also uncited), and
1 experiment (ENCSR814EAU, cell C17) has a cell but no citation. 2,529 rows were kept.
`pairs.tsv` went from 15,085 to 14,380 rows.

340 kept rows (36 of them validation rows) cite a dropped control, all of them cell-less
controls. Five of the 43 sparse validation targets are among them: C17M29, C23M26, C27M03,
C27M13 and C27M24. Training and the counts prediction do not read `control_measurement_id`.
The signal export of `predict.py` reads the cited control, so it fails for these five targets.

## Use on Solar

```bash
R=/project/compbio-lab/mfa76/t412/data
python tools/minicandi/train.py --config <cfg.json> --tables $R/tables/eic_v1_3_1_c3 --seed 0 --out <run>
#   cfg.json: the baseline settings with "average_h5": "$R/aux/eic_v1_3_1_c3_average.h5"
python tools/minicandi/predict.py --run <run> --tables $R/tables/eic_v1_3_1_c3 \
    --evalset $R/eval/eic_v1_3_1_c3/evalset_sparse.json --split val --out <pred> \
    --fraglen-table $R/aux/eic_v1_fraglen.tsv
```

The genome is found at `<tables>/../../genome`, so no `genome_dir` is needed. The eval sets carry
the subset tables' `tables_sha256`, so `predict.py` accepts them with these tables.

## Limits

- A run trained on these tables cannot be scored against the old Fir eval sets, and the old
  runs cannot predict with these eval sets: the tables sha256 differs.
- `cf_predict.py metrics` (gwcorr_sub) needs the frozen scorer. That code hardcodes Fir paths
  (`tools/t406/common.py` FROZEN = `/scratch/mforooz/t399/entry/code`, and Fir paths inside
  `score_entry.py`). It does not run on Solar without a code change. The truth cache and the
  covariates are staged for that change. `r_mu_obs` (Pearson of the predicted mu with the
  observed target counts) needs only `predict.py` output and the staged counts.
- The index columns `pred_counts`, `pred_raw`, `pred_signal_*`, `uncapped_raw` and `floor_raw`
  still name Fir files: they are the old run's outputs, and they are not staged.

## Rebuild (Fir)

```bash
sbatch /scratch/mforooz/t412/subset_code/run_subset.sh
```

The script runs `subset.py build`, `average`, `manifest`, and `verify --smoke` with the candi_venv
python, 8 CPUs, 32000M and 3 h on account def-maxwl. Each step skips the files already written.
