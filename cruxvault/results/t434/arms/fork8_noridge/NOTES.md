# fork 8, no-ridge arm: the frozen recipe without the neighbour-cell blend

PI ruling (2026-12-15): every board also carries an arm for the recipe WITHOUT the neighbour-cell
ridge, so the blend's contribution is visible on each board instead of inferred from validation
alone.

## The arm

`recipe_v1_noridge.json` is `recipe/recipe_v1.json` with `cross_cell.mode` changed from `late` to
`none`, and nothing else. Checked, not asserted:

```
cross_cell: {'mode': 'late', 'weight': 0.625, 'store': ''} -> {'mode': 'none', 'weight': 0.625, 'store': ''}
differing keys: ['cross_cell']
```

`weight` and `store` are left as they are: `recipe.cmd_materialize` reads them only when the mode
is `late`, so changing them would be a second edit with no effect. The file passes
`python -m tools.t434.recipe validate`.

The arm needs no fusion stage. `recipe.cmd_materialize` takes the fused store only when the mode
is `late`; with `none` it reads the plain core store. So on the genome-wide validation board the
arm is the board's stage B minus the fusion array: `slurm/t434/submit_valboard_noridge.sh`, with
the job body `slurm/t434/valboard_noridge_job.sh`.

## What `cross_cell.store: ""` means

The empty string is not a missing path. `recipe.cmd_materialize` reads
`recipe["cross_cell"].get("store") or a.fused_store`, so an empty `store` means "take the fused
store named on the command line". The validation board passes `--fused-store /scratch/mforooz/
t434/valboard/cores_late`, built by its own `t434_vb_fusion` array (`slurm/t434/submit_valboard.sh
board`). That array has not been submitted: stage A was still running on 2026-12-15 (54 of 129
core tasks COMPLETED, 12 RUNNING, 3 PENDING; `sacct -j 10719617,10719621,10719622`). So no
genome-wide ridge exists yet, on any board.

The only ridge that does exist is fork 8's, on the pilot chromosomes chr1, chr8 and chr21
(`/scratch/mforooz/t434/fusion`, Fir job 10647530). It does not cover the 23 chromosomes that the
validation board and the 256-region confirmation set span.

## Cost, and why nothing was submitted here

Entry array: 43 model rows, 5 CPUs, time limit 0:45:00 from `valboard/plan.tsv`; the array keeps the board's 45 task ids so the gate asks 45 x 5 x 0:45 = 169 CPU-h worst
case (tasks x CPUs x time limit). That is above the 100 CPU-h ask-first line, so the submitter was
written and left for a human to run. It also waits on stage A.

## Status

Set up, not run. No number on this arm yet.

## Held on 2026-12-15: the genome-wide mean core does not exist yet

The entry stage materializes from `<store>/<run>/ens_arithmetic/val/<track>.h5`, written by
`t434_vb_coremean`. That job is PENDING, and the `ens_arithmetic` folder already on `/scratch`
is the **pilot** mean of fork 8, not the genome-wide one. Measured, not assumed:

| core | C02M22.h5 | mtime | folder |
|---|---|---|---|
| `ens_arithmetic` | 211,604,832 B | 2026-12-14T03:45 | 8.5 G |
| `seed0` (genome-wide, 42/42 done) | 1,454,982,128 B | 2026-12-14T18:09 | 58 G |

The ratio is 6.88. chr1 + chr8 + chr21 is about 441 Mb of about 3,100 Mb, i.e. 7.0x. So the file
holds the three pilot chromosomes. Submitting the entry array with `--chroms all` against it would
either fail or, worse, produce genome-wide numbers from pilot cores.

Stage A on 2026-12-15T18:5x UTC: seed0 42/42 COMPLETED; seed1 12 COMPLETED, 12 RUNNING, 19 not
started; seed2 43 not started; `t434_vb_coremean` PENDING. A task takes 3:32 to 4:05 at `%12`, so
roughly 12 h for seed1, 16 h for seed2 and up to 4 h for the mean: about 32 h before the entry
array can run.

## Which ceiling and rho the arm uses: a choice worth naming

`recipe.cmd_materialize` takes its cap and rho from `--loco-fits` when given, overriding the
recipe's own values. The board's default entry passes `valboard/fits/loco_late.json`, which
`valboard/make_fits.py` fits **on the fused renderings** (C16 decision 9: "Recipe v1 renders the
fused core, so its ceiling and rho are fitted on the fused renderings"). recipe_v1.json's own
`cap.values` and `height.rho` are those same late-fusion fits.

This job body passes the same `loco_late.json`, so the arm changes exactly one thing, the blend,
and holds the fits fixed. That is the brief's "nothing else changed".

Fork 8 made the other choice on the pilot chromosomes: "each side's ceiling and rho are fitted on
its own renderings" (`fork8/FORK8.md`). Under that choice the arm would need its own genome-wide
LOCO fit from an unfused grid, which does not exist and would cost a grid stage.

The two answer different questions. Holding the fits fixed isolates the blend. Refitting each side
asks what the recipe would be worth had the blend never been chosen. The arm as built is the first.
Flagged for the PI rather than decided here.
