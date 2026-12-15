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
