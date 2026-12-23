# Which experiments the averaged input is built from

Run 2026-12-15 on Fir, on `/scratch/mforooz/t434/aux/eic_v1_3_nd_trainval_blind_average.h5`,
joined against `tables/eic_v1_3/measurements.tsv` on the `in_eic` column.

| quantity | value |
|---|---|
| measurements summed into the file | 338 |
| of those, training | 294 |
| of those, validation | 44 |
| of those, blind | 0 |
| summed but absent from the table | 0 |

The blind entry uses the train-plus-validation model, so validation rows are expected and allowed.
No blind row is present, so the averaged input carries no information from the experiments the
entry is scored on.

## The one mismatch the role check reports

`rolecheck_blindavg.tsv` reports one track with a mismatch, H3K4me2:

| | |
|---|---|
| summed, not expected | `ENCSR806XIU.br2.uniform.base` (replicate 2, single-ended, 32,791,432 reads) |
| expected, not summed | `ENCSR806XIU.pooled.uniform.base` (pooled, mixed run type, 59,820,294 reads) |

Both rows are the same experiment, the same cell C25, the same assay, and both are validation
(`in_eic = val`). It is a one-for-one swap inside one experiment, 1 of the 11 experiments that
build the H3K4me2 average and 1 of 338 overall. The averaged file is the one the model was
trained against, so rebuilding it to match the blind table's choice would make the model's input
disagree with its training, which is the worse error.
