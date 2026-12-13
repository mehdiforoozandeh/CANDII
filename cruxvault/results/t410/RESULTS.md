# Late-fusion tuning sweep on the pilot chromosomes (t410, child of t409)

Date: 2026-12-11. Exploratory stage (PI: pilot chromosomes only). Setup: ontology neighbor pool, validation sparse set (41 of 43 targets; the regression fails on 2 by construction), chr1, chr8 and chr21, EIC-fair protocol. Each row compares one setting with the seed-0 control by the median per-target gwcorr delta and its paired-bootstrap 95% interval. The seed-to-seed noise floor (t409) is -0.0018 (-0.0036, -0.0000). Control median on these 41 targets: 0.5385.

| setting | k (nearest cells) | control blend weight | median delta (95% CI) | targets up |
|---|---|---|---|---|
| regression alone | 5 | 0 | -0.0173 (-0.0566, +0.0242) | 19/41 |
| | 5 | 0.25 | +0.0005 (-0.0222, +0.0319) | 21/41 |
| | 5 | 0.375 | +0.0108 (-0.0120, +0.0333) | 24/41 |
| first pass (t409) | 5 | 0.5 | +0.0129 (+0.0004, +0.0331) | 27/41 |
| | 5 | 0.625 | **+0.0174 (+0.0046, +0.0261)** | 28/41 |
| | 5 | 0.75 | +0.0140 (+0.0050, +0.0192) | 29/41 |
| | 2 | 0.5 | +0.0107 (+0.0023, +0.0232) | 28/41 |
| | 10 | 0.5 | +0.0129 (+0.0004, +0.0330) | 27/41 |
| no neighbors | 0 | 0.5 | +0.0046 (-0.0280, +0.0108) | 21/41 |

Paired neighbor test (compare/k5_w0.5_vs_noneigh_w0.5.tsv): late fusion with k = 5 against the same blend without the nearest-cell features gained +0.0119 (+0.0048, +0.0176), 30/41 targets up.

## What it shows

1. The neighbors carry the gain. Removing the nearest-cell features drops late fusion's gain from +0.0129 to +0.0046 (CI spans 0), and the paired test puts the neighbors' own share at +0.0119, with a CI clear of 0 and about 6x the seed noise.
2. The blend should lean on miniCANDI. The regression alone is worse than the control (-0.017), and the gain rises as miniCANDI's weight goes from 0.25 to 0.625, then falls slightly at 0.75. Weights 0.625 and 0.75 have narrower CIs than 0.5, clear of 0.
3. The neighbor count barely matters between 2 and 10. k = 10 gave the same median as k = 5 (many targets have fewer than 10 usable neighbors; effective k ranged 2 to 10).

## Caveat

The best setting (weight 0.625) was picked on these 41 targets and three chromosomes, so its +0.0174 is optimistic. A confirmation must score it on chromosomes not used for the pick.

Rebuild: `bash runall.sh`. Jobs: slurm/t409/submit_late_sweep.sh, ids in DECISIONS.md (2026-12-11).
