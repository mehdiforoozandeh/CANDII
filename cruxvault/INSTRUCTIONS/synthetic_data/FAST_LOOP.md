# The fast loop: design, optimize, test

## Setup

Solar, node cs-venus-03: 4 GPUs (RTX 2080 Ti), 48 CPU cores. A run trains miniCANDI on chr1,
chr8 and chr21 for 160,000 windows, then scores it. Selectors: median `r_mu_obs` on sparse
validation (43 targets) and on the paired-end hold-out fold (14 targets), both at the EIC-fair
setup. Arms are compared per target, seed-averaged, with a 95% bootstrap interval over targets
(`tools/t412/fastloop/paired.py`).

## Measured cost per step (December 2026)

| step | time | runs on | measured from |
|---|---|---|---|
| generate one synthetic set (684 tracks, 12 GB) | 2.2 h | 12 CPU cores | job 512663 log |
| build merged training tables | 2 to 5 min | CPU | jobs 512673, 512943 |
| stage tables to the node's local disk | about 5 min | GPU job | job 512944 log |
| train (160,000 windows) | 25 to 29 min | 1 GPU | runs.tsv `train_seconds` |
| fast scores (both selectors) | 5 to 6 min | 1 GPU | runs.tsv `score_seconds` |
| headline scorer (three goals) | 85 to 88 min | 1 GPU, held | runs.tsv `headline_seconds` |

One run took about 2 h, of which the headline scorer took 70%. With 4 GPUs the loop gave about
2 runs per hour, i.e. one 3-seed arm per 1.5 h. A new generator version took a further 2.2 h.

## Bottlenecks and fixes

1. The headline scorer holds a GPU for 87 min, and the selectors do not use it. Fix: the fast
   loop runs with `--skip-headline`. Only finalist arms get the headline scores. Gain: a run
   drops to about 37 min, so throughput goes from 2 to about 6.5 runs per hour.
2. Generation makes far more data than a mix uses. At the best share (0.1) the mix used 6 of 32
   synthetic cells. Fix: generate only the cells that the planned mixes use, and generate from
   the Average with no planted biology (no annotation, no cell programs). Gain: minutes instead
   of 2.2 h.
3. Bad synthetic sets were found only after GPU training. Fix: the realism checks
   (`QUALITY.md`) run on CPU before training; a set that fails is not trained.
4. Seed noise is large (calibration ranges 0.36 to 0.76 across 3 seeds of one arm). Fix: rank
   arms only on the two selectors with paired per-target tests; use 3 seeds to screen and 6 for
   any arm that would become a claim.
5. One decision needs many arms (transform on or off, share, controls). Fix: a screen design.
   First, one transform at a time on top of the Average-copy control, 3 seeds each. Second,
   the full generator at the best share against its label-only control, 6 seeds each.

## Decision rule

An arm is a candidate fix when, against the original + augmented baseline:
- the paired-end hold-out gain has a 95% interval above 0, and
- the validation change has a 95% interval that includes 0 or is above it (at most 0.01 loss),
- and it beats its label-only control on the hold-out.
