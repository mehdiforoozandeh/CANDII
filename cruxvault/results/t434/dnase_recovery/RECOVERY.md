# Accessibility recovery: 15 primary views the frozen tables record as never built

Date: 2026-12-19. Cluster paths verified the same day.

## What was wrong

`tables/eic_v1_3/missing.tsv` lists 148 measurements with the reason
`not built (no provenance.json)`. 112 of those 148 have a `provenance.json` on disk and are
complete. They belong to 16 experiments. The record is false and the cause was not established.

The effect falls almost entirely on one assay. Counting distinct experiments in
`eic_v1_3/measurements.tsv` where `arm_knob` is empty or `base`:

| assay | split | present in some form | with a primary view |
|---|---|---|---|
| DNase-seq | train | 34 | 16 |
| ATAC-seq | train | 4 | 4 |
| DNase-seq | val | 3 | 1 |
| ATAC-seq | val | 0 | 0 |

So 18 training and 2 validation accessibility experiments lack a primary view. The transposase
assay contributes none of the shortfall.

Of the 18 training experiments, 14 are complete on Nibi disk and 4 have only their single-end
ablation arm on either cluster (build-list rows 280, 396, 132 and 113; 20.247, 35.535, 17.141 and
17.680 GB of source reads). The 4 are excluded from this round: one has a recorded history of
dying repeatedly in duplicate marking on memory, and together they move the training pool from
34 to 38, the smallest gain for the largest cost available.

Of the 2 validation experiments, 1 is complete on disk and 1 was never built.

## The entry rule is NOT met by this recovery

`tools/onion_eval/evalset.py:146` sets `IMP_MIN_VAL, IMP_MIN_CELLS, IMP_MIN_TRAIN = 3, 3, 5`.
`scorable_rows` builds its assay list from the distinct assay names in the rows, so DNase-seq and
ATAC-seq are judged separately rather than pooled.

Qualifying validation tracks for DNase-seq, applying the code's own `_halves` test:

- before: 1 track, 1 cell
- after this recovery: 2 tracks, 2 cells
- required: 3 tracks, 3 cells

**The new board definition does not take effect at 2 qualifying tracks.** DNase-seq stays out of
every macro and out of the composite, and goes on being reported apart. The never-built
validation experiment is the only third cell, so the board-definition ruling and the decision to
build that experiment are coupled, not independent. The ruling is contingent until that
experiment is built.

Training was never the binding constraint: within DNase-seq the qualifying training pool goes
from 16 to 30 against a threshold of 5.

## Cost of adding the third validation track later

About 46 CPU-h reserved, not a second full board pass of about 1,689:

| stage | reserved |
|---|---|
| prediction, three seeds, one task each | 26 |
| seed mean, whole board | 8 |
| blend, one task | 7.5 |
| entry, one task | 3.75 |
| collect | 1 |

Every board stage is a per-target array, and `collect` rebuilds the macros and the composite from
the per-track score files, so the other targets are neither re-rendered nor re-scored.

**This holds only because that experiment is a validation experiment and so changes no target's
input list.** The 14 recoveries are training experiments and do change every target's inputs,
which is why a full board is needed now and cannot be done incrementally. If anything later
touches the training pool again, the 46 becomes 1,689.

## Data movement

Three Globus transfers, Nibi to Fir, `--sync-level checksum`, 0 faults, 20,580,220,088 bytes in
all. 26 of the 42 required half tagAligns came from four nearline archives (10,023,241,454 bytes);
the recalls took about three minutes, not the hours first estimated.
