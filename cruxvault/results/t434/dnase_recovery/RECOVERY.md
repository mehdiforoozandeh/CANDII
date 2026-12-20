# Accessibility recovery: 15 primary views the frozen tables record as never built

Date: 2026-12-19, extended 2026-12-20. Cluster paths verified on those days.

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

## Second reason the fix matters: the bug inflates the noise of the headline metric

The accessibility group holds one validation experiment yet carries a quarter of the score. Its
seed standard deviation is 0.1054, five times the next largest group, and that single-experiment
group is why the metric's seed noise is 0.0209 rather than 0.0027. The full-length
hyperparameter-search run of 2026-12-19 came back a tie for this reason: it gained correlation in
all four mark groups but by 1.073 seed noise against a threshold of 2.

So the dropped training data has been inflating the noise of the metric every experiment is
judged by, not only weakening the predictions. This recovery takes the group from 1 qualifying
validation track to 2, which should lower that variance. It is an independent reason to fix the
table, separate from prediction quality.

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

Four Globus transfers, Nibi to Fir, `--sync-level checksum`, 0 faults, 20,580,220,088 bytes in
all. 26 of the 42 required half tagAligns came from four nearline archives (10,023,241,454 bytes);
the recalls took about three minutes, not the hours first estimated.

## Nearline archive state, for anyone who needs these tars again

The archives differ in whether they are still on disk, and that decides whether a recall takes
minutes or fails. `stat -c %b` on the 23 tars of `scratch_archive_2026-11-17`:

- every `onion-work__*` tar reports 118 to 459 million blocks, so it is on disk. These recalled in
  about three minutes.
- every `onion-fastq__*` tar, both `t112_cf-fastqarms-harvest__*` groups and the large
  `t112_cf__*` and `EIC_REPRO__000` tars report `blocks=1` against sizes of 26 GB to 338 GB, so
  they are migrated to tape with no blocks on disk. 14 of the 23 are in this state.

A naive `tar -x` against an offline tar is not reliable. One such read ran two hours and then
failed with `Cannot read: No data available` / `At beginning of tape, quitting now`, exit 2, with
nothing extracted.

**That is the offline state, not damage, and it was proved rather than inferred.** Three
measurements on the same tar:

- `lfs hsm_state` returns `(0x00000009) exists archived, archive_id:1`. The flags are
  `HS_EXISTS | HS_ARCHIVED`, with no `lost` and no `dirty` flag, so the copy is intact.
- reading the first 1 MB with `dd` **succeeded**, in 711.677 s at 1.5 kB/s. The same read of an
  on-disk tar took 0.254845 s at 4.1 MB/s, about 2,800 times faster. The slow read is the recall
  latency, not an error.
- after that read the tar's block count went from 1 to 421,965,896, so the recall completed and
  the file is now on disk.

So a patient reader does trigger and complete the recall; the earlier two-hour failure was the
recall not finishing before `tar` gave up. The lesson is to stage an offline tar first, or expect
a single read to take tens of minutes before the first byte. Nothing in this archive set is lost.

## Two costing facts that are easy to lose and expensive to rediscover

**The two blind boards are one prediction pass, not two.** The blind board carries two truths,
the challenge organizers' original processing and their renormalized one, and both score the
same set of predictions. The second truth is a scoring stage. Anyone who budgets two prediction
passes for it will over-reserve by about 3,344 CPU-h.

**The neighbour-cell ridge does not survive a retrain, even though it is not the model.** It is
fit on the training tables. This recovery changes the training tables, so the ridge has to be
refitted along with everything that descends from the checkpoints. On the blind board that is
383 CPU-h that looks reusable and is not. The rival methods and the naive baselines, by
contrast, genuinely are unaffected and are not recomputed.

## What the combined rebuild costs in attribution

The principal investigator ruled on 2026-12-20 that one rebuild carries all three changes
together: the 14 recovered accessibility experiments, the control filter that drops the 9
uncited background-control experiments, and the 15 corrected rows. One rebuild, one retrain.
They weighed the best final model against clean attribution and took the model.

So any movement in the scores after this retrain cannot be assigned to the recovery alone. That
cost is accepted and is on the record here. What softens it: the control filter acts on
ChIP-seq and the recovery acts on accessibility, so the two remain partly separable after the
fact by looking at the assay groups apart. The 15 corrected rows are a third, smaller term and
are not separable this way.

## The build script's own time projection is wrong for these experiments, by sevenfold

When it submits the never-built validation accessibility experiment, the build script prints
"288.2 M reads, projected 7.5 h" and would give the job a 1-day limit by default. The merge step
of that experiment then ran over 50 hours, twice, without finishing. The first attempt took that
default and timed out; the second got 7 days and died of a node fault at 52.382 hours.

**Do not take that projection for a short-read accessibility experiment.** The projection is
driven by read count, and these libraries are 36 bp paired reads, which makes the single-threaded
pairing step far slower per read than the projection assumes. Override the limit explicitly.
Every attempt built on the projection was going to fail however many times it was retried, which
is why the next attempt is a different shape rather than another throw of the same dice.

## The duplicate-marking failure had a named cause and a fix already in our code

The largest of these experiments died four times in duplicate marking with "GC overhead limit
exceeded". That is Java heap exhaustion, not the operating system killing the job: the logs
record no kill, and the peak resident memory was well under the job's allocation. The pipeline
sets that stage's heap from the job's memory request, and the default gives it 12 GB against a
billion-read library; it read 308 million records and then thrashed.

`tools/onion_data/fastq_dnase.py` already documents and implements the fix, written against this
very experiment: a job requesting at least 150 GB makes the pipeline choose a larger profile for
that stage, 65 GB with a 58 GB heap. That path had never been exercised on it.

**Size only that experiment this way.** These clusters bill memory as cores, so a 150 GB request
is charged like roughly 38 cores whatever it uses. The other experiments in this group failed on
time, not memory, and the ordinary 62.5 GB shape bills about 16. A job sized for another
experiment's failure mode costs two and a half times as much and fixes nothing.

Related: the signal pass inherits whatever memory and wall time the build submission is given.
Historically it completes in 18 minutes to about an hour at the ordinary shape. Giving it the
build's 7-day, 150 GB shape reserves about 6,384 CPU-h for under an hour of work. Set its shape
separately.

The validation build submitted on 2026-12-20 carries the oversized shape for both stages, because
it went out before this was understood. Its reservation is not a measurement of what that build
needs.
