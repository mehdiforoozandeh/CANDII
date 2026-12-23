---
title: rebuilding the EIC measurement tables on corrected accessibility data
kind: result
task: t434
date: 2026-12-20
---

# Rebuilding the EIC measurement tables

## The record was false, not the data

The store's own missing list said 148 measurements were never built. 112 of them were complete
on disk the whole time, with their counts files, their checksums and their provenance records
in place. We spent a day of compute buying back four experiments that the list had hidden. The
bookkeeping was wrong; the data was not.

Every one of the 97 rows the rebuild gained was verified a second way, against the disk rather
than against the list that proved unreliable: 97 of 97 have a counts file, its SHA-256 equals
the table's cell exactly, and its provenance names the right measurement. Zero failures. Their
directories were created between 2026-11-11 and 2026-11-30. The table that excluded them was
built on 2026-12-02, so every one of them predates its own exclusion by at least two days.

## What this changes in the training data, and what nobody may conclude from it

| | head `eic_v1_3_2` | rebuilt |
|---|---|---|
| digestion-assay training experiments present | 34 | 34 |
| of those, with a primary view | **16** | **30** |
| validation | 1 of 3 | 2 of 3 |
| blind | 1 of 1 | 1 of 1 |
| transposase-assay training | 4 of 4 | 4 of 4 |

Every earlier result, our challenge entry and the first recipe included, was trained on 16 of
34 digestion-assay experiments. This rebuild gives 30. That is a large change in training data
arriving at the same moment as a recipe change. **Nobody may attribute a difference between
the old numbers and the new ones to the recipe.**

The four still without a primary view are ENCSR191FOV, ENCSR269SIA, ENCSR275ICP and
ENCSR921NMD. The validation one is ENCSR437AYW. The version label says so in its own name:
`eic_v1_6_acc30of34` is computed from the data by `version_label.py`, never typed.

## The processing correction

The processing audit found the layer built from ENCODE's published alignments had used an
assay median fragment length instead of a published one, invalidating 347 stored rows. The
ruling is that every measurement uses the fragment length ENCODE published for the alignment
its counts come from.

I confirmed that per row rather than per layer. The release was read from each source
alignment's own portal record, following a pooled measurement to the replicates it was pooled
from. All 278 recounted rows in the tables take their reads from an ENCODE3 alignment, and
every one of the 230 with a published value uses the ENCODE3 value. Zero rows disagree with
their own alignment's source. The 48 controls carry no published length of their own and keep
the documented rule, the mean of their experiments' published values. The two rows with the
replicate-numbering fault are our own alignments from reads, so ENCODE4 governs them, and they
take 220 and 205, matching ENCODE4 exactly.

**The recount is exact.** A track's total count scales with its extension length, so the
measured change must follow the change in that length. Over all 280 recounted rows the
measured ratio and the implied ratio agree to a maximum relative difference of 0.0001. Zero
rows where the extension moved and the counts did not. Ratios run 0.675 to 1.913, median
1.000.

## A silent revert, caught by the superset check

Rebuilding the tables whole reads the measurement directories as they stand. Three experiments
had been rebuilt by an earlier correction into their own stores, and the whole rebuild quietly
put all 23 of their rows back to the truncated replicate, with the wrong depth, run type, read
length, quality covariates and fragment length. Nothing in the chain complained. The dataset
check's superset gate found it.

`restore_head_rows.py` now makes the superset property exact. A row the head holds keeps the
head's line unless the processing audit listed it or a decision wrote it into
`eic_complete/ALLOWED_CHANGES.tsv` with status `landed`. The stage prints what it allowed,
what it held back, and which patterns are still pending, so a change that never arrives is
visible rather than silent.

## Rows dropped, and why

Twenty ablation-arm rows were dropped: the three depth arms, the unfiltered-quality arm and
the duplicates-kept arm of ENCSR083STA, ENCSR184LMY, ENCSR489NAM and ENCSR521AIV. Their
pseudoreplicate read halves exist on no cluster and in no tape archive. Nothing downstream
reads them. The complete pass can rebuild them. Their base views were all present and kept.

Row arithmetic: 2683 head + 97 gained - 20 ablation arms - 54 uncited controls = **2706**.

## What the dataset check says

Every gate reports zero except two. The 345 rows the processing audit corrected are the
intended change. The 2,183 arms whose halves do not derive from the parent split are
pre-existing: the head checked against itself reports 2,161, so the rebuild carries that
condition forward and adds 22 with its new rows. It is a long-standing property of the head,
not a regression, and it is worth a separate look.

## Cost, measured

| stage | wall | core-hours |
|---|---|---|
| build the tables from the measurement directories | 50 min | 6.66 |
| fill covariates, drop unbuildable rows, fragment lengths | under 1 min | 0.02 |
| recount 270 measurements, six at once | 20 min | 2.4 |
| point the tables at the corrected store, hold back, drop controls | under 1 min | 0.01 |
| compare every recounted row's counts against its implied ratio | 15 min | 1.0 |
| dataset check | 5 min | 0.3 |
| average file (each of two builds) | 21 min | 1.4 |
| my own failed attempts | 11 min | 0.6 |

One recount is 22 seconds and 5.4 GB of memory. Eight at once exceeds 32 GB; six at once on
48 GB is safe.

## Rerunning when an experiment is added or replaced

Every stage reruns, because the tables are rebuilt whole, but only one does per-measurement
work. Building the tables re-verifies every measurement directory, 50 minutes, and is the
floor. The covariate fill, the fragment-length table, the hold-back, the control drop and the
checks are whole-table passes of seconds to minutes. The recount skips any measurement whose
record shows a passed gate, so one added experiment means about eight recounts, three minutes.
The average file and the evaluation set are whole-table rebuilds. The practical floor for one
added experiment is a little over an hour, dominated by the two stages that cannot be done
incrementally.

## Reproducing this

`slurm/t434/eic_rebuild_all.sh` runs the whole chain in one job with no hand steps. Every
stage is skip-if-exists. Its helpers are in `slurm/t434/eic_rebuild/`. Nothing in it reads or
writes a blind artefact.

## The chain, proven end to end

Every stage ran, from the verified measurement directories to the average file and the
validation evaluation set. Final version `eic_v1_6_acc30of34`, 2,706 rows.

Before the average build was trusted on the new tables it was made to reproduce the head's own
average bit for bit from the head's tables. That gate passed. The new average then differs
from the head's (8,601,930,185 bytes against 8,598,890,254, different checksums), so the
corrected counts did reach it. No track's contributing-cell count changed, which is right: the
97 gained rows are new views of experiments the tables already held, so the experiment count
is unchanged at 374.

| | head | new |
|---|---|---|
| measurements | 2,683 | 2,706 |
| experiments | 374 | 374 |
| primary views the model can sum | 776 | 796 |
| reads in those views | 26,986,804,831 | 31,260,883,012 |
| validation imputation targets | 63 | 69 |
| validation correction pairs | 1,480 | 1,488 |
| validation replicate pairs | 3,134 | 3,509 |

The validation evaluation set was rebuilt and checked: 0 problems. The blind evaluation set,
the blind tables and the freeze file were never read or written.

Total cost of the rebuild, from the job record: 18.0 core-hours over 1 hour 55 minutes of
wall time across five jobs.
