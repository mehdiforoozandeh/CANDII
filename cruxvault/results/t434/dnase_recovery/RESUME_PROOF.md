---
title: resumption of a DNase build -- diagnosis, change, and the proof on disk
updated: 2026-12-20
---

# What this page settles

Two things, both by measurement rather than by reading configuration.

1. A resubmitted DNase build used to repeat every finished call. The cause is in our own
   wrapper, not in Cromwell. The fix is a configuration change, now committed behind a switch
   that is off by default.
2. With the switch on, a resubmission reuses finished calls. **15 of 15 calls came back as
   cache hits in a metadata file on disk.** Job 30819239 on Nibi.

# The diagnosis

Cromwell's call caching was already switched on and had never once fired. Every call of every
completed build reported `effectiveCallCachingMode: ReadAndWriteCache`, `allowResultReuse: true`,
`hit: false`, `result: Cache Miss`. Three independent causes, each sufficient on its own:

1. **The database was in memory.** `tools/onion_data/fastq_dnase.py` wrote a Caper config with no
   `db=` key. Caper 2.3.2 sets `DEFAULT_DB = DB_IN_MEMORY` (`caper/cromwell_backend.py:125,150`),
   so the `CALL_CACHING_*` tables died with the Java process at job end.
2. **The execution root was node-local and named after the job.** `caper_conf` put
   `local-out-dir` under `--tmp`, and `build_row.sh` passed `--tmp "$SLURM_TMPDIR/align"`. A
   completed build's `workflowRoot` reads `/localscratch/mforooz.<job id>.0/align/cromwell_out/...`.
   That path does not exist for a new job on a new node.
3. **The wrapper deleted it.** `build_row.sh` ran `rm -rf "$SLURM_TMPDIR/align"`.

The behavioural confirmation is the ENCSR437AYW history. Its third attempt (job 30813320_56,
started 04:40:13 local on 2026-12-20) re-ran `concatenate_fastqs.cat`, `cutadapt`,
`trim_fastq_to_length`, and both `bwa aln` calls, reaching `bwa sampe` only at 05:49:04. The
second attempt had already finished all of that and had then run `sampe` for over 50 h. The
resubmission repeated about 69 minutes of finished work, every task at `retry=0`.

# The change

Commit 9c368ccf, on `exp/t434-final-recipe`. Two files.

`fastq_dnase.py` gains `--resume-root` (environment variable `ONION_RESUME_ROOT`). When it is
set, `caper_conf` emits `db=file` with `file-db=`, and points `local-out-dir` and `local-loc-dir`
at `<resume root>/<experiment>.<run dir name>`. One directory per build, because HSQLDB takes a
single writer and several builds run at once. When it is unset, `caper_conf` emits the same seven
lines as before, byte for byte, so nothing changes for a build that does not ask for it.

`build_row.sh` passes the flag through and, **only after the align step succeeds**, deletes that
build's tree. On a failure the tree is what the resubmission resumes from.

# The proof

Row 1004 of the build list (ENCSR794OFW, unit `br1tr2ln6`, base arm, 0.005 GB) is the smallest
DNase row there is. Everything below ran under `/scratch/mforooz/t434_resume_test`, with its own
work, FASTQ and resume roots, so none of the production builds was touched. This unit is
single-ended, so the workflow ran `bwa samse` where a paired-end build runs `bwa sampe`. Call
caching does not distinguish them.

| job | what it was | wall | outcome |
|---|---|---|---|
| 30818461 | first run, resume on | 8:21 | COMPLETED, `ALIGN_DONE` written, 342 files and 216 MB in the resume tree |
| 30819239 | `ALIGN_DONE` moved aside, resubmitted against the surviving tree | 9:46 | COMPLETED, **15 of 15 calls Cache Hit** |
| 30819235 | fresh resume root, 5-minute wall limit | 5:19 | TIMEOUT, killed by SLURM, 8 calls finished, database intact |
| 30819809 | resubmission of the timed-out build | 7:xx | COMPLETED, **8 hits and 7 misses**, exactly the 8 calls that had finished |

The second pair is the realistic case and the one that matters. Job 30819235 was killed by the
wall-time limit, which is how an attempt dies in practice, and HSQLDB recovered from that hard
kill with no intervention and no hand-holding of the stale `cromwell_db.lck`. Its resubmission,
job 30819809, workflow `80b69f5d-ae87-48db-94dd-7491c9db6272`, reused precisely the eight calls
that had completed and ran only the seven that had not:

```
hits:   cat, decompress, trim_fastq_reads_to_length, compress, aln, samse,
        sort (by name), view (sam to bam)
misses: merge, filter_reads, sort (by coordinate),
        revert_original_base_qualities_and_add_mate_cigar,
        mark_duplicates_with_mate_cigar, view x2 (the two filter steps)
```

The alignment calls are in the hit set. That is the expensive class, and it is the class
ENCSR191FOV would otherwise repeat.

The hits from job 30819239's `metadata.json`, workflow `0b1cd15c-de56-47df-ab62-c9e655a1aaa4`,
status Succeeded, every one naming the earlier call it reused:

```
aln                                               Cache Hit: 5fcd2960-...:align_fastq_with_bwa.aln:-1
samse                                             Cache Hit: a266814b-...:make_sam_from_sai_and_fastq.samse:-1
merge                                             Cache Hit: c2d62980-...:merge_name_sorted_bams.merge:-1
filter_reads                                      Cache Hit: 0068f85c-...:flag_qc_fail_...filter_reads:-1
mark_duplicates_with_mate_cigar                   Cache Hit: b4828229-...
revert_original_base_qualities_and_add_mate_cigar Cache Hit: 09752164-...
sort (by coordinate), sort (by name), view x3, cat, compress, decompress, trim_fastq_reads_to_length
calls 15   HITS 15   misses 0
```

# What it costs

**File count is not the problem.** A whole DNase execution tree is 342 files for one replicate.
The count follows the number of tasks in the workflow, not the amount of data, so a large
experiment produces about the same count. Nibi `/scratch` stands at 224k of 1,000k files.

**A resubmission is nearly free.** Caper already writes
`duplication-strategy = ["soft-link", "hard-link", "copy"]`, so a cache hit soft-links the earlier
output instead of copying it. The resumed workflow's whole directory measured 449 KB, and every
reused BAM, SAM and SAI in it is a symbolic link. A resubmission therefore adds a few hundred
small files and no data.

**Bytes during the first run are the real cost, and they are serious.** The change moves
Cromwell's execution tree from the node's own disk to the shared filesystem for as long as a
build is unfinished. Scaling from the live ENCSR437AYW build, `out.sam` runs 464.8 bytes per
pair, so ENCSR191FOV's 387,382,517 pairs give about 180 GB of SAM alone, and the pipeline keeps
roughly seven further whole-alignment BAMs through merge, flag, sort, mate-cigar, mark and the
two filter steps. The order of magnitude is **400 to 500 GB on `/scratch` per unfinished large
build**, plus that build's read and write traffic moving onto the shared filesystem. Nibi
`/scratch` holds about 5.9 TB of the 20 TB soft quota, so the space exists. The I/O cost was not
measured and is the open risk: the small test cannot show it.

# Measured while this ran: the live alignment rate

The slow step is `bwa sampe`, in the align section, not the merge step. Progress is readable on
the compute node, so the rate did not have to wait for the build to finish. Five consecutive
batch completions of job 30813320_56, each batch 262,144 pairs, read from the task's `stderr`
timestamps:

| batch | epoch | interval | seconds per million pairs |
|---|---|---|---|
| 8 | 1797767005 | | |
| 9 | 1797767392 | 387 s | 1,476.3 |
| 10 | 1797767787 | 395 s | 1,506.8 |
| 11 | 1797768160 | 373 s | 1,423.0 |
| 12 | 1797768566 | 406 s | 1,548.8 |
| 13 | 1797768952 | 386 s | 1,472.5 |

Mean 389.4 s per batch over five intervals, which is **1,485.4 seconds per million pairs**, in
steady state and excluding startup. The spread across the five is 1,423 to 1,549.

This rate is higher than the 1,238 s per million the subsampled probe gave. The two are not
comparable and must never be averaged: the probe ran bare `bwa sampe` with its defaults, while
the pipeline passes `-a 750 -n 10 -P`, and the probe ran on a different node over a different
2 M-pair subsample.

What the live rate implies, with 387,382,517 pairs in ENCSR191FOV's single replicate:

- `bwa sampe` alone: 575,378 s, which is **159.8 h, or 6.66 days**.
- Everything else scales from ENCSR070CMW's non-sampe time (53.46 h minus 49.23 h at
  185.7 M pairs) to about 8.8 h.
- Total about 169 h against a 168 h ceiling. **It does not fit seven days.**

For ENCSR437AYW itself, 144,075,431 pairs at this rate give 214,000 s, so 59.4 h of `sampe`,
finishing about 17:15 local on 2026-12-21.

This is ENCSR437AYW's rate, not ENCSR191FOV's. Library complexity drives the 4.4-fold spread
seen across completed 36 bp builds, so ENCSR191FOV's own rate is still unknown. What the
measurement removes is the hope that the live build would come in near the better half of that
spread: it did not.

---

# A kill in the middle of a call loses that call

Measured, not reasoned. This is the fact every route decision below rests on.

Job 30819235 was killed by its wall-time limit at 07:01:20 EST. Nine calls had started. Eight had
written an `rc` file; one, `merge`, had not, because it was in flight when the wall landed.

In the resumption, job 30819809, `merge` came back a **Cache Miss** and ran again from the
beginning, while all eight calls that had an `rc` came back as hits.

So Cromwell's resumption granularity is the call, and a call is all or nothing. A kill in the
middle of a 160-hour `bwa sampe` loses all 160 hours. **The alignment must finish inside one
reservation.** Resumption moves the work that surrounds it across reservations; it cannot split
the alignment itself.

## What that means for ENCSR191FOV, in measured parts

Every timestamp on this page is EST, which is what `sacct`, `squeue` and the build logs write.

**Pre-alignment, 3.09 h.** On the live build, the driver's first line at 04:40:13 EST to `sampe`
starting at 05:49:04 EST is 4,131 s, so 1.148 h for 144,075,431 pairs. Inside it `cutadapt` took
504 s and the slower of the two `bwa aln` calls took 3,078 s; both scale with pairs. Scaled by
387,382,517 / 144,075,431 = 2.6888, pre-alignment is 3.09 h.

**Alignment, 159.83 h** at the live rate of 1,485.4 s per million pairs.

**Post-alignment, 5.74 h.** ENCSR070CMW's non-sampe time was 4.23 h at 185,661,452 pairs
(53.46 h wall minus 49.23 h of `sampe`). Its pre-alignment share scales to 1.48 h, leaving 2.75 h
of post-alignment, which scales to 5.74 h.

Total 168.66 h against a 168 h ceiling. **One reservation misses by about forty minutes.**

## The three-reservation route, and its real margin

Because the resume point must sit on a call boundary and `bwa sampe` is the only indivisible
block, the arrangement is three reservations, not two:

- **Job A**, about 4 h: concatenate, cutadapt, trim, both `bwa aln` calls, then killed a little
  way into `sampe`. The lost part of `sampe` is cheap.
- **Job B**, a full 7 days: replays the pre-alignment calls as hits in minutes, then gives almost
  the whole reservation to `sampe`. Hashing its inputs is tens of gigabytes, so a few minutes.
  Usable window about **167.5 h**.
- **Job C**: replays everything including `sampe` as hits, runs the 5.74 h of post-alignment.

Job B's margin over a 159.83 h call is **7.7 h, which is 4.8 per cent**.

Three things weigh against that margin, in order:

1. ENCSR191FOV's own rate is unknown, and our five completed single-call 36 bp builds ran at
   361.1, 433.3, 954.5, 1137.4 and 1582.4 s per million pairs. At 1582.4 the alignment alone is
   170.3 h and no single reservation holds it.
2. Within-run variation alone is plus or minus 4.3 per cent, measured across five consecutive
   batches of the live build, against a margin of 4.8 per cent.
3. The failure is deterministic. A node fault is bad luck and one retry fixes it. An experiment
   slower than about 1,540 s per million fails identically on every attempt, and resumption
   cannot help, because the call never reaches an `rc` file and so never caches. Each attempt
   costs a full 7-day reservation and about 2,600 CPU-h.

**Where the live rate sits, stated so it cannot be mistaken for the typical case.** 1,485.4 s per
million is second-worst of the five comparable builds, 94 per cent of the way from the best
(361.1) to the worst (1582.4). It removes the hope that this experiment family runs near the good
end of its own spread. It does not confirm a fear that it runs at the very worst.

## The shared-filesystem cost, retired by measurement rather than skipped

The step that holds the build for 160 hours is CPU-bound in the real pipeline, not only in the
subsampled probe. The live `bwa sampe` process on its node read ELAPSED 5,746 s against CPU TIME
5,719 s, which is 99.5 per cent of one core, and it writes `out.sam` at 464.8 bytes per pair,
about 313 KB/s at this rate. There is nothing there for a slower filesystem to slow down. The
exposure is confined to the post-alignment sorts and merges, 5.74 h, in the last reservation.
No mid-sized filesystem benchmark was run, because this retires the question.

# The threshold, fixed before the probe returns

Recorded here on 2026-12-20, before ENCSR191FOV's own rate exists, so that neither side can move
it afterwards.

| probe result, s per million pairs | ruling |
|---|---|
| comfortably under 1,400 | the three-reservation route is reasonable; run it |
| 1,400 to 1,500 | a pass with almost no room, and it must be reported as that, not as a pass |
| near 1,500 or above | the route is dead, and it is recorded as dead on a measured number |

What the probe settles and what it does not. It measures ENCSR191FOV's own reads, which is the
unknown that decides the route, and it removes the guess. It does **not** remove the within-run
variation of plus or minus 4.3 per cent measured on the live build, against a job-B margin of
4.8 per cent. A result of 1,380 is therefore a pass with almost no room, and will be reported in
those words.

# The control, and what its ratio may and may not carry

The probe aligns raw reads. The pipeline aligns reads that `cutadapt` has shortened. To find out
whether that difference matters, the identical probe procedure ran on ENCSR437AYW, the experiment
whose in-pipeline rate we had already measured on the live build. Job 30821472, COMPLETED
2026-12-20 08:46 EST (every timestamp in this section is EST, the cluster's own frame).

Seven clean batch intervals of 262,144 pairs each, in seconds: 362, 331, 346, 362, 346, 347, 346.
Mean 348.6 s, standard deviation 10.7 s. The first interval is excluded because it carries the
index preload, and the ninth batch holds one pair, the remainder of the 2,097,153 subsampled.

| control, ENCSR437AYW | s per million pairs |
|---|---|
| mean of 7 intervals | **1,329.7** |
| standard deviation | 41.0, which is 3.1 per cent |
| fastest interval | 1,262.7 |
| slowest interval | 1,380.9 |
| whole run including index load | 1,350.4, an upper bound |

## The assumption the conversion rests on, stated plainly

The in-pipeline rate for the same experiment is higher than the probe's. Converting a probe
reading into in-pipeline terms therefore needs a ratio, and that ratio is doing real work in the
ruling. It rests on an assumption that is **not** obviously safe:

> The trimmed-to-untrimmed slowdown is proportional, and roughly the same from one experiment to
> the next.

That holds only if the two libraries carry similar amounts of adapter, which is a property of
their insert-size distributions. Two libraries with different insert sizes will not be biased by
the same factor. We have a reason to believe the **direction** of the correction, because
`cutadapt` shortens reads and shorter reads multi-map more and draw more Smith-Waterman rescue.
We have no measurement that its **magnitude** transfers to ENCSR191FOV.

What this means for a result near a line: if the converted number lands close to 1,400 or close
to 1,500, the ratio's own uncertainty is part of the answer, and the honest report is that the
probe did not settle the route. The threshold above is not moved to accommodate it. The
conversion is reported with its spread, never as a point.

# The ruling: the route is dead, on a measured number

> **Before quoting 1,752 s per million: this number belongs to ENCSR191FOV and to no other
> experiment.** It is not a figure for 36 bp accessibility experiments in general. The whole
> lesson of this measurement is that a per-library property, adapter readthrough caused by
> fragments shorter than twice the read length, moves this rate by a factor of seven. The same
> probe on ENCSR437AYW, also 36 bp accessibility, returns 1,360. Any other experiment must be
> measured, not inferred from this one.

All times EST. The reading below is against the threshold table above, which was committed
before any probe number existed.

**The threshold's provenance, stated so it can be checked rather than taken on trust.** The
table of rulings was written and committed on 2026-12-20 in commit 94aed193, before
ENCSR191FOV's own rate existed anywhere. The result landed at 1,752.1, which is **17 per cent
past** the 1,500 line that commit fixed. No correction available to us brings it back: the
method control's own 8.4 per cent miss pushes the number to 1,913, further past the line, and
the within-run spread reaches down only to 1,644, still above it. The threshold was not moved
after the fact, and the git history shows it was not.

## What was measured

Four probes ran on the same 2,097,153 pairs per experiment, drawn by stride across every run,
with the pipeline's flags `bwa sampe -a 750 -n 10 -P` in the pipeline's own container. The
trimmed pair additionally ran the pipeline's own `cutadapt` first, with each experiment's own
adapters as `fastq_dnase.py` resolves them and the pipeline's parameters.

| probe | job | mean of clean intervals | s per million pairs | sd | range |
|---|---|---|---|---|---|
| ENCSR191FOV, untrimmed | 30825156 | 64.3 s | 245.2 | coarse, 15 s tick | 45 to 75 s |
| ENCSR191FOV, **trimmed** | 30826242 | 459.3 s | **1,752.1** | 137.9, 7.9 per cent | 1,644 to 1,988 |
| ENCSR437AYW, untrimmed | 30821472 | 348.6 s | 1,329.7 | 41.0, 3.1 per cent | 1,263 to 1,381 |
| ENCSR437AYW, **trimmed** | 30826243 | 356.6 s | **1,360.2** | 20.2, 1.5 per cent | 1,335 to 1,381 |

The trimmed figures are also recoverable as a total rather than a mean of intervals, which
carries far less noise: ENCSR191FOV ran 3,215 s for its last seven batches, 1,835,008 pairs,
which is 1,751.8 s per million, and ENCSR437AYW ran 2,496 s for 1,835,008 pairs, 1,360.2. The
two routes agree to within 0.02 per cent, so the interval spread is the honest error bar and
not an artefact of the sampler.

## Reading it against the threshold

**1,752 s per million. The route is dead, and it is recorded as dead on a measured number.**

That is 17 per cent above the dead line, not near it, so the method's own residual does not
reach the ruling. The alignment alone projects to **188.5 hours** over 387,382,517 pairs,
against a **168 hour** ceiling for one reservation. A kill mid-call loses the whole call, so
the three-job split has nothing left to split: the one call that must finish in a single
reservation does not fit in one.

## The method control, and its 8.4 per cent miss

ENCSR437AYW trimmed returns 1,360.2 s per million against the **1,485.4** the real pipeline
produced for that same experiment. The probe reads **8.4 per cent low**. The method is
therefore close but not exact, and it is not validated outright. Correcting ENCSR191FOV by
that factor moves it to 1,913 s per million and 205.9 hours, further from the threshold, not
nearer. The ruling holds either way.

## The trimming effect, and a correction to what I reported earlier

| | reads carrying adapter | trimmed p25 | untrimmed | trimmed | change |
|---|---|---|---|---|---|
| ENCSR437AYW | 744, **0.0 per cent** | 36 bp | 1,329.7 | 1,360.2 | +2.3 per cent |
| ENCSR191FOV | 721,825, **34.4 per cent** | 30 bp | 245.2 | 1,752.1 | **+615 per cent** |

Trimming is worth nothing on one library and a factor of seven on the other, which is why no
ratio measured on the first could be carried to the second.

This corrects an earlier claim of mine. I attributed the 11.7 per cent gap between the
untrimmed control (1,329.7) and the live build (1,485.4) to trimming. Trimming accounts for
only 2.3 points of it, because that library carries no adapter. The remaining 8.4 per cent is
an unexplained probe-to-pipeline residual, from the node, the subsample or the concatenation,
and naming it as a trimming bias was wrong.

## The mechanism, measured

| | inferred insert size | maximum insert | median fragment |
|---|---|---|---|
| ENCSR437AYW | 129.4 plus or minus 51.3 | 488 bp | 130 bp |
| ENCSR191FOV | 57.8 plus or minus 20.7 | 205 bp | 53 bp |

ENCSR191FOV's fragments are shorter than twice its 36 bp read length, so its mates overlap and
read into adapter. `cutadapt` then shortens a third of its reads, and shorter 36 bp reads
multi-map far more, which is the work `bwa sampe` does.

## What this does NOT mean

A reader coming to this later should not take the untrimmed 245 as evidence that the seven-day
concern was overblown. It was not. The arithmetic that produced it stands unchanged, every
input to it was measured, and the concern turned out to be **understated** for this experiment:
at 1,752 the alignment does not fit in one reservation, where at the live build's 1,485.4 it
fitted with about eight hours to spare. ENCSR191FOV is the slowest 36 bp library we have
measured, not a reprieve.

## This is not a verdict on resumption

The resumption change stands on its own and nothing here touches it. It is diagnosed, written,
and proved on disk with cache hits in a real metadata file; it sits behind `--resume-root`,
which is off by default, so no live build is affected. It simply cannot rescue a call that does
not fit in one reservation, because a kill mid-call loses the whole call. A later reader should
not take this result as evidence that resumption failed or was the wrong thing to build.

# The free test: does adapter readthrough predict the rate? No.

**This test refuted the hypothesis that prompted it, and the hypothesis was mine.** Having found
that readthrough explains why ENCSR191FOV is slow, I proposed it as a predictor we could read
from metadata before committing a reservation. Before that could become a rule anybody trusts,
it was tested on every build whose rate we have, and it is false. Job 30827660 pulled the first 100,000 pairs of each
experiment's largest run, trimmed each with its own adapters, and recorded the adapter share.
No alignment and no reservation. The eleven builds' BAMs and Cromwell logs are gone from both
clusters, so their insert sizes could not be read after the fact; readthrough is the route that
still works, and it is what insert size causes.

| experiment | read length | reads with adapter | trimmed p25 | measured s per million |
|---|---|---|---|---|
| ENCSR903SKE | 76 | 40.0 per cent | 62 bp | 79.5 |
| ENCSR090SMP | 76 | 50.0 per cent | 54 bp | 145.3 |
| ENCSR306BHE | 76 | 73.5 per cent | 45 bp | 404.7 |
| ENCSR000FFJ | 36 | 5.2 per cent | 36 bp | 361.1 |
| ENCSR859CZM | 36 | 5.2 per cent | 36 bp | 433.3 |
| ENCSR620WAR | 36 | 0.2 per cent | 36 bp | 444.5 |
| ENCSR964MZQ | 36 | 6.5 per cent | 36 bp | 495.3 |
| ENCSR070CMW | 36 | 0.0 per cent | 36 bp | 954.5 |
| ENCSR490JVQ | 36 | 0.0 per cent | 36 bp | 1,020.7 |
| ENCSR978QUT | 36 | 0.0 per cent | 36 bp | 1,137.4 |
| ENCSR437AYW | 36 | 0.0 per cent | 36 bp | 1,485.4 |
| ENCSR244ZEJ | 36 | 0.1 per cent | 36 bp | 1,582.4 |
| ENCSR191FOV | 36 | 28.9 per cent | 32 bp | 1,752.1 |

**The rule is false as a predictor, and the table says so plainly.** The three experiments with
the **highest** readthrough, 40 to 73.5 per cent, are the three **fastest**, 79.5 to 404.7. They
are also the three 76 bp experiments. Among the eight 36 bp experiments readthrough is flat at
0.0 to 6.5 per cent while the rate spans 361.1 to 1,582.4, a factor of 4.4 that readthrough does
not touch at all.

What the table does support, stated no more strongly than it earns:
1. **Read length is a strong predictor.** Every 76 bp experiment is faster than every 36 bp one.
2. **Readthrough is a penalty on top of that baseline, not the baseline.** ENCSR191FOV is the
   only 36 bp library with substantial readthrough and it is the slowest 36 bp library measured.
3. **Something else drives the 4.4-fold spread among the 36 bp experiments, and we have not
   identified it.** Insert size is part of the story, not the story. Do not use readthrough to
   decide whether to commit a reservation.

**The open question, left open rather than left silent.** Among the eight 36 bp experiments,
adapter readthrough is flat, read length is identical, and the rate still spans 361.1 to
1,582.4. Nothing we have measured accounts for that factor of 4.4. Candidates we have not
tested include library complexity and duplication rate, the share of reads falling in repeats,
and base quality, each of which changes how many candidate placements `bwa sampe` must score.
Until one of them is measured, the only honest planning rule is the one below.

**The one usable predictor we now have.** Read length separates the thirteen rows cleanly and
without exception: every 76 bp experiment is faster than every 36 bp experiment, 79.5 to 404.7
against 361.1 to 1,752.1. That is readable from the catalog before anything is staged. It
bounds the regime; it does not give a rate, because within the 36 bp regime the spread is still
4.4-fold and unexplained.
