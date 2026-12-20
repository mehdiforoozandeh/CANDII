---
title: overnight watch, shift 2, 2026-12-20, against the PI's three rulings (D202)
updated: 2026-12-20 07:30 EST
predecessor: OVERNIGHT_WATCH.md (shift 1, commit 31f3cf0c)
---

# Verdict in one line

Nothing was released, nothing was launched, nothing was resubmitted. The run-type check returned
`VERDICT=FAIL`, so the held build of ENCSR269SIA stays held. The rate measurement did not arrive,
so ruling B still holds on both conditions.

# Job one: the run-type check FAILED. Build 30817573 was NOT released.

Check job 30817744 ran from 06:34:13 and finished at 06:44:56, elapsed 00:10:43, state FAILED
with exit code 1:0. The non-zero exit is the check script signalling its own FAIL verdict, not a
crash: it wrote a complete, well-formed file first. Read from
`nibi:/scratch/mforooz/t434_fetch/RUNTYPE_CHECK.txt`, with the three long `@PG` provenance lines
elided:

```
date_utc=2026-12-20T11:34:22Z
job=30817744
samtools=samtools 1.20
rep1.bytes=24669477141
rep1.records_total=454180589
rep1.records_paired=382472984
rep1=FAIL: the BAM holds paired records, so the single-end prediction is FALSE
rep2.bytes=21610229480
rep2.records_total=442757274
rep2.records_paired=442757274
rep2=FAIL: the BAM holds paired records, so the single-end prediction is FALSE
VERDICT=FAIL
```

The release was authorized on `VERDICT=PASS` and on nothing else. The file says `VERDICT=FAIL`,
so `scontrol release 30817573` was not run and must not be run. Job 30817573_[396%1] remains
PENDING, reason JobHeldUser.

What the check actually found, stated plainly, because it changes the arm rather than only
delaying it:

- Replicate 1: 454,180,589 records, of which 382,472,984 carry the paired flag. That is 84.2% of
  records paired, so replicate 1 is **not** single-end. The mix means the released BAM holds both
  paired and unpaired records.
- Replicate 2: 442,757,274 records, all 442,757,274 paired. 100% paired.
- The `@PG` line confirms the upstream aligner command was `bwa sampe`, the paired-end entry
  point, with `-a 750 -n 10 -P`.

So the single-end treatment recorded as a prediction in `arm.json` is false for both replicates.
The build cannot simply be released later; the arm's run type has to be corrected first. That
correction is a change to the experiment's recipe and is **not** within this watch's authority.

# Job two: the rate still cannot be measured.

The paired-end alignment step of ENCSR437AYW (job 30813320_56) is still inside `sampe`. Read from
`/project/def-maxwl/mforooz/ONION/logs/build_30813320_56.out`:

- `make_sam_from_sai_and_fastq_pair.sampe` status=Started at **2026-12-20 05:49:04**, cromwell job
  id 3551801, then status=WaitingForReturnCode. No later line.
- At 06:49:48 EST the step had run 3,644 s, that is 1 h 00 min 44 s.

The mate-1 count is 144,075,431 pairs, taken as given and not re-derived. The rate is
`elapsed_seconds / 144.075431`. With no end time, the only arithmetic available is a lower bound:

    3,644 / 144.075431 = 25.3 seconds per million pairs, so far

A lower bound of 25.3 decides nothing, because the eleven measured rates run from 361.1 to
1,582.4. The step needs at least 52,026 s at the fastest rate ever seen, which lands at 20:15 EST
on 2026-12-20. **The measurement cannot exist before the PI wakes.** Shift 1 projected this and
the projection held.

The job itself is healthy: RUNNING, elapsed 02:09:46 of its 7-day wall, exit code 0:0, no retry
line in the log.

# Ruling B: HOLD. ENCSR191FOV was not launched.

Condition one fails, and this was re-checked on disk at 06:49 EST, not carried over from shift 1:

| check | result |
|---|---|
| workflow metadata files under `/scratch/mforooz/onion/work/*/base/metadata.json` | 70 |
| occurrences of `"hit": true` across all of them | **0** |
| `/scratch/mforooz/onion/resume` | does not exist |

A separate agent is working on resumption. Its probe jobs are visible: `t434_resume_test` 30818461
COMPLETED 00:08:21, and 30819235 and 30819239 PENDING. None of them has put a cache hit into a
metadata file, which is the evidence the PI named. Condition one therefore still fails.

Condition two is unmeasured, per the section above.

The ruling authorizes a launch only when BOTH conditions hold. One fails outright and the other
is unknown, so ENCSR191FOV stays held. No judgement call was needed.

# Ruling A: it fired on nothing. No job was resubmitted.

Read once from `sacct -S 2026-12-19` at 06:49:48 EST, not polled in a loop.

| job | experiment or role | state | decision |
|---|---|---|---|
| 30813320_56 | ENCSR437AYW build | RUNNING 02:09:46 | alive, inside sampe, leave it |
| 30817556_113 | ENCSR921NMD build | RUNNING 00:34:22 | alive, leave it |
| 30817572_132 | ENCSR275ICP build | RUNNING 00:15:35 | alive, leave it |
| 30817573_[396%1] | ENCSR269SIA build | PENDING, JobHeldUser | stays held, verdict FAIL |
| 30817744 | run-type check | FAILED, exit 1:0, 00:10:43 | **not** a node fault, not resubmitted |

Job 30817744's FAILED state was examined before any decision, as the ruling requires. Its exit
code is 1:0, a non-zero exit from our own check script, which is explicitly outside the node-fault
category and must not be resubmitted. It also already produced its full output, so a resubmission
would only repeat a completed answer.

The `epi4d_*` array jobs in the same accounting window (30818850, 30818865, 30819242, 30819276,
30819288, 30819415) belong to a different programme and are not under this watch. Their
cancellations read `CANCELLED by 3105363`, a user-initiated cancel, not a node fault. Nothing was
done to them.

# Budget: not checked, because nothing was submitted

No submission was made or attempted, so the projection was not re-run and the figure stands where
shift 1 left it at 6,785.2 of 28,000. The limit was not touched.

# Second state read, 07:24 EST. One job left the queue; it was NOT resubmitted.

A second read of `squeue` and `sacct` at 07:24:54 EST found ENCSR275ICP's build 30817572_132 gone
from the queue. Its accounting record was read in full before any decision:

```
30817572_132|onion_build|CANCELLED by 3105363|exit 0:0|00:21:09|
  start 2026-12-20T06:34:13|end 2026-12-20T06:55:22|node c697|reason Dependency
30817572_132.batch|CANCELLED|exit 0:15
```

Its log ends `JOB 30817572 ON c697 CANCELLED AT 2026-12-20T06:55:22 DUE to SIGNAL Terminated`.

Uid 3105363 is our own account, `mforooz`, confirmed with `id -u` on the cluster. So this was a
deliberate `scancel` by a concurrent worker on the same account, not a node fault, not an
out-of-memory kill, and not a wall-clock kill. The PI's failure ruling covers node faults only,
so **no resubmission was made**. The cancel also looks intentional and already handled: the log
shows the build had `6 row check(s) open, e.g. no HARVEST.tsv`, and at 07:07:44 the same account
submitted job 30819658 `t434_dnase_restage`, 4 CPUs, 8000M, 4 h, running at 07:24. Resubmitting
30817572_132 would have duplicated that restage.

Other jobs at 07:24:54 EST, read once:

| job | state | note |
|---|---|---|
| 30813320_56 | RUNNING 2:44:52 on c143 | ENCSR437AYW, still inside sampe |
| 30817556_113 | RUNNING 1:09:28 on c397 | ENCSR921NMD build, healthy |
| 30817573_[39 | PENDING, JobHeldUser | still held, correctly |
| 30813322_[56 | PENDING, Dependency | signal step, waits on the build |
| 30819658 | RUNNING 17:10 on c476 | another worker's restage, not ours to touch |

The `epi4d_*` arrays belong to a different programme and were left alone.

The SSH tunnel was up for every read. No command returned exit 69.

# What I could not establish

1. **The rate.** The sampe step needs about 14 more hours at the best rate ever seen. Nothing
   available to this watch shortens it.
2. **What the correct run type for ENCSR269SIA is in the recipe's own terms.** The check proves
   the single-end prediction is false and proves `bwa sampe` was the upstream aligner. It does not
   say how the arm should be rewritten, and rewriting it was not authorized.
3. **Whether the resumption agent is close.** Its probe jobs exist and one completed, but no
   report from it has appeared in this folder and no cache hit is on disk.
