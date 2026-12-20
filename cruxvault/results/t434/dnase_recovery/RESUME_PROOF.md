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
