---
title: overnight watch, 2026-12-20, against the PI's three rulings (D202)
updated: 2026-12-20 06:35 EST
---

# Verdict in one line

Nothing was launched and nothing was resubmitted. ENCSR191FOV stays held. Both of ruling B's
conditions are unmet, and no job died, so ruling A never fired.

# Ruling B, condition (1): resumption is NOT proved. This is settled, not pending.

Every Cromwell call-caching record on disk is a miss. Counted across all 70 workflow metadata
files under `nibi:/scratch/mforooz/onion/work/*/base/metadata.json`:

| field | value |
|---|---|
| `"effectiveCallCachingMode": "ReadAndWriteCache"` | 1,545 occurrences |
| `"hit": false` | 1,545 occurrences |
| `"hit": true` | **0 occurrences** |

So caching is configured on in every run and has never once hit. Commit `9c368ccf`
(`ONION_RESUME_ROOT`, off by default) is a configuration change only. `ONION_RESUME_ROOT` appears
in `tools/onion_data/fastq_dnase.py:50,965` and `slurm/onion_data/build_row.sh:52,56`, and no run
directory on Nibi uses it: `/scratch/mforooz/onion/resume` does not exist. No report from the
agent building that change has appeared in this folder. Condition (1) fails on the evidence the
PI named, which is a hit visible in a workflow metadata file.

# Ruling B, condition (2): the rate CANNOT be measured tonight

The validation build ENCSR437AYW (job 30813320_56, third attempt) is healthy and still inside the
slow step. Read from `/project/def-maxwl/mforooz/ONION/logs/build_30813320_56.out`:

- `align_fastq_with_bwa.aln` finished at 05:48:47.
- `make_sam_from_sai_and_fastq_pair.sampe` started at **05:49:04** and had not finished at 06:34.
- So sampe has run about 45 min against a step that needs 14 h at best. See the projection below.

Its mate-1 read count, read from the catalog `files.tsv` and not from any note, is
**144,075,431** pairs over three released 36 bp mate-1 files (ENCFF409DZC 64,820,075 +
ENCFF423XZE 68,910,257 + ENCFF318BSP 10,345,099). The six FASTQs are concatenated into one pair
before alignment, so sampe runs once over the whole 144,075,431 pairs.

Projected finish of that one step, at the observed range of in-pipeline rates:

| rate assumed | sampe seconds | finish, from 05:49 EST |
|---|---|---|
| 361.1 s per million (fastest ever seen) | 52,026 | 2026-12-20 20:15 |
| 532.6 s per million (median of the eleven) | 76,735 | 2026-12-21 03:08 |
| 1,582.4 s per million (slowest ever seen) | 227,985 | 2026-12-22 21:08 |

**Even the fastest case lands after the PI wakes.** Condition (2) could not have been satisfied
overnight under any rate. Holding is therefore forced, and no judgement was required.

# The eleven in-pipeline rates, measured from disk tonight

The 361 to 1,582 bracket in the PI's instruction reproduces exactly. Each sampe duration came
from the `start` and `end` fields of the sampe call in each build's `metadata.json`, and each
read count came from the catalog, summed over mate-1 FASTQ rows per biological replicate. Only
the 36 bp builds are listed, because ENCSR191FOV is 36 bp.

| experiment | replicate pairs | sampe seconds | seconds per million pairs |
|---|---|---|---|
| ENCSR000FFJ | 300,974,980 | 108,681 | 361.1 |
| ENCSR859CZM | 334,319,341 | 144,870 | 433.3 |
| ENCSR620WAR | 176,050,485 | 77,570 | 440.6 |
| ENCSR964MZQ | 283,514,079 | 130,220 | 459.3 |
| ENCSR620WAR | 12,997,556 | 6,461 | 497.1 |
| ENCSR964MZQ | 273,793,269 | 145,821 | 532.6 |
| ENCSR070CMW | 185,661,452 | 177,212 | 954.5 |
| ENCSR490JVQ | 136,986,177 | 139,363 | 1,017.3 |
| ENCSR490JVQ | 15,787,929 | 16,579 | 1,050.1 |
| ENCSR978QUT | 137,696,808 | 156,615 | 1,137.4 |
| ENCSR244ZEJ | 182,572,065 | 288,901 | 1,582.4 |

The two-replicate rows were matched to replicates by sorting both lists, so ENCSR964MZQ's two
rates could be swapped. That does not move either outside 459 to 533, so nothing here depends on
it. The 76 bp builds (ENCSR090SMP, ENCSR306BHE, ENCSR903SKE) were excluded.

## What the measurement will decide, stated before it arrives

ENCSR191FOV is **387,382,517** pairs in ONE biological replicate, read from the catalog tonight
over five archived 36 bp mate-1 files (ENCFF963BRG, ENCFF031MXQ, ENCFF268POH, ENCFF508KXW,
ENCFF058NNU). One replicate means the alignment cannot be split across replicates. Two break-even
rates follow by division:

- **Condition (2) passes below 1,003.7 s per million pairs**, that is 388,800 / 387.382517.
- **The 7-day ceiling breaks at 1,561.3 s per million pairs**, that is 604,800 / 387.382517. The
  slowest build ever seen, at 1,582.4, exceeds that with the alignment step alone.

Against the eleven rates above, 7 pass condition (2) and 4 fail it. So the measurement genuinely
decides the question, and a guess would have been wrong about one time in three.

# Ruling A: it never fired. No job died.

Read once from `sacct` and `squeue` at 06:31 EST, not polled in a loop.

| experiment | job | state | note |
|---|---|---|---|
| ENCSR437AYW (validation) | 30813320_56 | RUNNING, 1:51:58 of 7-00:00:00 | inside sampe since 05:49. Not killed. |
| ENCSR437AYW signal | 30813322_56 | PENDING (Dependency) | waits on the build |
| ENCSR921NMD | 30817555_113 | COMPLETED, exit 0:0, 00:01:10 | stage step |
| ENCSR921NMD | 30817556_113 | RUNNING, 15:28 | in adapter trimming, healthy |
| ENCSR275ICP | 30817570 | COMPLETED, exit 0:0, 00:15:27 | fetch step |
| ENCSR275ICP | 30817572_132 | PENDING (Dependency) | waits on the fetch |
| ENCSR269SIA | 30817571 | staging finished 06:33:40 | 68.177 GB in 1,090 s, 62.6 MB/s, wrote `arm.json` and `ALIGN_DONE` |
| ENCSR269SIA | 30817573_396 | PENDING (JobHeldUser) | held on purpose, awaiting the run-type verdict |
| run-type check | 30817744 | PENDING (Dependency) | fires on 30817571; `RUNTYPE_CHECK.txt` not yet written |

No NODE_FAIL, no non-zero exit code, no log ending mid-step. Every exit code read was `0:0`. So
ruling A had nothing to act on, and no resubmission was made or considered.

# What I could not establish

1. **The rate itself.** It needs 14 more hours at the best historical rate. Nothing can shorten it.
2. **Whether ENCSR269SIA's replicate 1 is truly single-end.** Job 30817744 writes the verdict and
   had not run at 06:34. Do not release 30817573 without `VERDICT=PASS`.
3. **Which way the ENCSR964MZQ pair of rates maps to its two replicates.** Immaterial, as above.

# Budget, checked and not spent

`python -m tools.t434.budget project` returned **6,785.2 of the 28,000 limit**. No submission was
made, so nothing was added and no limit was touched. Note that `budget gate` charges a running job
its full cap and so reads far higher; `project` is the spend figure. State which one you mean when
quoting either.
