---
title: accessibility recovery -- live state for whoever picks this up
updated: 2026-12-20
---

# THREE CORRECTIONS, 2026-12-20. Read these before you read anything else on this page.

Three claims that drove the plan were wrong. Each is corrected below and again at the passage
that carries it. The rest of this page still has the old wording in places, so trust these three
over anything further down that disagrees.

**1. The merge rate is PER REPLICATE, not per experiment.** The 1,238 s per million pairs was
measured on ENCSR437AYW, and ENCSR437AYW has exactly ONE biological replicate: its six FASTQs are
all bio_rep 1 and its three mate-1 files sum to 144,075,431 pairs, which is the figure the
measurement used. So that number could never have told the two readings apart. The pipeline
settles it: `dnase.wdl` scatters `dnase_replicate.wdl` per replicate, and
`merge_mark_and_filter_bams` runs inside that scatter. The reading comes from the pipeline
definition, not from the number. **Consequence: the earlier statement that two experiments each
needed over 130 hours of merging was wrong.** ENCSR921NMD has two replicates, so its critical path
is the larger one at 83.6 h, and three of the four builds go from impossible to routine. Only
ENCSR191FOV, which has a single replicate of 387,382,517 pairs, still needs 5.55 days of merging
however it is scheduled.

**2. The 28-day partition was NEVER available to us.** The earlier session read `MaxTime` from
`sinfo`, which shows neither a partition's state nor the submit filter. Tested rather than read:
Fir refuses any job over 7 days for `def-maxwl`, and every `*_b6` partition on Fir is
`State=DOWN`; Nibi has nothing above 7 days. Reading a capability from a listing instead of
testing it is the same error as reading a number from a comment.

**3. "Replicate 2 only" was true of the corpus store, NOT of the portal.** The portal holds both
biological replicates of BOTH fetch experiments, released, on GRCh38, from the matching pipeline
generation. That claim was one of the reasons given for rejecting the corpus-store shortcut. The
reason was wrong. The rejection still stands on its other grounds: the store holds binned 25 bp
counts and no alignment, so it can never produce the arms, and its provenance anchors are gone.

Decisions D197 to D201 in `.longrun/DECISIONS.md` carry these in full.

---

# Where this stands

Read `RECOVERY.md` first for the findings, then this page for what is running and what is next.
`JOBS.tsv` is the job ledger. Every number below was read from code, a table or the scheduler.

## The diagnosis, in one paragraph

The training loop reads the ONION measurement tables, not the corpus store: `train.py` takes
`--tables`, builds `OnionDataset` from it, and records and re-checks the tables' sha256. It
applies NO arm filter, so every row of an experiment is visible and the published count of 267
training tracks comes out right. But 18 accessibility training experiments had exactly ONE row
each, and in every case that row was the single-end ablation arm, with no base view. The count
was complete; the content was not. Two independent agents disagreed about this and both counted
correctly; the disagreement was count against content.

## The five experiments with no base view anywhere

Four training (ENCSR191FOV, ENCSR269SIA, ENCSR275ICP, ENCSR921NMD) and one validation
(ENCSR437AYW). An independent sweep inferred the same five from different files by a different
route, which is the strongest confirmation available. Their base rows in the build list are 280,
396, 132, 113 and 56; only their single-end rows were ever built.

## What landed

The table rebuild completed in 50 min using 6.6 of 16 CPU-h and wrote
`fir:/scratch/mforooz/t434_rebuild/tables/eic_v1_4`: 2,780 rows against the parent's 2,740,
zero verification failures. Accessibility training base views went 16 -> 30 of 34; validation
went 1 -> 2 of 3. The remainder is exactly the five above.

## What is running

| what | where | id | note |
|---|---|---|---|
| validation build, chained stage/build/signal | nibi | 30813318, 30813320, 30813322 | 7-day limit. OVER-PROVISIONED at 150 GB on both stages; its reservation is NOT a measurement of need. Do not kill it. |
| merge-step probe | nibi | 30812254 | NOT LANDED at 36 min, 3-hour limit. Alignment of its 2 M pairs took 110 s; everything since is the merge step, so the rate is already above 910 s per million pairs. It prints the exact rate and the projection when it ends. |

As of 04:53 local on 2026-12-20 the ENCSR437AYW build was in adapter trimming, about 13 min in.
Its stage step already fetched and md5-verified its 6 read files, so that download is spent.

## The arms decide which file we may fetch

`align_views.py` builds BOTH counterfactual arms by RE-RUNNING our own filter step on the
**unfiltered** alignment with one setting changed (`nodedup`: dedup off; `mapq0`: threshold 0),
and it makes the **base** view the same way with nothing changed. So all three views come from
the unfiltered alignment. Consequences:

- Fetch the UNFILTERED alignment as the source of record. The filtered file cannot produce the
  arms, because the arms need reads it has removed. (I said twice, in opposite directions, that
  the duplicate flag made the filtered file sufficient. It does not: the code re-filters from
  scratch rather than reading the flag.)
- Fetch the filtered file too, but as a CHECK: our regenerated filtered file can be compared
  against the portal's. That is the principal investigator's reproduce-the-published-track test
  applied at the alignment level.
- Nothing downstream consumes `duplication_metrics`; it is a product, not an input.
- The separate copy of binned counts for 46 of 47 accessibility experiments on the university
  cluster was binned from FILTERED alignments. It cannot produce the arms. Do not reach for it.

## Portal position, read from the metadata interface, nothing downloaded

All five have released or archived alignments on the current genome build, and the aligner and
its version match ours exactly (0.7.12). The five split by PIPELINE GENERATION, which is the line
that matters:

- Three (ENCSR437AYW, ENCSR269SIA, ENCSR275ICP) were produced in 2020 by the generation matching
  ours. Reusable.
- Two (ENCSR191FOV, ENCSR921NMD) were produced in 2017/2018 by the previous generation, with
  different adapter trimming. Adapter trimming changes which bases align, so reusing these would
  make two tracks a different kind of object wearing the same label. Align these ourselves.

Those same two are ARCHIVED and SUPERSEDED on the portal (by ENCSR277KRY and ENCSR000EOT). They
are NOT lost: both still hold their raw reads and their alignments. **Track identity follows the
accession the challenge used, never the superseding one**; fetch from the original record and
keep the superseding accession as context only. If the original's files ever differ from what the
challenge used, stop and report -- that is a finding about the dataset.

## Three checks, DONE on 2026-12-20. The five stay five

**1. ENCSR275ICP in the principal investigator's store: REJECTED, align it instead.** The store
at `nibi:/scratch/maxwl/epi_imputation/s07/data/CANDI_STORE/merged` holds ENCSR275ICP under
biosample `H9_nonrep`, and that folder holds exactly three files, `counts.h5`, `peaks.h5` and
`pval.h5`. Its whole recorded provenance for the track is the manifest entry: assay, depth
263,293,552, read length 36, run type paired-ended, file accession ENCFF291ZMA, biosample
ENCBS113LZP, lab, platform, assembly, and three p-value transform settings. The manifest records
NO filter settings, no pipeline name and no pipeline version, so our filter settings cannot be
compared with its own. **CORRECTED 2026-12-20, see correction 3 at the top of this page: the "one released file,
biological replicate 2 only" clause below is true of the STORE and false of the PORTAL. The
portal holds both replicates of this experiment, released, on GRCh38, from pipeline 3.0.0-alpha.2
(ENCFF352ZON and ENCFF574XOG unfiltered, ENCFF206ALY and ENCFF291ZMA filtered). The store's own
manifest cites ENCFF291ZMA, which is indeed replicate 2's FILTERED file, and that is where the
claim came from. The rejection of the store stands on its other two grounds, which are untouched.**
Its three provenance anchors are all gone from disk: `source_root`
(`/project/6014832/mforooz/DATA_CANDI_MERGED`) and both files in `metadata_csvs`. **Provenance
cannot be recovered, so by the standing rule we align rather than trust.** Two further
disqualifications hold independently: the store carries binned 25 bp counts and never an
alignment, so it cannot produce the two arms; and it is one released file, which D187 records
from Fir as biological replicate 2 only, where our pipeline pools replicates. The portal
metadata interface returns HTTP 403 to this machine, so the replicate claim rests on the Fir
record alone and was not confirmed a second way.

**2. ENCSR921NMD's reads: CONFIRMED live on Nibi, no fetch needed.** They sit at
`nibi:/scratch/mforooz/onion/fastq/ENCSR921NMD/`, 8 files, 17 GB. Every file size matches
`files.json` exactly, and the 8 accessions match build-list row 113 one for one
(ENCFF216UWS, ENCFF366SRX, ENCFF554QLE, ENCFF568LMO, ENCFF601JYM, ENCFF696KMQ, ENCFF802RTN,
ENCFF819UEM). They are paired-ended, 36 bp, two biological replicates, 376,425,740 pairs in all.
They were staged on 2026-11-27 with the note "no released FASTQ; archived FASTQs used", which
agrees with the archived-and-superseded portal state. Fir holds no copy: its
`/scratch/mforooz/onion/fastq/` holds only ENCSR000JGO, which is the unrelated folder the earlier
sweep saw.

**3. ENCSR437AYW's reads: ALREADY ON DISK, and no restore is needed or wanted.** The validation
build's own stage step (job 30813318_56) fetched them from the portal at 04:35 to 04:37 local on
2026-12-20, 6 files and 6.926 GB in 121 s, and md5-verified every one. Sizes on disk match
`files.json` exactly, the 6 accessions match build-list row 56 one for one, and the total is
144,075,431 pairs, which is the 288.2 M reads the build script quotes. The archive tar
`/nearline/6014832/mforooz/scratch_archive_2026-11-17/onion-fastq__002.tar` is now fully on disk
(blocks 421,965,896 against size 216,046,510,080) and `lfs hsm_state` reports
`exists archived` with no lost and no dirty flag, so a restore WOULD work now. I did not run it:
the reads it would deliver are already present and md5-verified, and extracting a 216 GB tar
spends file count we do not have. The patient-read lesson in RECOVERY.md stands for the next tar.

## Shapes, corrected

Memory is billed as cores at ~4 GB each, so a 150 GB request charges like ~38 cores whatever it
uses. Only the billion-read experiment (ENCSR269SIA) has a demonstrated memory problem and needs
that shape; the others failed on TIME and take the ordinary 62.5 GB / 16-core shape.

**Only the validation experiment needs a signal pass. This is the downward correction, and it
weighs as much as the upward one below.** It is READ, not assumed. The source is the
`expected_measurements` column of `/project/def-maxwl/mforooz/ONION/eic/build_list.tsv`, one row
per experiment. Row 56 (ENCSR437AYW, the validation experiment) asks for
`signal+pr1_signal+pr2_signal`. Rows 280, 396, 132 and 113 (the four training experiments) ask
for `counts+pr1+pr2` only. So the signal pass is a cost of ENCSR437AYW alone, and that one is
already running. Do not budget a signal pass for a training row without re-reading that column.

**The merge step is the whole wall time, it scales, and it was DISCOVERED rather than predicted.
Read this before you size any job here.** Four attempts in this experiment family have now died
on wall-time limits chosen from the build script's own projection, and RECOVERY.md measures that
projection wrong by SEVENFOLD for short-read accessibility libraries. The next person will reach
for the same projection. Do not. Size from the measured merge rate instead.

**CORRECTED 2026-12-20, see correction 1 at the top of this page. The paragraph below scales the
measured rate by an experiment's TOTAL pairs. That is wrong: the rate is per replicate, because
ENCSR437AYW has only one replicate and the pipeline merges inside a per-replicate scatter. Its
"over 130 h" for ENCSR921NMD and "over 148 h" for ENCSR191FOV are both superseded. The real
figures, from the ENCODE catalog's own read counts: ENCSR921NMD has two replicates of
243,059,461 and 133,366,279 pairs, so its critical path is 83.6 h; ENCSR191FOV has ONE replicate
of 387,382,517 pairs, not the 426 M scaled from gigabytes, so it needs 133.2 h. The conclusion
that ENCSR191FOV does not fit 7 days survives. The conclusion for ENCSR921NMD does not.**

The measurement: the merge step of ENCSR437AYW, at 144,075,431 pairs, ran over 50 hours twice
without finishing, which puts the rate above 1,250 s per million pairs. Scaled, ENCSR921NMD
(376.4 M pairs) needs over 130 h and ENCSR191FOV (about 426 M pairs, scaled from 20.247 GB at the
0.0475 GB per million pairs these libraries measure) needs over 148 h. Both exceed 5 days of
merge step alone, so neither fits Nibi's 7-day partition with any margin. Probe 30812254 will
give the exact rate; at 38 min it was still inside the merge step for 2 M pairs, which is already
a lower bound above 1,020 s per million pairs and rising.

**WITHDRAWN 2026-12-20, see correction 2 at the top of this page. There is no 28-day partition
available to `def-maxwl` on either cluster, so the first half of this ruling cannot be executed.
The `/scratch` half stands and is unaffected.**

**RULING 2026-12-20, FIRST HALF WITHDRAWN: both self-aligned experiments go to Fir's 28-day
partition, and every output stages to `/scratch`.** Sizing to survive beats sizing to hope: a job that dies on day seven costs
the whole seven days plus the queue wait. The project filesystem is near its file-count limit and
fails as a quota error while terabytes stay free, so nothing large is written there.

## Position, corrected 2026-12-20

Reserved is the worst case these clusters hold against the allocation; estimated actual is what
the work should use. Completed accessibility builds measured 7:23 to 47:19 of wall time.

| experiment | route | reserved CPU-h | estimated actual CPU-h |
|---|---|---|---|
| ENCSR437AYW (val) | aligning here, RUNNING, committed | 12,792 | ~2,700 |
| ENCSR275ICP | fetch the alignment | 408 | ~65 |
| ENCSR269SIA | fetch the alignment | 936 | ~230 |
| ENCSR921NMD | align here, reads on disk, Fir 10-day limit | 3,840 | ~2,320 |
| ENCSR191FOV | align here, fetch reads first, Fir 10-day limit | 3,864 | ~2,640 |
| **still to approve (the four)** | | **9,048** | **~5,255** |

This is ABOVE the 6,300 reserved and under 3,000 estimated that this page carried before. The
rise is the merge-step scaling above, not a change of route. It is partly offset by the signal
pass dropping off the four training experiments and by ENCSR921NMD needing no fetch.

## Constraints in force

- Everything is HELD pending the principal investigator: nothing new is fetched, staged or
  submitted. The one exception is the ENCSR437AYW build already running, whose own stage step
  fetched that experiment's reads on 2026-12-20. Nothing else was fetched.
- BOTH project filesystems are near their FILE COUNT limit, which fails as a quota error while
  terabytes stay free: Fir at 4,983,000 of 5,000,000 files, and the group's project filesystem on
  Nibi at 4,553 of 4,657 GB and 453k of 500k files. Stage every build to `/scratch`.
- Never reuse a job name already in `JOBS.tsv`. That ledger is read by `tools/t434/budget.py`, so
  it takes job rows only and nothing else.
- The superset check compares against the CURRENT PRODUCTION HEAD, not the branch point, so that
  intended removals cancel on both sides. The rule is: zero removed, zero changed, N added.
- The table chain still owed, as one run: covariate fill, recount, the patch version, the control
  filter, the evaluation set.
- The principal investigator's notes mirror is not at the path our instructions record.

## MEASURED: the merge step is 49.6 h, and the experiment IS buildable

Probe job 30812254 (nibi), completed 2026-12-20. The merge step took 2,477 s for 2 M pairs,
single-threaded, so 1,238 s per million. For all 144,075,431 pairs that is **49.6 h, about 2.07
days, inside a 7-day limit** with three and a half days to spare. Single-threaded, so only about
50 CPU-h. This supersedes the "partial read" note in the running-jobs table above.

This settles the history of this experiment. The first attempt took the script's 7.5-hour
projection, got a 1-day limit, and could never have finished a 50-hour step. The second had 7
days and its merge step had run at least 50.785 h when the node failed at 52.382 h: it was not
failing, it was hours from done and was killed by an unrelated hardware fault. **If the running
build dies again, resubmit; do not resize.**

The short-read explanation is now measured rather than guessed. The step's own inference reports
a median fragment of 123 bp against 36 bp reads, so the mates nearly meet, and the pairing rescue
does far more work than the read count alone predicts. That is why the script's projection is
wrong by sevenfold for these libraries.

## What this implies for the metric

Accessibility carries a quarter of the board score on ONE validation experiment today, with a
seed standard deviation five times the next largest group. That is why board noise is 0.0209
rather than 0.0027, and why the hyperparameter search came back a tie at 1.073 noise units
against a threshold of 2. Completing the accessibility validation set takes that group from one
experiment to three, so the data fix is also the most direct available attack on the noise that
has been blurring our own comparisons.

**The recipe itself is unchanged by anything found here**: three-seed arithmetic mean, the
run-type tag cap, the mean-matched blend with the neighbour-cell ridge at model share 0.25, and
no shrinkage.

---

# 2026-12-20, execution session: two facts checked on the clusters change the route

Both were read from the clusters today, after the approval. Neither was known when the plan was
written. Neither is a reason to stop; both change what the work costs.

## FACT 1: Fir has NO DNase alignment stack. The 28-day route needs it built first.

**The stack was built and verified later the same day (D200). The 28-day route itself turned
out not to exist for us (correction 2 at the top of this page). This section is kept because
its inventory of what Fir lacked is the record of what had to be built, and because the
file-count constraint it states still governs where anything new goes on Fir.**

The approval sends ENCSR921NMD and ENCSR191FOV to Fir's 28-day partition. Fir does have one:
`cpubase_bycore_b6`, 28 days, BY CORE, so a 16-core job is billed 16 cores and not a whole node.
That part holds. What does NOT hold is the assumption that the pipeline could run there. Read on
Fir on 2026-12-20, every path by `ls`:

| what the DNase route needs | Nibi | Fir |
|---|---|---|
| kit | `/project/def-maxwl/mforooz/onion_kit/T434C23b`, 158 MB | ABSENT |
| build list | `/project/def-maxwl/mforooz/ONION/eic/build_list.tsv` | ABSENT (`ONION/eic/` holds only `published/`) |
| ENCODE file catalog | `ONION/catalog/encode/files.tsv`, 81 MB | not checked, assume absent |
| pipeline image + release tarball | `ONION/pipelines/dnase/`, 1.19 GB sif | ABSENT (`ONION/pipelines/` does not exist) |
| unpacked references | `/scratch/mforooz/onion/pipelines/dnase/refs`, 8.0 GB | ABSENT |
| Caper venv (`build_row.sh` sources `$EIC/caper_venv`) | `/project/def-maxwl/mforooz/EIC_REPRO/003_pipeline/caper_venv`, 560 MB | ABSENT (`EIC_REPRO/` does not exist on Fir at all) |
| Cromwell and womtool jars | `~/.caper/{cromwell,womtool}_jar`, 253 MB + 176 MB | ABSENT (`~/.caper` does not exist) |
| the reads | ENCSR921NMD: 8 files, 17 GB, verified | ABSENT (`/scratch/mforooz/onion/fastq/` holds only ENCSR000JGO) |

So every accessibility alignment this project has ever run, ran on Nibi. Standing the stack up on
Fir is a real task, not a flag. Most of it can be REBUILT from the internet on a Fir login node
rather than moved between clusters, which is the cheap route: `fastq_dnase.py setup` pulls the
image, the release tarball and the ENCODE4 reference set ENCSR083JOX itself, and the two jars are
public downloads. Only the reads need Globus, and even those can be re-fetched from the portal.
`build_row.sh` hardcodes the Caper venv path, so Fir needs its own venv at a path the script can
find. Fir's `/project` is at 4,983,000 of 5,000,000 FILES, so nothing large or file-heavy goes
there; `/scratch` on Fir is at 704k of 1,000k files and 7.6 of 19 TB, which is room.

## FACT 2: the portal has BOTH replicates of BOTH fetch experiments, released, on GRCh38

Read from `nibi:/project/def-maxwl/mforooz/ONION/catalog/encode/files.tsv`, which is the ENCODE
file catalog this project already keeps. Filtering to BAMs of the two experiments:

| experiment | bio rep | unfiltered alignment | filtered alignment | pipeline | status |
|---|---|---|---|---|---|
| ENCSR275ICP | 1 | ENCFF352ZON, 13.95 GB | ENCFF206ALY, 8.01 GB | DNase-seq pipeline 3.0.0-alpha.2 | released |
| ENCSR275ICP | 2 | ENCFF574XOG, 20.09 GB | ENCFF291ZMA, 8.86 GB | DNase-seq pipeline 3.0.0-alpha.2 | released |
| ENCSR269SIA | 1 | ENCFF910NWW, 24.67 GB | ENCFF989WNS, 13.95 GB | DNase-seq pipeline 3.0.0-alpha.2 | released |
| ENCSR269SIA | 2 | ENCFF381UWT, 21.61 GB | ENCFF671CNQ, 7.95 GB | DNase-seq pipeline 3.0.0-alpha.2 | released |

**This corrects D193 point (1) on one count.** D193 recorded ENCSR275ICP as "one released file,
biological replicate 2 only". That is true of the PI's corpus store, whose manifest cites
ENCFF291ZMA, which is indeed replicate 2's FILTERED alignment. It is NOT true of the portal: both
replicates have released GRCh38 unfiltered and filtered alignments. The rest of D193 point (1)
stands untouched -- the store is still unusable, because it holds binned 25 bp counts and no
alignment, and its provenance anchors are gone. The fetch route was never in doubt; what changes
is that it can produce `br1`, `br2` and `pooled`, which rows 132 and 396 all ask for.

**Pipeline version, stated plainly because it is a comparability claim.** These files were made
by `DNase-seq pipeline 3.0.0-alpha.2`. We run `v3.0.0`. Same major release and the same pipeline
generation, which is the test D180 applied, but it is an alpha tag and not our exact tag. The
reproduce-the-published-track check (our regenerated filtered BAM against the portal's) is the
measurement that settles whether that difference matters, and it is already part of the route.

Download volume for the fetch route, to Nibi `/scratch`: 119.1 GB in 8 files.

## How the fetch route plugs in, read from the code

`fastq_dnase.py:756` skips the align step when the run directory holds `ALIGN_DONE`.
`align_views.py:1512-1520` then requires `ALIGN_DONE` and `arm.json`, and builds its sources as
`{"kind": "bam", "path": <rundir>/rep<k>.filtered.bam, "unfiltered": <rundir>/rep<k>.unfiltered.bam}`.
`align_views.py:744` re-runs our own filter on the unfiltered BAM for the base view, and 805-820
do the same for each counterfactual arm. So staging means writing, into
`/scratch/mforooz/onion/work/<experiment>/base/`: `rep<k>.unfiltered.bam`, `rep<k>.filtered.bam`,
`arm.json` and `ALIGN_DONE`. Then `build_row.sh` runs unchanged: its align step skips, its views
step does the work. No workflow code changes, which is what D180 asked for.

---

# WHERE THIS STANDS AT THE END OF 2026-12-20. Read this before you do anything.

**No build was submitted this session. Two separate things stop it, and only one of them is about science.**

## STOP 1: the submission is blocked locally. This is the live blocker.

The ENCSR921NMD submission was fully prepared and dry-run clean. The real `sbatch` was refused by
this session's permission system (the Claude Code auto mode classifier) as a destructive action.
Under the standing instruction the refusal was not retried, split, or routed through another
tool. Nothing is wrong with the command, the kit or the cluster. The PI has to allow build
submission before any of this moves. See D201.

The exact command, verified by dry run, ready to run as-is from a Nibi login node:

```
cd /project/def-maxwl/mforooz/onion_kit/T434C23b && \
ONION_TIME=7-00:00:00 ONION_MEM=150000M bash slurm/onion_data/build_row.sh submit \
  /project/def-maxwl/mforooz/onion_kit/T434C23b \
  /project/def-maxwl/mforooz/ONION/eic/build_list.tsv 2 50 2 113
```

Its dry run printed: `row 113 ENCSR921NMD pooled base: 8 measurement(s) to build`, a stage array
and a build array at 7 days and 150000M, and NO signal pass, which confirms the
`expected_measurements` reading. Ignore the line it also prints, "752.9 M reads, projected 18.0 h
LONG, limit 3-00:00:00": that is the build script's own projection and it is the sevenfold-wrong
one. `ONION_TIME` overrides it.

## STOP 2: the 28-day partition does not exist for us. This kills the approved routing.

Measured twice, independently (D197). Fir refuses any job over 7 days for `def-maxwl`, with the
message "This job exceeds the maximum walltime of 7.0 days on fir", and every `*_b6` partition on
Fir is `State=DOWN`. Nibi has no partition above 7 days at all. **Seven days is the hard ceiling
on both clusters.** The 28-day figure in the earlier ruling was the partition's `MaxTime` read
from `sinfo`, which shows neither the partition state nor the submit filter. Other accounts run
34-day jobs on Fir, so the privilege exists and we do not hold it.

## The four builds, restated against what is actually possible

Read counts below are the ENCODE catalog's own `read_count` column, per file, summed over mate 1.
They are measurements, not the GB scaling D193 used.

| experiment | row | replicates | pairs | route | fits 7 days? |
|---|---|---|---|---|---|
| ENCSR921NMD | 113 | 2 (243,059,461 + 133,366,279) | 376,425,740 | align here | YES. Critical path is the larger replicate's merge, 83.6 h; 129.2 h even if Cromwell serialises both. READY TO SUBMIT, blocked only by STOP 1. |
| ENCSR275ICP | 132 | 2 | - | fetch published alignments | YES, short. Needs a staging step that does not exist yet. |
| ENCSR269SIA | 396 | 2 | - | fetch published alignments | YES, short. Needs the same staging step. |
| ENCSR191FOV | 280 | **1** (387,382,517) | 387,382,517 | align here | **NO.** One replicate, so the merge is 133.2 h or 5.55 days however it is scheduled, leaving about 30 h for trimming, alignment, duplicate marking, filtering and views inside 168 h. This is the "sizing to hope" the ruling forbids. It needs a decision. |

**Why the replicate count decides this (D198).** The 1,238 s per million pairs was measured on
ENCSR437AYW, and ENCSR437AYW has exactly ONE biological replicate: its six FASTQs are all
bio_rep 1 and its three mate-1 files sum to 144,075,431 pairs, the figure D194 used. So that
measurement cannot tell per-experiment scaling from per-replicate scaling. The pipeline settles
it: `dnase.wdl` scatters `dnase_replicate.wdl` per replicate and `merge_mark_and_filter_bams`
runs inside that scatter. The rate is per replicate.

## Shape change for ENCSR921NMD: give it 150 GB (D199)

This REVERSES the line in RECOVERY.md saying only the billion-read experiment needs that shape.
That line was written when ENCSR269SIA was going to be aligned here. It is on the fetch route now
and never reaches duplicate marking. Duplicate marking runs per replicate, ENCSR921NMD's larger
replicate is 486.1 M reads, and the recorded Picard failure happened after reading 308 M records
at the release default `-Xmx12G`. 486 M is well above the 308 M that already failed. `ONION_MEM=150000M`
buys `-Xmx58G`. It is billed like about 38 cores, 6,384 CPU-h reserved against 2,688.

## Budget

`python -m tools.t434.budget gate --add 6384` returned OPEN: committed 19,640.4 plus 6,384 is
26,024.4 of 28,000. Committed is well above the 6,763.6 of D196 because `gate` charges a pending
or running job at its cap, and the ENCSR437AYW build and signal jobs hold 6,384 each. Both release
when they finish. The two fetch builds reserve about 1,344 together, which still fits.
**ENCSR191FOV's roughly 3,864 does NOT fit on top of all that today.** It fits once ENCSR437AYW's
pair releases.

## The fetch staging step: designed, NOT written

The portal files were identified and the code contract was read. Nobody has written the staging
script yet. What it must do, for each of ENCSR275ICP and ENCSR269SIA:

Download, per biological replicate, the released GRCh38 `unfiltered alignments` and `alignments`
from pipeline `DNase-seq pipeline 3.0.0-alpha.2`, then write into
`/scratch/mforooz/onion/work/<experiment>/base/`: `rep<k>.unfiltered.bam`, `rep<k>.filtered.bam`,
`arm.json` and `ALIGN_DONE`. Then `build_row.sh` runs unchanged: `fastq_dnase.py:756` skips the
align step because `ALIGN_DONE` exists, and the views step does the real work.

The accessions, from the ENCODE catalog, all released, all GRCh38, 119.1 GB in all:

| experiment | rep | unfiltered | filtered |
|---|---|---|---|
| ENCSR275ICP | 1 | ENCFF352ZON, 13.95 GB | ENCFF206ALY, 8.01 GB |
| ENCSR275ICP | 2 | ENCFF574XOG, 20.09 GB | ENCFF291ZMA, 8.86 GB |
| ENCSR269SIA | 1 | ENCFF910NWW, 24.67 GB | ENCFF989WNS, 13.95 GB |
| ENCSR269SIA | 2 | ENCFF381UWT, 21.61 GB | ENCFF671CNQ, 7.95 GB |

`arm.json` must carry at least the keys `align_views.py:1514-1535` reads: `reps` (a list of
`{rep, bio_rep, read_length}`), `paired_end_per_rep` (all true here), `run_type`, `read_length`,
`platforms`, `pipeline`, `pipeline_version`, `image_digest`, `mapq_threshold`, and
`mixed_run_types` for `run_notes`. Copy the shape from any completed run dir under
`nibi:/scratch/mforooz/onion/work/ENCSR*/base/arm.json`. One open question nobody has answered:
line 1521 sets `pipeline_ta` to `rep<k>.tagAlign.gz`, which the fetch route does not produce.
Find out whether anything actually reads it before you assume it can be omitted.

## Fir's stack is built and verified, and currently has no purpose (D200)

Everything the DNase route needs now exists on Fir and each piece was checked two ways: the kit at
`/scratch/mforooz/onion_kit/T434FIR1` with a `/project` symlink, both Caper jars md5-matching
Nibi, a caper 2.3.2 and python 3.11.5 venv at `/scratch/mforooz/onion/caper_venv` symlinked to the
path `build_row.sh` hardcodes, the build list and the 81 MB ENCODE catalog sha256-matching Nibi,
the pipeline image pulled by its pinned digest with `bwa 0.7.12-r1039` inside, and the 8 unpacked
references matching Nibi byte for byte. Fir compute nodes reach the ENCODE portal at over 500 MB/s,
measured. It cost 16.25 CPU-h.

**Record it as READY AND IDLE, not as spent.** It is a standing capability: Fir can now align
DNase experiments, which it could not do this morning. It becomes useful the moment long-run
privilege is granted, and it is useful anyway whenever Nibi is busy, down, or short of quota.
Nothing about it needs redoing.

## The next three things, in order

1. The PI allows build submission. Then run the ENCSR921NMD command above, verbatim.
2. Decide ENCSR191FOV (see "What I need from you" in the session report). The options are: ask
   Alliance support for long-run privilege on `def-maxwl` for Fir; run it at 7 days and accept a
   real chance of losing 7 days and about 2,700 CPU-h; or drop it from this round, which costs the
   training pool one accessibility experiment and leaves the other three recoveries intact.
3. Write the fetch staging step and submit rows 132 and 396.

Nothing in any of this touches the recipe. It stays the three-seed arithmetic mean, the run-type
tag cap, the mean-matched blend with the neighbour-cell ridge at model share 0.25, and no shrinkage.

---

# 2026-12-20 11:10 UTC: THREE OF THE FOUR ARE AWAY. The PI allowed submission.

STOP 1 is cleared. ENCSR191FOV is held, and other agents are checking four faster routes for it.

| experiment | row | stage/fetch job | build job | cluster | partition | shape |
|---|---|---|---|---|---|---|
| ENCSR921NMD | 113 | 30817555 | 30817556 | nibi | cpubase_bycore_b5 | 16 CPU, 150000M, 7-00:00:00 |
| ENCSR275ICP | 132 | 30817570 | 30817572 | nibi | cpubase_bycore_b5 | 16 CPU, default mem, 1-00:00:00 |
| ENCSR269SIA | 396 | 30817571 | 30817573 | nibi | cpubase_bycore_b5 | 16 CPU, default mem, 3-00:00:00 |

Every build is `afterok` on its own stage or fetch job, so nothing waits on a person. The 150000M
on row 113 is D199: duplicate marking runs per replicate and its larger replicate is 486.1 M
reads, above the 308 M that already thrashed Picard at the default heap. Rows 132 and 396 do no
alignment and no duplicate marking, so they take the ordinary shape. No signal pass was submitted
for any of the three, which `expected_measurements` confirms.

## Estimate for the last of the three

ENCSR921NMD is the long pole. Its merge critical path is the larger replicate, 243,059,461 pairs
at the measured 1,238 s per million, so 83.6 h. If Cromwell serialises the two replicate merges
instead of scattering them it is 129.2 h. Add about 4 h of trimming and alignment and an
unmeasured duplicate-marking, filter and views tail. **Earliest honest finish 2026-12-25, and
2026-12-27 is the figure to plan against.** Rows 132 and 396 should land on 2026-12-21, since
their fetches are 47.4 and 63.5 GiB at the ~57 MB/s this cluster measures against the portal.

## TWO THINGS TO CHECK BEFORE THESE MEASUREMENTS ARE TRUSTED

**1. ENCSR269SIA's run type is a PREDICTION, not a measurement.** Its biological replicate 1
genuinely mixes run types: two single-ended FASTQs (79,732,049 and 6,216,006 reads) and one
paired-ended pair (225,100,553 pairs). Replicate 2 is wholly paired-ended. The kit's own rule
(`fastq_uniform.MIXED_RUN_TYPE_NOTE`, applied at `fastq_uniform.py:331-341`) says ENCODE4 aligned
such a replicate single-end from mate 1 and then turns the WHOLE unit single-end. The staging kit
refuses this case by default and applied the rule only because it was asked explicitly, with
`--mixed-run-types single-end`. **That rule describes what OUR pipeline does to FASTQs. Here we
took ENCODE's finished BAM, so the rule is a prediction about that BAM.** Confirm it once the
file is on disk:

```
samtools view -c -f 1 /scratch/mforooz/onion/work/ENCSR269SIA/base/rep1.unfiltered.bam
```

A non-zero count means the BAM holds paired records and `arm.json` is wrong for that replicate.
`arm.json` carries the claim flagged in its own `mixed_run_types` field, so it is not silent.

**2. The reproduce-the-published-track check was NOT run with these builds.** `--check-refilter`
was deliberately left off. Our pipeline is v3.0.0 and the fetched files are 3.0.0-alpha.2, so a
mismatch is plausible, and a mismatch inside the build would kill a build that had already spent
its download. The portal's filtered BAMs are staged beside the unfiltered ones, so the check can
be run afterwards at no extra download. **It is owed, and it is the PI's test, so do not record
these two experiments as finished until it has run.**

## The budget is nearly closed

`gate` reports committed 27,632.4 of 28,000, leaving 367.6. That is because a pending or running
job is charged its full cap, and the ENCSR437AYW build and signal jobs hold 6,384 each while the
signal pass actually measures under an hour. **Any resubmission today will be refused by the
gate.** It loosens by about 12,768 as soon as the ENCSR437AYW pair finishes. ENCSR191FOV's
roughly 3,864 cannot be added until then, which costs nothing while it is held anyway.

## 2026-12-20 11:18 UTC: the ENCSR269SIA build is HELD until its run type is measured

The chain as first submitted would have let the views build consume `rep1.unfiltered.bam` before
anyone checked the single-end prediction. That was wrong, and it is fixed:

- `scontrol hold 30817573` -- the ENCSR269SIA views build is `JobHeldUser` and will not start.
- Job **30817744** (`t434_dnase_runtype396`) runs `afterok:30817571`, so it fires the moment the
  fetch lands, with no polling and no person in between. It counts records with flag 0x1 set in
  both replicates' unfiltered BAMs and writes
  `/scratch/mforooz/t434_fetch/RUNTYPE_CHECK.txt` with a `VERDICT=` line.

**Release 30817573 only on `VERDICT=PASS`.** A non-zero paired count means the BAM holds paired
records, the prediction in `arm.json` is false, and the experiment stops and goes to the PI at
once. A track built on a mistaken run-type claim is worse than a missing one, because it looks
finished. ENCSR275ICP (row 132) has no such ambiguity and is not held.

## The budget figure is RESERVATIONS, not spend. Do not read it as a wall.

`gate` reported committed 27,632.4 of 28,000 and so only 367.6 free. That number is reservations.
`gate` charges every pending or running job its full `cpu_h_cap`, and the ENCSR437AYW build and
signal jobs hold 6,384 each while the signal pass actually measures under an hour. **The figure
will loosen by about 12,768 CPU-h the moment that pair finishes**, which is the difference
between a reservation and a spend. This reservation-against-spend confusion has distorted every
estimate on this work, so state which one you mean whenever you quote a number here. ENCSR191FOV's
roughly 3,864 does not fit today and will fit easily afterwards.

## CORRECTION: `--check-refilter` is NOT the reproduce-the-published-track test

Read from `align_views.py:761-779`. I called `--check-refilter` the PI's test in an earlier note
on this page and in a report. That was wrong, and the mistake would have let a weaker check stand
in for the one the PI asked for.

What `--check-refilter` actually does: it re-runs OUR filter on the unfiltered BAM with the base
settings a second time, counts the tagAlign lines, and compares them with the base view's own
line count. It writes `REFILTER_CHECK.json` with `lines_refilter`, `lines_base` and `equal`, and
it dies when they differ. It never reads `src["path"]`, the portal's filtered BAM, except as a
precondition that the path exists. So it is an INTERNAL consistency check that our arm filter
command is the pipeline's filter command. It is worth running and it proves nothing about ENCODE.

**The PI's reproduce-the-published-track test is not implemented anywhere.** Comparing our
regenerated filtered BAM against the portal's published filtered BAM is a comparison nobody has
written. It is owed for ENCSR275ICP and ENCSR269SIA, it is the reason the portal's filtered files
were fetched at all (D180), and it matters here specifically because our pipeline is v3.0.0 while
the fetched files are 3.0.0-alpha.2.

Writing it needs one thing the normal build throws away: `align_views._filtered_bam` deletes its
intermediate filtered BAM (`shutil.rmtree(fdir)`), so the comparison has to regenerate it rather
than pick it up. The staged inputs are both on disk and nothing needs refetching. Plan the
comparison as record counts, counts after dropping flag 0x400, and a read-name set comparison on
one chromosome, and record the result as evidence for the requirement rather than as a check that
passed.

## 2026-12-20 11:34 UTC: THE RUN-TYPE CHECK FAILED. ENCSR269SIA IS STOPPED.

Job 30817744 measured both unfiltered BAMs with `samtools view -c -f 1`. The prediction in
`arm.json` is **false, and false in two different ways**. Full output:
`nibi:/scratch/mforooz/t434_fetch/RUNTYPE_CHECK.txt`.

| replicate | total records | records with flag 0x1 (paired) | what that means |
|---|---|---|---|
| rep1 | 454,180,589 | 382,472,984 | **MIXED inside one BAM**: 191,236,492 pairs plus 71,707,605 unpaired records |
| rep2 | 442,757,274 | 442,757,274 | **100% paired-ended** |

So ENCODE did not do what the kit's rule predicted. Replicate 1 was not collapsed to single-end:
ENCODE aligned its paired runs as pairs with `bwa sampe` and its single-end runs as singles, and
merged both into ONE BAM. Replicate 2, which has no single-end runs at all, is wholly paired and
was never going to be single-end. The rule's second clause, that one mixed replicate turns the
WHOLE unit single-end, is the more clearly wrong of the two: it would have mislabelled a
442-million-record fully paired BAM as single-ended.

The header confirms the route rather than inferring it. Both replicates carry
`@PG ID:bwa PN:bwa VN:0.7.12-r1039 CL:bwa sampe -a 750 -n 10 -P ...`, which is paired-end
alignment, from a Cromwell run under `caper_out_09302020`.

**Why this matters and why the build was held.** `arm.json`'s `paired_end_per_rep` feeds
`align_views.py:1515-1527`, which sets each source's `paired_end` and `run_type`. Those change
the filter command, the tagAlign rule (one line per read against two per pair) and the covariates
written into every `provenance.json`. The build would have finished and produced measurements
that looked complete and were wrong. Job 30817573 was `scontrol hold`-ed before the fetch landed,
so it never started and nothing downstream consumed the file. The 63.5 GiB download is intact and
nothing needs refetching.

**This is the one case where the kit's own rule does not transfer to the fetch route, and it is
now measured rather than argued.** The rule (`fastq_uniform.MIXED_RUN_TYPE_NOTE`) describes what
OUR pipeline does to raw reads. It says nothing about what ENCODE did, and here ENCODE did
something else. Any future fetch of a published alignment must MEASURE the run type from the BAM.
The staging kit's default is already to refuse a mixed replicate, which was the right default.

**What ENCSR269SIA needs before it can build.** A representation of a replicate that is mixed
INSIDE one BAM. The run dir currently declares one run type per replicate, and `align_views`
carries one `paired_end` boolean per source. Whether the pipeline can express "both" for a single
replicate, or whether that replicate must be split into its paired and unpaired parts, is a
question for the PI, because it decides what the track IS, not merely how it is built. The
experiment is stopped at that question.

## ENCSR275ICP: measuring it too, in parallel

Its build (30817572_132) was already RUNNING when the ENCSR269SIA result landed, so cancelling it
would have thrown away work on the safer case: the catalog shows both its replicates purely
paired-ended with no mixing, so no rule was applied and the declaration came straight from the
metadata. Job **30819446** (`t434_dnase_runtype132`) measures its two BAMs the same way,
alongside the build. **If it reports anything other than 100% paired on both replicates, cancel
30817572 and discard its measurements.** The result lands in
`nibi:/scratch/mforooz/t434_fetch/RUNTYPE_CHECK.ENCSR275ICP.txt`.

## 2026-12-20 12:05 UTC: the claim HOLDS, and it is bigger than it was put

**Verified in the pipeline definition, not argued.** `concatenate_trim_and_align_fastqs.wdl`
takes one `Replicate`, calls the paired workflow `if (defined(replicate.pe_fastqs))` and the
single-end workflow `if (defined(replicate.se_fastqs))`, and returns
`Array[File] name_sorted_bams = select_all([pe.name_sorted_bam, se.name_sorted_bam])`.
`merge_mark_and_filter_bams.wdl` takes that array and merges it into ONE `unfiltered_bam`. So one
replicate holding both kinds of run produces one BAM holding both kinds of record. **That is
exactly the file we measured.**

**It holds more strongly than stated: our own DNase kit already does this today.**
`fastq_dnase.py:418-420` sets BOTH `rep["pe_fastqs"]` and `rep["se_fastqs"]` on the same
replicate, with no collapse. `fastq_dnase.py:742` marks a replicate `paired_end` when it has ANY
paired run. `fastq_dnase.arm_record` (`:754-755`) already records `se_fastqs` and `pe_pairs`
per replicate beside `paired_end`, so the mixture is in the record.

**So the bug was mine, and it was reaching for the wrong kit's rule.**
`fastq_uniform.MIXED_RUN_TYPE_NOTE` is the CHIP/ATAC kit's rule and it says so in its own text
("as ENCODE4's chip-seq-alignment-step v2 did"). ENCSR269SIA is a DNase experiment. The DNase kit
never had that rule and never needed it. This is a representation gap in the staging code alone.
It does NOT go to the PI, and ENCSR269SIA is not a question about what the track is.

The correct record for ENCSR269SIA, by `fastq_dnase.arm_record`'s own derivation:
rep1 `paired_end=True, pe_pairs=1, se_fastqs=2`; rep2 `paired_end=True, pe_pairs=2, se_fastqs=0`;
`paired_end_per_rep=[True, True]`; `run_type="paired-ended"`. That agrees with the measurement.

## A SECOND bug the rewrite found: ENCSR275ICP was building on wrong metadata

The first version of the staging kit guessed `mapq_threshold = 0`. Both `fastq_dnase.MAPQ_THRESH`
and `align_views.BASE_MAPQ["dnase"]` are **10**, read from the code. `align_views.py:1536` takes
the value from `arm.json` when it is present, so the running build was using 0. It also wrote
`read_length` as a dict where `fastq_dnase` writes an int, and omitted `assay`, `assay_class`,
`eic_track`, `dedup`, `arm_knob` and `crop_length` entirely.

**Job 30817572 was cancelled for this reason**, 20 minutes in. A build that records
`mapq_threshold = 0` for a DNase track would have looked finished and been wrong, which is the
same failure class as the run-type one and was caught the same way: by comparing against the
code rather than against my own earlier assumption.

## What the staging kit does now

Rewritten to mirror `fastq_dnase.arm_record` key for key, so `align_views` cannot tell a fetched
replicate from a built one. The `--mixed-run-types` flag is GONE, because it encoded the wrong
kit's rule. In its place: **the kit counts every fetched BAM with `samtools view -c` and
`-c -f 1` BEFORE it writes anything, records the counts in `arm.json` under each replicate's
`measured` key, and refuses to write if the BAM contradicts the catalog.** Prediction is no
longer in the path. Job **30819658** (`t434_dnase_restage`) reruns both experiments with
`--force`; every BAM is already on disk and md5-verified, so it downloads nothing and only
counts and rewrites.

## BUDGET STOP: the two fetch builds cannot be resubmitted

`gate --add 800` refuses: committed 27,578.8 plus 800 is 28,378.8 against the 28,000 limit.
Raising the limit is a PI decision. Both fetch builds are therefore held at the gate, not by
anything technical:

- ENCSR275ICP (row 132): cancelled, needs resubmission after the restage.
- ENCSR269SIA (row 396): job 30817573 still `JobHeldUser`, ready to release after the restage.

The gate loosens by about 12,768 when the ENCSR437AYW build and signal pair finishes, because a
pending job is charged its full cap. Nothing needs refetching: 111 GiB sits on `/scratch` intact.

---

# 2026-12-20 22:00 UTC: the adrenal gland row is filled by substitution, and WHY the two builds were set to self-build

## Row 280 (ENCSR191FOV): fetching, and the ruling named the wrong file

Job **30853815** (`t434_dnase_fetch280`) stages the replacement's published alignment.

**The ruling (D238) named ENCFF303KPU, which is the FILTERED file, and the filtered file alone
cannot fill this row.** Rows 280 and 56 both ask for `nodedup` and `mapq0`, and
`align_views.py:805-806` SKIPS an arm when the source has no unfiltered BAM, printing "needs the
unfiltered BAM". Taking only ENCFF303KPU would have produced base and the three depth arms and
silently dropped two of the six expected measurements. This is D180's rule and D187 restates it.

The fix needed no new ruling: **ENCSR277KRY also publishes a released 3.0.0-alpha.2 GRCh38
unfiltered alignment, ENCFF379FSZ, 12,086,609,259 bytes, md5 68af1d5dc5114294257ebf9ad2e47192.**
So the fetch takes ENCFF379FSZ as the source of record and ENCFF303KPU as the published-track
check, which is the same shape as the other two fetches. ENCFF303KPU's md5 in our catalog,
0e9836cdf335ca392621e1b4f74515da, matches the figure in the ruling exactly, which confirms the
catalog and the portal agree.

ENCSR277KRY has ONE biological replicate, 4 FASTQs in 2 pairs, paired-ended 76 bp, 125,623,365
pairs before filtering against the 90,248,589 the ruling quotes after it.

**The substitution is recorded in the row's own `arm.json`, not only in the decision log.** The
staging kit gained `--substitute-experiment`, and it REFUSES unless both
`--substitution-reason` and `--substitution-difference` are given, so a substitution can never be
silent. `arm.json` carries `source_kind: published_alignment_substituted` and a `substitution`
block naming the challenge's accession, the accession used, the donor and biosample match as the
justification, the different library and read length as the known difference, and a plain
statement that this row deliberately breaks the follow-the-challenge-accession rule.

**One gap, flagged rather than fixed.** `align_views.run_notes()` copies only a fixed set of
`arm.json` keys into each `provenance.json`, and `substitution` is not one of them. So the
substitution is visible in `arm.json` beside the measurements but does NOT propagate into every
measurement's own provenance. Carrying it through needs one line in `run_notes`, in a file two
builds are currently running from, so it was not added unilaterally.

## WHY ENCSR437AYW AND ENCSR921NMD WERE SET TO SELF-BUILD. It was not an oversight.

Read from our own selection code, which is where the reason had to be.

**The build list NEVER consults the portal for reusable alignments on a DNase row.**
`build_list.py:74-78` is a STATIC map from assay class to pipeline:
`"accessibility_dnase": "dnase-seq-pipeline v3.0.0"`. Every accessibility row is set to
self-build by construction, before any experiment is examined. The only published-BAM route in
the kit is `NATIVE_PIPELINE = "native-redacted-bam"`, and `is_native_bam()` gates it on
`output_type == "redacted unfiltered alignments"`, which is a specific ChIP case under PI ruling
16. **No code path asks "does this experiment have a reusable published alignment?"** So the
answer to "why were these set to self-build" is that nothing ever chose it: the question was
never put.

Two further reasons kept ENCSR437AYW from being revisited once the fetch route existed:

1. It was ALREADY RUNNING when the fetch route was worked out, and this page recorded it as
   "Already running, leave alone".
2. D187 DID examine published files today, and it names **ENCFF552WGU**, which is exactly the
   file now proposed for ENCSR437AYW. It rejected the set for three reasons. Two of them are
   about the old store's BINNED COUNTS and do not apply to a BAM at all. The third, "each is
   built from ONE replicate ... where our pipeline pools replicates", is **vacuous for
   ENCSR437AYW, which has only one biological replicate**: all six of its FASTQs are bio_rep 1,
   measured today. There is nothing to pool. **And D187 never mentions ENCFF473ZMQ**, the
   released 3.0.0-alpha.2 GRCh38 UNFILTERED alignment of the same experiment, 13,581,058,603
   bytes. The unfiltered file was never considered, so the arms objection was never tested.

## Verdict on the two running builds

**ENCSR437AYW (row 56, 30813320_56, 12:11 elapsed): the published alignment CAN replace the
build, and no substitution argument is needed.**
- Same accession the challenge named. Released, not superseded.
- Both files exist at our own pipeline generation: ENCFF473ZMQ unfiltered (13.58 GB) and
  ENCFF552WGU filtered (8.40 GB), both released, GRCh38, 3.0.0-alpha.2.
- One biological replicate, so the pooling objection is vacuous.
- The signal pass is NOT a blocker: `build_signal` works from the half tagAligns, which are
  regenerated from the unfiltered BAM, so row 56's `signal+pr1_signal+pr2_signal` is reachable
  by the fetch route. This was the most plausible technical disqualification and it does not hold.
- WHAT WE LOSE: the alignment is ENCODE's at 3.0.0-alpha.2 rather than ours at v3.0.0, the same
  difference already accepted for ENCSR275ICP and ENCSR269SIA; and the pipeline-tagAlign
  line-count cross-check, which the fetch route always gives up. Nothing else.

**ENCSR921NMD (row 113, 30817556_113, 10:35 elapsed): the build is NOT clearly unnecessary, and
this one is a genuine substitution.**
- Its OWN accession has no reusable alignment. Every GRCh38 file it publishes is the ENCODE3
  generation, "DNase-HS pipeline paired-end - Version 2". That was a real recorded decision in
  D180, not an oversight.
- Only the superseding ENCSR000EOT carries 3.0.0-alpha.2 files, so taking them breaks the
  follow-the-challenge-accession rule, exactly as row 280 does.
- The replacement is materially different in shape: its replicate 2 unfiltered file is 2.35 GB
  against replicate 1's 26.74 GB, and D239 records mapped read lengths of 50 and 36. ENCSR921NMD
  itself is 243.1 M and 133.4 M pairs, both 36 bp. So this is not the same depth profile.
- Its build is 10.5 h into a job whose merge critical path is the larger replicate at 83.6 h.

**Recommendation: substitute for ENCSR437AYW, hold ENCSR921NMD.** No job was cancelled, held or
touched; that decision is the PI's.

## 2026-12-20 22:40 UTC: widened scope, the named-experiment fills (MANIFEST_GAPS.tsv)

Selection: split train or val, `fill_route = named`, released ENCODE4 alignments of the NAMED
experiment. Blind rows and successor-only rows are out of scope (coordinator). It gives 9 DNase
experiments plus C25M22:

| row | experiment | track | gap | reps | GiB (dry run) |
|---|---|---|---|---|---|
| 394 | ENCSR000ENI | C08M02 | replicate + derived | 2 | 43.8 |
| 389 | ENCSR620QNS | C19M02 | replicate + derived | 2 | 43.7 |
| 232 | ENCSR070CMW | C20M02 | derived | 1 | 25.6 |
| 337 | ENCSR731QLJ | C27M02 | derived | 1 | 42.9 |
| 387 | ENCSR859CZM | C33M02 | derived | 1 | 44.8 |
| 384 | ENCSR620WAR | C40M02 | replicate + derived | 2 | 34.1 |
| 391 | ENCSR000FEK | C41M02 | replicate + derived | 2 | 42.5 |
| 395 | ENCSR000EQB | C44M02 | replicate + derived | 2 | 48.2 |
| 216 | ENCSR978QUT | C45M02 | derived | 1 | 19.5 |
| 117 | ENCSR539TKY | C25M22 H3K4me3 | pooled omits rep 2 | 2 | 2.2 |

ENCSR269SIA (row 396) and ENCSR275ICP (row 132) are the other two replicate gaps; they are
already staged. Not fillable from the named experiment (successor only, out of scope):
C24M02 ENCSR921NMD, C47M02 ENCSR490JVQ (replicate gaps); C35M02 ENCSR244ZEJ, C49M02
ENCSR237WJY, and C24M02/C47M02 again (derived gaps).

Facts measured before staging:
- None of the ten has its own BAMs left in `work/` (keep_bam 0, 0 BAMs on disk). The arms
  cannot come from our own alignment. So each experiment is staged WHOLE from ENCODE's
  alignment into a SEPARATE tree, `/scratch/mforooz/onion/work_fetch/<exp>/base`; no existing
  run dir is touched. Whether the fetched tree's pooled base replaces the existing pooled base
  (from our FASTQ alignment) is an open question for the coordinator; views are not built yet.
- C25M22: ENCODE4 v1.6.1 aligned BOTH replicates single-end at 36 bp (rep1 FASTQs are 76 bp
  paired; rep2's mate-2 files are archived). Our build used rep1 only, 76 bp paired. Staging
  both replicates from ENCODE gives one consistent alignment, but rep1 then carries ENCODE's
  36 bp crop, against the audit's decision (b) to keep full-length reads. The ledger's own
  file accession for C25M22 is ENCFF790PIQ, which is replicate 2 alone.
- The tool gained a ChIP route (commit 41acc18f): MAPQ 30, the row's assay, run type and read
  length measured from the BAM.
Batch: one array, `slurm` script `/scratch/mforooz/t434_fetch/fill_named.sh`, 10 tasks, %5,
4 CPUs, 4 h, cap 160 CPU-h. It is submitted only after the row 56 cancellation opens the gate.

## 2026-12-20 23:30 UTC: submissions after the row 56 cancellation

- The coordinator cancelled 30813320_56 and 30813322. The cancelled build's run dir was renamed to
  `work/ENCSR437AYW/base.cancelled_30813320` (kept, not deleted). The fetched run dir moved into
  `work/ENCSR437AYW/base`.
- Gate `--add 1600`: committed 21441.6 + 1600 = 23041.6 of 28000, open. Submitted: row 56 views
  (stage 30855812, build 30855814 at 1 d, signal 30855817); row 132 views (stage 30855822, build
  30855824 at 2 d, because the script projects 17.7 h). Row 396 build 30817573 released.
- GATE INCIDENT, the fill array 30855856. The gate command crashed with a ValueError, because two
  JOBS.tsv rows I wrote had `-` in place of the time and the cap. My shell chain read the exit
  code of `tail`, not of the gate, so the submission went ahead UNGATED. I fixed the two rows
  (12:00:00, 24 CPU-h, the stage script's header) and re-ran the gate: committed 23025.6 + 160 =
  23185.6 of 28000, open. The submission would have passed. From now on the gate runs alone and
  its exit code is checked before any sbatch.
- Coordinator rulings: (1) the nine DNase experiments keep their pooled base from our alignment;
  the replicate and derived views come from the fetched files, and each fetched pooled filtered
  read count is compared with our pooled base. (2) C25M22 is taken whole from ENCODE (both
  replicates, single-end, 36 bp crop, a recorded known difference), staged into `work/`.
  (3) Fragment length: ENCODE's published value for the alignment the counts come from. Commit
  6adee00a: arm.json carries `published_qc` per replicate; extended_counts rule 0 `published`
  wins; align_views.chip_fraglen reads it first. C25M22: 210 (rep1), 260 (rep2), pooled 235.

## 2026-12-20: adrenal row C02M02 reversed (PI, D249)

ENCSR277KRY is REJECTED in SUBSTITUTIONS.tsv. Its staged files left `work/`: they are now at
`nibi:/scratch/mforooz/onion/work_rejected/ENCSR191FOV_from_ENCSR277KRY/base`, so no build can
read them; `work/ENCSR191FOV/` is empty. The row's six measurements are listed in
`eic_audit/affected_measurements.tsv`, the table agent's allowed-change file. The fill from
ENCSR191FOV's own 2018 alignments (ENCFF730MFU filtered, ENCFF013QBP unfiltered, on Fir under
`work_candidates/C02M02_identity/`) WAITS for the reproduction agent's explanation of why the
filtered file holds more reads after the same filter (461.6 M) than the unfiltered one (292.7 M).

## 2026-12-20: leukemia cell-line row C24M02 (ENCSR921NMD), D250

Filled from the named experiment's own ARCHIVED 2018 ENCODE3 alignments ("DNase-HS pipeline
paired-end - Version 2"; catalog pipeline_version empty). Dry run, clean: 2 replicates, 40.1 GiB
into `work_fetch/ENCSR921NMD/base`: rep1 unfiltered ENCFF162YGR 13.52 GiB + filtered ENCFF538GKX
11.27 GiB; rep2 unfiltered ENCFF371IMB 8.35 GiB + filtered ENCFF299TOZ 6.94 GiB. No published
fragment length in the catalog for these files. The tool gained `--file-status` (default
released). The successor ENCSR000EOT is REJECTED; its candidate files moved to
`work_rejected/ENCSR921NMD_from_ENCSR000EOT/`. The row's EIGHT measurement ids (pooled base,
br1, br2, three depth arms, nodedup, mapq0) are in `eic_audit/affected_measurements.tsv`.
Staging waits for the 2018 file-pair diagnosis (Fir job 12102122). The running build
30817556_113 is untouched; the coordinator cancels it after this row is staged, counted and fit.

## 2026-12-21 00:20 UTC: the two 2018 rows staged (job 30859699), after the file-pair diagnosis

Gate `--add 96`: committed 23133.3 + 96 = 23229.3 of 28000, open (exit code checked).
Task 0, C24M02: the unfiltered files are proper parents (identity 0.966), normal route, both
files per replicate, into `work_fetch/ENCSR921NMD/base`. Task 1, C02M02: filtered ENCFF730MFU
with its two unfiltered parents ENCFF013QBP + ENCFF482VGY (different flowcells), merged by
`samtools merge -n` into `work/ENCSR191FOV/base/rep1.unfiltered.bam`; then a parity check (our
filter on the merge, count within 1% of ENCFF730MFU) written to PARITY.json and arm.json. A
failed check renames the merge away, so mapq0 is unavailable. The tool gained
`--filtered-file` / `--unfiltered-files` for this one row. Scripts: `slurm/t434/stage2018.sh`,
`slurm/t434/fill_named.sh`.

## 2026-12-21 01:05 UTC: the 2018 unfiltered files are coordinate-sorted; restage 30861054

Job 30859699: task 0 (C24M02) COMPLETED: rep1 486,118,922 records, rep2 266,732,558, all paired,
matching the catalog. Task 1 (C02M02) REFUSED at the merge: ENCFF013QBP's header is
SO:coordinate. Checked: ENCFF482VGY and ENCFF162YGR are SO:coordinate too; the 3.0.0-alpha.2
files (ENCSR437AYW, ENCSR275ICP) are SO:queryname. stampipes filter_reads.py, which our mapq0
arm and the parity check run, reads mates as consecutive records ("must be sorted by name"). So
the C24M02 staging would have given a WRONG mapq0 arm. Fix in the tool: the unfiltered parts are
merged and name-sorted (`samtools sort -n`), recorded as `unfiltered_prep` in arm.json. Rerun
30861054 (gate: 23136.4 + 192 = 23328.4 of 28000, open) restages C24M02 with --force and stages
C02M02 with the parity check. It runs the new tool from `/scratch/mforooz/t434_fetch/tool_v2/`,
so the fill array's pending tasks keep the kit's copy until this run proves the change.

## 2026-12-21 01:50 UTC: the nine DNase "gaps" are ALREADY BUILT on Nibi. Views from the fetched files are on hold.

The fill array 30855856 completed: all 10 tasks exit 0, every run type measured and consistent.
Checked before building views (D234/D237 rule: look on disk first): every replicate and derived
measurement the census lists as absent for the nine DNase experiments EXISTS, with
provenance.json, in `nibi:/scratch/mforooz/onion/measurements/`. They were built 2026-11-14 to
11-29 from our own dnase-seq-pipeline v3.0.0 alignments (build-list rows 394, 389, 232, 337, 387,
384, 391, 395, 216). Fir's `measurements/` holds only `pooled.base` and `pooled.se` for these
nine, and the census read the Fir-built table. So the gap is a Nibi-to-Fir sync gap. The
measurements are not missing.
- ENCSR000ENI, ENCSR620QNS, ENCSR620WAR, ENCSR000FEK, ENCSR000EQB: br1.base, br2.base, all
  derived arms on Nibi.
- ENCSR070CMW, ENCSR731QLJ, ENCSR859CZM, ENCSR978QUT: all derived arms on Nibi.
- C25M22 (ENCSR539TKY) is a TRUE gap: both clusters hold only the replicate-1 build.
- ENCSR269SIA, ENCSR275ICP: only pooled.se on both clusters; true gaps, being built.
The fetched files stay in `work_fetch/` for the count comparison (job 30863635), which now
audits our alignment against ENCODE's. No views build reads them until the coordinator rules.

## 2026-12-21 02:10 UTC: sync of the nine, and the C25M22 views build

- Coordinator approved both recommendations. Globus task ed6630a4-fcd6-11f1-85d5-02ffd6d4f209
  (alliancecan#nibi to alliancecan#fir-globus, --verify-checksum) copies the 55 measurement
  directories of the nine DNase experiments that Fir lacks; 18 of their 73 Nibi directories
  already existed on Fir and are untouched. ALLOWED_CHANGES.tsv rows: the nine, status pending.
- C25M22: the six replicate-1-only measurements the row rebuilds (pooled base, three depth arms,
  nodedup, mapq0) moved to `nibi:/scratch/mforooz/onion/measurements_superseded/C25M22_replicate1_only/`.
  DECISION: the three ablation arms se, crop36, crop50 stay in place. They come from replicate 1's
  own reads, ENCODE's alignment cannot produce them, and moving them would drop rows; they are
  recorded here as replicate-1-only. Views build: stage 30863696, build 30863697 (6 h; gate
  23206.8 + 120 = 23326.8 of 28000). Fir holds the same six replicate-1-only directories; they
  move aside there before the new ones are copied.

## 2026-12-21 02:40 UTC: C24M02 views build

The coordinator cancelled 30817556_113 (13 h 26 min). Its run dir was renamed to
`work/ENCSR921NMD/base.cancelled_30817556` (kept). The staged 2018 files moved in from
`work_fetch/`. align_views.py deployed to the Nibi kit T434C23b (md5 10b193ad..., equal to the
branch; it carries the run_notes `substitution` key, the published fragment length rule and
DNase nodedup from the filtered file). Views build: stage 30863844, build 30863845, 3 days;
gate 17133.9 + 1176 = 18309.9 of 28000. If the mapq0 step runs out of memory, one resubmission
with a larger Picard heap (coordinator ruling).

## 2026-12-21 03:00 UTC: our alignment against ENCODE's, read for read (job 30863635)

For each replicate: ENCODE's released 3.0.0-alpha.2 filtered BAM, `samtools view -c -F 1028`,
against our measurement's base read set (pr1 + pr2 lines, from provenance.json `readset.lines`;
the job's READSET.json path was NA for six experiments, whose read sets live under per-replicate
units, so those six were read from the measurements' provenance instead).

| experiment | rep | ENCODE | ours | difference |
|---|---|---|---|---|
| ENCSR000ENI | 1 / 2 | 276,840,284 / 26,427,671 | same | 0 / 0 |
| ENCSR620QNS | 1 / 2 | 107,051,070 / 102,946,134 | same | 0 / 0 |
| ENCSR070CMW | 1 | 183,606,910 | same | 0 |
| ENCSR731QLJ | 1 | 297,908,346 | 297,908,371 | -25 (8.4e-8) |
| ENCSR859CZM | 1 | 190,475,634 | same | 0 |
| ENCSR620WAR | 1 / 2 | 36,353,227 / 230,185,677 | same | 0 / 0 |
| ENCSR000FEK | 1 / 2 | 219,214,647 / 25,678,238 | same | 0 / 0 |
| ENCSR000EQB | 1 / 2 | 205,198,480 / 26,924,600 | same | 0 / 0 |
| ENCSR978QUT | 1 | 169,748,266 | same | 0 |

14 of 15 replicates agree exactly; ENCSR731QLJ differs by 25 of 297.9 M reads (ours higher).
Our dnase-seq-pipeline v3.0.0 build reproduces ENCODE's 3.0.0-alpha.2 filtered alignment's read
count, as the audit expected from the identical filter source.

## 2026-12-21 03:45 UTC: an out-of-memory kill in mapq0, and C25M22's replicates

- Row 396 (ENCSR269SIA) views 30817573 was OOM-killed after 2 h 26 min, in the mapq0 filter of
  br1 (454 M records): Picard RevertOriginalBaseQualitiesAndAddMateCigar, which runs with NO -Xmx,
  was killed at 311 M records. The sampler read peak anon 13.36 GB and page cache 61.61 GB against
  the 64000M job. So the limit hit was the job's memory, not Picard's 12G heap for
  MarkDuplicates. Resubmitted once with ONION_MEM=150000M: stage 30867699, build 30867700, 3 d.
  Read sets already built are reused.
- Row 113 (C24M02, rep1 486 M records, larger than 396's) was running at 64000M and would hit
  the same step. I cancelled my own 30863845 after 22 min and resubmitted at 150000M: stage
  30867707, build 30867708, 3 d. Gate for both: 15908.5 + 2352 = 18260.5 of 28000.
- Rows 56 (288 M) and 132 (131 M per replicate) stay at 64000M; if either is killed, the same fix.
- C25M22 views 30863697: the views step exited 0 and the six pooled measurements exist. Its
  verify failed on the replicate-1-only arms se/crop36/crop50, whose read sets were never on
  Nibi. Not a fault in the new build. Job 30867673 writes br1.base and br2.base from a COPY of
  the build list (row 117 extended; the shared list is not edited), then verifies the eight new
  measurements alone through a symlink directory.

## 2026-12-21 05:10 UTC: C02M02 parity FAILED, filtered-only route; C25M22 verified

- C02M02 parity (PARITY.json): the merged, name-sorted parents ENCFF013QBP + ENCFF482VGY through
  our DNase filter give 580,889,546 records; ENCFF730MFU holds 496,521,987. Relative difference
  0.170, tolerance 0.01: FAIL. Per the ruling, the merge was renamed to
  `rep1.unfiltered.merged_parity_failed.bam` (kept), so base, depth and nodedup come from
  ENCFF730MFU and MAPQ-0 is UNAVAILABLE for this row. The views build uses a COPY of the build
  list, `nibi:/scratch/mforooz/t434_fetch/build_list_c02m02.tsv`, with row 280's mapq0 removed
  from expected_measurements; otherwise run_row would report it NOT BUILT. Stage 30870629, build
  30870631, 2 d; gate 18034.6 + 792 = 18826.6 of 28000.
- C25M22: job 30867673 wrote br1.base and br2.base; verify on the eight new measurements alone:
  "8 measurements, 0 failing". On Fir the six replicate-1-only directories moved to
  `measurements_superseded/C25M22_replicate1_only/`; Globus task f122a1cb-fce5-11f1-be52-0effe8d0743d
  copies the eight.

## 2026-12-21 05:40 UTC: C02M02 duplicate check before its base is built

ENCFF730MFU holds NO duplicate flags: 0 of its first 3,000,000 records carry 0x400 (the 2018
ENCSR921NMD filtered file flags 1,277,714 of its first 3 M; ENCSR437AYW's 3.0.0-alpha.2 file
789,373). Our base drops 0x400 records, so if ENCFF730MFU still holds unflagged duplicates, a
base built from it keeps them. DECISION: I cancelled the C02M02 views build 30870631 while it was
still PENDING (it never started), so no base was built from an unchecked file. Job 30870905:
(a) MarkDuplicates on ENCFF730MFU, (b) the merged parents through the full filter with duplicate
marking, counting non-duplicate records. Gate 18034.6 + 384 = 18418.6 of 28000.

Resubmitted as 30870919 (30870905 cancelled while pending) so task (a) KEEPS its marked BAM as rep1.filtered.dupmarked_here.bam.

Check (a) in 30870919 FAILED: Picard RevertOriginalBaseQualitiesAndAddMateCigar refused ENCFF730MFU with "Missing first read of pair" (the filtered file holds mates whose partner was removed). DECISION: rerun (a) as classic Picard MarkDuplicates on the coordinate-sorted file with the pipeline's read-name regex (job 30874812); it needs no mate cigar. If the marked copy becomes base's source, this marking step is a recorded known difference from the pipeline's MarkDuplicatesWithMateCigar.

Row 56 views 30855814: the views step exited 0 (4 h 3 min, peak anon 17.4 GB, no OOM) and the six measurements exist; build_row's verify failed only on the se arm, whose read set was never on Nibi (same as C25M22). slurm/t434/verify_new.sh verifies the new measurements alone: job 30875838. The signal pass 30855817 runs next (afterany).
t434_verify56 passed: "ENCSR437AYW: 6 measurements, 0 failing". Signal was built in the views step (signal.h5, pr1_signal.h5, pr2_signal.h5); the signal pass 30855817 found the row built and exited 0. Synced to Fir (Globus 073209c3; 21 of 21 h5 md5 OK). ENCSR437AYW landed.

Check (a) DONE (30874812): classic Picard MarkDuplicates on ENCFF730MFU flags 16,252,722 of 496,521,987 records (8,126,361 read-pair duplicates of 248,260,993 pairs examined, 6,244 optical): PERCENT_DUPLICATION 0.0327. So ENCFF730MFU was deduplicated by ENCODE3, with a 3.3% residual that our marker still catches. The marked copy is at work/ENCSR191FOV/base/rep1.filtered.dupmarked_here.bam. Check (b) still running.

## 2026-12-21 morning: D263, D260 in the chain, C02M02 decided

Decisions, all made by me under the coordinator's standing "make every open decision" brief:
- C25M22 replicate 1 means the HEAD's t403 single-end build (18,110,245 reads; the 0.967
  reproduction), not the 2026-11-13 paired build the coordinator's folder held (15,298,694
  lines). Options: the 11-13 build, as instructed literally; or the t403 build. Reason: the head
  and the reproduction both use t403, and REBUILD.md calls the 11-13 build the truncated replicate.
  The t403 dirs were copied into measurements/ on both clusters. The 11-13 dirs went to
  measurements_superseded/C25M22_replicate1_paired_2026-11-13/.
- C25M22 D260 length: 248 (ENCODE3 pooled, the D260 rule for pooled rows). The alternative,
  210 (replicate 1's own ENCODE3 value), would also move the control ENCSR720GSE. 248 was kept
  and flagged to the coordinator. Recount Nibi 30893067 from the t403 reads.
- D260 in the chain: stage 3c merges the ENCODE3 lengths; stage 4 links measurements_ext_e3
  only when the gate reference sha256 equals the current counts.h5 and the extsize matches.
  Otherwise the row is recounted. 864 D260 rows were flipped to landed; the 6 ENCSR539TKY rows
  wait for the recount.
- The rebuild runs in a fresh R (/scratch/mforooz/t434_rebuild_v2), with EXT=measurements_ext_audit
  and EXTNEW=measurements_ext_v2. Reason: the old R is all skip-if-exists, and its store backs
  eic_v1_6_acc30of34.
- C02M02: (b) found 477,484,266 non-duplicate records against 496.5 M (-3.8%), so the 1% rule
  fails and mapq0 is unavailable. (a) found 3.27% duplicates, which I counted as substantial, so
  base uses the dup-marked ENCFF730MFU (base drops -F 1024; nodedup keeps everything). The
  original is kept as rep1.filtered.ENCFF730MFU_original.bam. Views 30892895 (stage 30892894).
- Row 132: views exit 0; verify_new 30892893.

## 2026-12-21 10:20: C25M22 at 210 (coordinator ruling on D263)
The coordinator ruled 210 bp (replicate 1's own ENCODE3 value). encode3_ext.py gained
ONE_REPLICATE; tables are in /scratch/mforooz/t434_rebuild/encode3_d263/. Only 14 rows differ
from the D260 tables: 6 ENCSR539TKY pooled views (248 to 210) and 8 ENCSR720GSE control rows
(208 to 204). Recounts: Nibi 30893239 (6/6 gates), Fir 12192489 (8/8 gates). They are in
measurements_ext_e3; the replaced dirs are in measurements_superseded/ext_e3_replaced_by_D263/.
Record score, chr21, route counts, Pearson of the base view against published C25M22
(Fir 12194565, eic_encode3/c25m22_lenscore_chr21.tsv): 210 0.911, 248 0.944, 260 (head) 0.952.
The rule decides; the tables use 210. Row 132 verify_new 30892893: 8 measurements, 0 failing.

## 2026-12-21 10:50: D265 reverses the 210 ruling; C25M22 keeps the head
The coordinator ruled D265: C25M22 keeps the head's lines (t403 replicate-1 counts at 260 in
measurements_ext_t403; sha256 of all 6 equal to the head's table). encode3_ext.py has KEEP_HEAD
instead of ONE_REPLICATE; tables are in /scratch/mforooz/t434_rebuild/encode3_d265/ (864 rows).
The 210 dirs went to measurements_superseded/C25M22_ext_210_D263_reversed_by_D265/ with a NOTE.
Decision (mine): the control ENCSR720GSE takes 209, the documented mean with C25M22 at 260
(2087/10 = 208.7), and not the 208 the coordinator named. 208 was the mean with C25M22 at 248,
which no longer holds, and the table generator must reproduce the tables. Recount Fir 12195752.

## 2026-12-21 11:30: row 132 on Fir; row 113 views built
Row 132 (ENCSR275ICP): 8 measurements synced to Fir by Globus b3689197 (40 files, 0 faults); 32 of 32 output files md5-equal to provenance.json on Fir. Row 113 (ENCSR921NMD, C24M02): views exit 0 (30867708_113); the whole-experiment verify failed only on the known se-arm FileNotFoundError; verify_new 30895828 submitted.

Row 113 (ENCSR921NMD) LANDED: verify_new 30895828 8/8; Globus 14f4f449; 32/32 md5 on Fir.

## 2026-12-21 12:35: every build landed
Row 396 (ENCSR269SIA) verify_new 30899528: 8/8; row 280 (ENCSR191FOV, C02M02) verify_new 30899529: 5/5 (no mapq0, by ruling). Base 480,269,265 lines = 496,521,987 - 16,252,722 duplicates; nodedup 496,521,987. Both synced by Globus 85dc0f44 (65 files, 0 faults); 52 of 52 outputs md5-equal on Fir.

## 2026-12-21 15:00: rebuild run 1 (Fir 12209904) and run 2
Run 1 finished (eic_v1_7_acc30of34) with two faults:
- Stage 2 dropped 100 rows, because drop_list.py found no read halves on Fir. 20 rows are the
  known unrecoverable ablation arms (ENCSR083STA, 184LMY, 489NAM, 521AIV). 80 rows are the new
  accessibility rows, whose read halves live on Nibi only.
- check_dataset could not find Nibi's ledger path; the chain now passes $R/eic/accession_ledger.tsv.
Fix: extension counts for 55 of the 80 rows on Nibi (30905279, 55 of 55 gates), copied by Globus
98e49826 into Fir's measurements_ext_audit (165 of 165 sha256 equal). The other 25 (depth, mapq0
and nodedup of ENCSR000ENI, 000EQB, 000FEK, 620QNS, 731QLJ) have read halves on neither cluster.
Their 90 tagAligns are in the Nibi nearline tars onion-work__000/003/004 (2026-11-17 archive).
Decision (mine): the rebuild does not wait for a tape restore; those 25 ablation rows are
dropped this pass, as the 20 before. Run 1 outputs are in t434_rebuild_v2/run1_aside/.
Run 2: Fir 12230760.

## 2026-12-21 16:00: run 2 (Fir 12230760) and the pairs hold-back
Run 2 named the tables eic_v1_7_acc34of34 (2,771 rows; head 2,683, gained 88, missing 0), and the
average gate passed. check_dataset failed with 3,330 violations:
- 2,176: arms whose halves do not derive from the parent split. This is pre-existing: the head
  against itself gives 2,161.
- 1,154: rows of the head changed or missing. measurements.tsv accounts for 1,124 of them, all
  allowed (852 D260, 8 D260/D265, 264 processing audit). 28 are ENCSR539TKY pairs. 2 are the
  covariate vocabularies `pipeline` and `pipeline_version`: the fetched DNase rows add
  "DNase-seq pipeline" and "3.0.0-alpha.2", which sort before the head's values, so the head's
  vocabulary is no longer a prefix.
Fix (mine): restore_head_rows.py now keeps the head's pairs for every held-back measurement, in
pairs.tsv and pairs_shared_reads.tsv. The rebuild re-derived those pairs from the reverted source;
26 ENCSR539TKY view pairs had moved into pairs_shared_reads. The vocabulary order is left to the
coordinator. Run 3 (stages 5b-11): Fir 12245050; run 2 outputs are in run2_aside/.

## 2026-12-21 16:40: REBUILD DONE, eic_v1_7_acc34of34 (Fir 12245050)
Tables: Fir /scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34 (2,771 rows; head eic_v1_3_2
2,683; gained 88, lost 0; experiments 374 = 374). Accessibility experiments with a primary view:
DNase train 34/34 (head 16), DNase val 3/3 (head 1), blind 1/1, ATAC train 4/4. Primary views
817 (head 776), 35,775,577,357 reads (head 26,986,804,831). Validation set: imputation targets 74
(head 63), correction pairs 1,488 (1,480), replicate pairs 3,687 (3,134); problems 0. Average:
aux/eic_v1_7_acc34of34_average.h5; the gate reproduced the head's average with 0 differing values.
Superset check (restore_head_rows): allowed 1,124 changed rows = 852 D260 + 8 D260/D265 control
+ 264 processing audit; HELD BACK 15 = 6 ENCSR539TKY (D265, head lines kept) + 9 ENCSR806XIU (the
t403 store experiment, as in the earlier rebuild); REVERSED ENCSR539TKY rows listed; PENDING none.
Pairs naming a held-back row: 146 from the head, 118 rebuilt pairs dropped.
check_dataset: FAIL, 3,308 violations, all known. 2,182 are the pre-existing halves condition
(head vs itself 2,161). 1,126 = 1,124 allowed rows + 2 covariate vocabularies (`pipeline` and
`pipeline_version`: the new values "DNase-seq pipeline" and "3.0.0-alpha.2" sort before the
head's values, so the head's vocabulary is not a prefix). The vocabulary order is open.
Dropped this pass: 45 ablation rows with read halves on no live cluster (20 known: ENCSR083STA,
184LMY, 489NAM, 521AIV; 25 new: depth/mapq0/nodedup of ENCSR000ENI, 000EQB, 000FEK, 620QNS,
731QLJ, whose 90 tagAligns are in the Nibi nearline tars onion-work__000/003/004). Base views kept.

## 2026-12-21 16:45: coordinator rulings on the rebuild
(1) The covariate vocabulary order (`pipeline`, `pipeline_version` gain "DNase-seq pipeline" and
"3.0.0-alpha.2" ahead of the head's values) is ACCEPTED as is: miniCANDI trains from scratch on
these tables. The 2 vocabulary violations of check_dataset are known and allowed.
(2) RESTORE the 25 ablation rows (covariate-counterfactual augmentation is required for every
experiment). The tars onion-work__000/003/004 are `exists archived` and not released (lfs hsm_state
0x9), so no recall wait applies. Extraction of only the 90 members runs on Nibi login l1
(setsid nohup /scratch/mforooz/t434/nearline_restore/restore.sh, log restore.log, started
16:39Z) into /scratch/mforooz/t434/nearline_restore/.
(3) The 20 "unrecoverable" rows are recoverable: all 70 read-half tagAligns of the depth, mapq0 and
nodedup arms of ENCSR083STA, 184LMY, 489NAM and 521AIV are in the same archive (onion-work__001:
30, __002: 20, __003: 20; 15,632,621,009 bytes). Not started, by ruling.
(4) Nothing is promoted to production.

(3) RULED 2026-12-21: restore the 20 rows with (2), one chain rerun, goal zero dropped rows. 20 members of __003 appended to the running list before tar reached it; restore2.sh (setsid nohup on l1, log restore2.log) reads __001 (30) then __002 (20) after the first pass ends, one tar at a time. 160 tagAligns for 45 rows in all.

## 2026-12-21 16:55: nearline restore of the 45 ablation rows done; recount submitted
- Five tars were read on the Nibi login node, one at a time: onion-work__000, __003, __004
  (restore.sh, all rc=0), then __001 and __002 (restore2.log, both rc=0, ALL_DONE2 at 16:53Z).
- 160 tagAligns were extracted. All 160 moved into `/scratch/mforooz/onion/work/<exp>/...`;
  0 collided with an existing file.
- Recount of the 45 rows (ids45.txt, ext45.tsv): Nibi 30918987, t434_ext45, gate +32 CPU-h
  (14,845.3 of 28,000 committed). Output goes to `/scratch/mforooz/t434/ext80/store`.
- Next: 45/45 overlap gates, Globus into Fir `measurements_ext_audit`, chk.py, move the final
  tables to run3_aside/, gate 72, rerun the chain once as t434_eic_rebuild_v2d.

## 2026-12-21 17:30: the control's 209 bp check, and a harder extsize guard
- The coordinator reported that the 8 ENCSR720GSE rows say 209 bp in ext.tsv but point at 208 bp counts.
  The claim did not hold. The counts were made at 209 bp: Fir 12195752, the h5 `ext_extsize` attribute, sha256 equal
  to the final table's, and summed counts / fragments x 25 = 209.001 (the superseded 208 bp dirs give 208.001).
  The likely source of the claim is the stale D260 rows in `eic_encode3/check.tsv` (208); RECOUNT_ENCODE3.md now says so.
- All 2,771 rows of eic_v1_7_acc34of34 ext.tsv agree with their counts.h5 attributes.
- The guard was still weak: `e3_apply.py link` compared only provenance.json's declared extsize.
  It now also requires (1) the counts.h5 sha256 to equal its provenance's, and (2) the counts.h5
  `ext_shift`/`ext_extsize` attributes to equal the merged table's row. A new `verify` subcommand checks every
  ext.tsv row against its counts.h5 attributes; the chain runs it at stage 6 as a hard gate.
  Test: tests/test_t434_e3_apply.py (6 pass; the old guard fails the 2 new link tests).

## 2026-12-21 18:10: the 45 recounts landed; chain rerun submitted
- Nibi 30918987 COMPLETED: 45/45 overlap gates passed (counts, pr1, pr2 n_differing 0).
- Globus 68eb0cf5 (Nibi ext80/store to Fir measurements_ext_audit): 180/180 files, 0 faults;
  none of the 45 was present before. chk.py on Fir: 135 hashes ok, 0 bad; 45/45 gate_passed.
- Run 3's outputs moved to `$R/run3_aside/` (tables eic_v1_4fd onward, ext_v1_5*, the average, the eval set).
- Chain rerun: Fir 12268280, t434_eic_rebuild_v2d, gate +72 CPU-h (14,888.8 of 28,000). It runs the new
  stage-6 ext check.

## 2026-12-21 18:45: REBUILD v2d DONE, eic_v1_7_acc34of34, zero dropped rows (Fir 12268280)
- Tables `/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34/` (run 3's are in run3_aside/).
  measurements.tsv sha256 ed7258e8..., ext.tsv 424a03e8..., pairs.tsv 0ebc5df8....
- Stage 2 dropped 0 rows (drop_arms.txt is empty). All 45 restored ablation rows are in the tables.
- Rows: 2,816 against the head's 2,683; gained 133 (124 DNase, 9 narrow histone), lost 0. Run 3 had 2,771.
- Superset check: 0 head ids missing; 1,124 head measurement lines changed, all allowed (852 D260,
  8 D260/D265, 264 audit); 0 pairs.tsv lines lost; withheld.tsv identical. The 2 other counted items are
  the accepted vocabularies (pipeline, pipeline_version). 15 rows held back (ENCSR539TKY 6, ENCSR806XIU 9).
- check_dataset FAIL 3,353 = 2,227 pre-existing halves condition (2,182 + the 45 restored ablation arms)
  + 1,124 allowed rows + 2 vocabularies. Every other condition is 0. sha256 mismatches 0.
- Stage-6 ext check: 2,816 rows of ext.tsv agree with their counts.h5 attributes, 0 do not.
- GATE PASSED (head average reproduced bit for bit). Accessibility DNase train 34/34, val 3/3.
  Primary views 817, 35,775,577,357 reads. Eval: imputation targets 74, correction pairs 1,588, replicate pairs 3,687.
