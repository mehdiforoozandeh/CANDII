---
title: accessibility recovery -- live state for whoever picks this up
updated: 2026-12-20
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
compared with its own. Its three provenance anchors are all gone from disk: `source_root`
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

The measurement: the merge step of ENCSR437AYW, at 144,075,431 pairs, ran over 50 hours twice
without finishing, which puts the rate above 1,250 s per million pairs. Scaled, ENCSR921NMD
(376.4 M pairs) needs over 130 h and ENCSR191FOV (about 426 M pairs, scaled from 20.247 GB at the
0.0475 GB per million pairs these libraries measure) needs over 148 h. Both exceed 5 days of
merge step alone, so neither fits Nibi's 7-day partition with any margin. Probe 30812254 will
give the exact rate; at 38 min it was still inside the merge step for 2 M pairs, which is already
a lower bound above 1,020 s per million pairs and rising.

**RULING 2026-12-20: both self-aligned experiments go to Fir's 28-day partition, and every output
stages to `/scratch`.** Sizing to survive beats sizing to hope: a job that dies on day seven costs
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
