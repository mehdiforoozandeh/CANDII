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
| merge-step probe | nibi | 30812254 | at 20 min it was ~18 min into the merge step for 2 M pairs, projecting ~22 h for all 144 M, inside 7 days. Partial read. |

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

## Three checks that could shrink this further, NOT YET DONE

1. ENCSR275ICP may already exist as a paired-end track in the principal investigator's store on
   the other cluster (from ENCFF291ZMA, depth 263,293,552, chr21 sum 6,878,616, 44% of bins
   non-zero). Verify its provenance against what our pipeline produces before believing it: the
   counts being present is not the processing matching, and that store was built from a source
   path that no longer exists.
2. ENCSR921NMD's raw reads are live on our own scratch, 8 compressed read files under the
   staging tree. No fetch needed.
3. ENCSR437AYW's reads are in an archive tar that now reads as on disk. The earlier restore
   failed while it was still on tape. Retry before fetching from the portal.

## Shapes, corrected

Memory is billed as cores at ~4 GB each, so a 150 GB request charges like ~38 cores whatever it
uses. Only the billion-read experiment (ENCSR269SIA) has a demonstrated memory problem and needs
that shape; the others failed on TIME and take the ordinary 62.5 GB / 16-core shape. The signal
pass inherits the build's memory and wall time, which is wrong: it measures 18 min to about 1 h
historically, so 16 cores and a 12-hour limit. That correction alone saves ~31,000 CPU-h of
reservation across five builds.

Position: about 6,300 reserved and under 3,000 estimated if the staging route is approved;
about 17,900 reserved if all five must be aligned.

## Constraints in force

- Everything is HELD pending the principal investigator: nothing fetched, staged or submitted.
- The group's project filesystem on the other cluster is near full (4,553 of 4,657 GB, 453k of
  500k files). Stage large files to scratch, never there.
- The superset check compares against the CURRENT PRODUCTION HEAD, not the branch point, so that
  intended removals cancel on both sides. The rule is: zero removed, zero changed, N added.
- The table chain still owed, as one run: covariate fill, recount, the patch version, the control
  filter, the evaluation set.
- The principal investigator's notes mirror is not at the path our instructions record.
