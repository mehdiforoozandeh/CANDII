# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-20.

## Goal now
Final miniCANDI recipe on EIC validation, MOESM2, the imputation-correction-calibration board
and MOESM4. No recipe step fitted on target data (D97). Main agent and every subagent Opus 5.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind hold LIFTED (D172).

### The recipe is SETTLED and IN CODE (e6a393ae, 824fa839)
Three-seed mean; run-type tag cap (30 M single-end/mixed ChIP, 60 M paired ChIP, 50 M
accessibility); mean-matched blend with the neighbour-cell ridge at model share
0.25; NO SHRINKAGE. recipe_v2.json sha256 ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f,
`fits` map EMPTY, so D97 holds. Deck 30 slides, verified. Training is DETERMINISTIC at a fixed
seed. The search run was a TIE; the retrain runs the UNCHANGED configuration.

### THE REGRESSION DISSOLVED, AND REVERSED (D183, D190)
The organizers' all-45 statistic has been computed on every board run and nobody read it. On it
recipe v1 placed 2 of 11 and our earlier entry 1 of 11, which looked like a regression. It is not.
The two Average-filled tracks are BYTE-IDENTICAL in both entries. Paired over the other 43: mean
+0.186 rank places, MEDIAN EXACTLY 0.00, 95% CI [-0.6535, 1.03] containing zero. On QUALITY v1 is
AHEAD: median nMSE 0.8124 against 0.8271, median gwcorr 0.6269 against 0.6123. It loses only on a
coarse discrete rank statistic. THE CAUSE IS A MISSING DEPTH CAP: the earlier entry had a 20 M ChIP
cap worth -1.09 mean combined rank on the same model and seed, six times our gap and directional
where ours is not. RECIPE V2 HAS A CAP AND HAS NEVER BEEN SCORED HERE. Say the final recipe is
unscored, never that the work went backwards. Do NOT stamp the validation row until v2 runs on the
retrained model. NEVER MIX THE SCALES: the earlier figures carry no Average fills, this pair does.

### The five: ROUTE SETTLED, SPEND NOT APPROVED (D180, D187)
None is lost. THREE are fetched from the portal (same aligner, version and pipeline generation, and
they include the two most expensive); TWO are aligned here (2017-2018 generation, different adapter
trimming). IDENTITY: always the accession the challenge used, never the superseding one. FETCH THE
UNFILTERED FILE AS SOURCE OF RECORD, since base and both arms come from re-running our filter on it;
fetch the filtered one too, as a check. A STAGING STEP, NO new workflow code. CORRECTED COST (D193): the three checks removed
NO experiment. 9,048 reserved and about 5,255 estimated for the four still to approve. The merge
step SCALES and is the whole wall time, discovered not predicted: the two we align ourselves need
over 130 h and over 148 h of merging alone, so both go to FIR'S 28-DAY PARTITION, staging to
/scratch. Only the validation row needs a signal pass (read from expected_measurements in
build_list.tsv, not assumed). Two fetches fell away: one experiment's reads are live on Nibi
scratch, the other's were fetched and md5-verified by the running build's own stage step.

### THE FIVE ARE NAMED (D186, in LOG.md)
C02M02 ENCSR191FOV, C15M02 ENCSR269SIA, C18M02 ENCSR275ICP, C24M02 ENCSR921NMD, C50M02 ENCSR437AYW
(validation). Confirmed independently by a sweep not told the set. Three checks running that may
cut the five: C18M02 may have a paired-end track already; C24M02's reads may be live on scratch;
C50M02's archive now reads as on disk after this morning's failed restore.

### PROCESSED COPIES EXIST EVERYWHERE AND NONE CAN SUBSTITUTE (D187, D193, in LOG.md)
All three clusters hold 25 bp counts for essentially every challenge accessibility experiment, and
none can stand in: BINNED, so no read-level arms; ONE replicate where we pool; other pipelines.
The PI's own copy of ENCSR275ICP records NO filter settings and all three provenance anchors are
gone from disk, so comparability cannot even be asked of it: unrecoverable provenance is a verdict,
and we align it. USE THEM AS THE CHECK instead: with the organizers' tracks at
/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/ they give the reproduce-the-published-track test.

## Running
Fir: table rebuild LANDED (2,780 rows, 0 failures, 50 min, 6.6 of 16 CPU-h, at
/scratch/mforooz/t434_rebuild/tables/eic_v1_4; accessibility training base views 16 to 30 of 34,
validation 1 to 2 of 3). Nibi: validation build 30813318 stage, 30813320 build, 30813322 signal,
chained, 7-day limit, OVER-PROVISIONED at 150 GB on both stages: its reservation is NOT a
measurement, do not kill it. Probe 30812254: partial read projects about 22 h for the merge step,
inside the limit. Agents: data ab5dcda65e3c7afbd (handed back near context limit), blind
ac697b1d864d08ba6 (the regression), Fir and Nibi sweeps still out.

## Five traps found today (detail in D181, D185, D188)
(1) fusion_job.sh:58 fell back to the v1 model share 0.625; FIXED at source to 0.25.
(2) The signal stage inherits the build's shape: 7 days and 150 GB for under an hour of work.
(3) The submission script's 7.5 h projection for the never-built experiment is sevenfold wrong.
(4) A job can exit in 69 s REPORTING SUCCESS when a missing tool is skipped rather than fatal.
(5) The bit-exactness test was red on ONE COSMETIC KEY that short-circuited the weight comparison;
    fixed, and under it today's code trains BIT-IDENTICAL weights to the base tree (D189).
(6) Both /project filesystems are nearly out of FILE COUNT: stage every build to /scratch.

## ONE THING WAITING TO BE READ
Probe 30812254 on Nibi prints the exact merge rate, the implied wall time and whether it fits, at
`nibi:/home/mforooz/t434_dnase_probe/probe4_30812254.out`. At 39:35 it was still in the merge step
for 2 M pairs, so the rate is already above 1,020 s per million and rising. READ THAT FILE; do not
poll the scheduler. It refines the estimate, not the decision.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
