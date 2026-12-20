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

### THE REGRESSION DISSOLVED, AND REVERSED (D183, D190, in LOG.md)
The organizers' all-45 statistic was computed on every board run and nobody read it. Recipe v1
placed 2 of 11 and our earlier entry 1 of 11, which looked like a regression and is not. The two
Average-filled tracks are BYTE-IDENTICAL in both. Paired over the other 43: mean +0.186 rank
places, MEDIAN 0.00, CI [-0.6535, 1.03]. On QUALITY v1 is AHEAD: median nMSE 0.8124 against
0.8271, median gwcorr 0.6269 against 0.6123; it loses only on a coarse discrete rank. CAUSE: the
earlier entry had a 20 M ChIP depth cap worth -1.09 mean combined rank on the same model and seed.
RECIPE V2 HAS A CAP AND IS UNSCORED HERE. Never say the work went backwards. Do not stamp the
validation row until v2 runs on the retrained model. Never mix the two scales (fills vs no fills).

### THE FIVE ARE NAMED (D186, in LOG.md); THREE ARE BUILDING
C02M02 ENCSR191FOV, C15M02 ENCSR269SIA, C18M02 ENCSR275ICP, C24M02 ENCSR921NMD, C50M02 ENCSR437AYW
(validation). ENCSR437AYW has been building since this morning. ENCSR921NMD (30817556, 16 CPU,
150000M, 7 d), ENCSR275ICP (30817572) and ENCSR269SIA (30817573) went out on Nibi, each chained
afterok to its own stage or fetch job, no signal pass. Last of the three: plan against 2026-12-27.
TWO CHECKS OWED before the fetch pair counts as finished: a paired-flag count on ENCSR269SIA's
replicate 1, which MIXES run types and whose single-end treatment is a PREDICTION flagged in
arm.json rather than a setting, and the refilter comparison against the portal's own filtered file,
which is the PI's reproduce-the-published-track test at no extra download.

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

## THE PROBE LANDED (D194)
1,238 s per million pairs, single-threaded. The running validation build projects 49.6 h against
its 7-day limit and FITS with 3.5 days of margin, costing about 50 CPU-h. Both past failures are
explained and neither was the data: attempt one got a 1-day limit for a 50-hour step; attempt two
had run at least 50.785 h of a ~50-hour step when the NODE FAILED at 52.382 h, so it was
essentially finished. IF IT DIES AGAIN, RESUBMIT, DO NOT RESIZE. Median fragment 123 bp against
36 bp reads, so the short-read hypothesis is measured, not guessed.

## THE HELD BUILD: ENCSR191FOV, 387,382,517 pairs in ONE replicate
Needs 133.2 h of single-threaded merging against a 168 h ceiling. The PI rejected that margin and
asked for faster routes. SOLAR IS CLOSED (D199): same 7-day ceiling, proven three ways, plus no
container runtime, no reference index, a likely slower core and an unbacked-up 91%-full volume.
TWO ROUTES LEFT, both being checked: chunk the reads and align in parallel (sound only if the
fragment-length inference is global rather than per chunk), and job resumption (if the workflow
engine's caching works for us, a 7-day attempt that dies resumes after the slow step). ENCSR191FOV
is the ONLY build still blocked, so a resumption route has to work once, on one experiment.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
