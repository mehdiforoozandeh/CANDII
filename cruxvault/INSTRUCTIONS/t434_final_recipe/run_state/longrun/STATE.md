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
All three clusters hold 25 bp counts for nearly every challenge accessibility experiment, and none
can stand in: BINNED, so no read-level arms; ONE replicate where we pool; other pipelines. The
PI's copy of ENCSR275ICP records NO filter settings and all three provenance anchors are gone, so
comparability cannot be asked of it. USE THEM AS THE CHECK, with the organizers' tracks at
/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/.

## Six traps found today (D181, D185, D188, D191, D197, D199, all in LOG.md)
Each looked like coverage and was not. Standing rule: NO GUARD STAYS RED. Also: never read a
capability from a listing or from a single submission test; the job history is authoritative.

## THE MEASURED RATE (D194, D200, D201, in LOG.md)
The slow step is `bwa sampe`, NOT samtools merge, and it has NO threading option: the probe shows
99.4% of ONE core against four allocated. It is per replicate. Across our 11 completed builds the
36 bp rate spans 361 to 1,582 s per million pairs (76 bp: 80 to 405). The probe's 1,238 was
measured under different flags, node and library: NEVER average it with that table. Both past
failures of the validation build are explained and neither was the data: one got a 1-day limit
for a 50-hour step, the other lost a NODE at 52 h. If a build dies that way, RESUBMIT not RESIZE.

## THE HELD BUILD: ENCSR191FOV, 387,382,517 pairs in ONE replicate
Needs 133.2 h of single-threaded merging against a 168 h ceiling. The PI rejected that margin and
asked for faster routes. SOLAR IS CLOSED (D199): same 7-day ceiling, proven three ways, plus no
container runtime, no reference index, a likely slower core and an unbacked-up 91%-full volume.
THREE OF FOUR ROUTES ARE CLOSED. Solar: same ceiling (D199). Chunking: the aligner seeds its
generator ONCE PER PROCESS and consumes it sequentially, so chunk boundaries change which repeat
copy every multi-mapping read lands at, and the unfiltered alignment is the source of record for
all three views (D200). More cores: the step is `bwa sampe`, which HAS NO THREADING OPTION, so its
CPU allocation is irrelevant (D200). RESUME DOES NOT WORK TODAY EITHER (D201): caching is on and
can never hit, proven by the live build re-running 69 min of finished work on its third attempt.
It CAN be made to work with a small config change, now being built and PROVEN by killing a small
build and showing a cache hit. AND THE RATE IS UNCERTAIN: across our own 11 builds the 36 bp rate
spans 361 to 1,582 s per million, 4.4-fold; at the worst, this experiment's alignment ALONE is
7.10 days, past the ceiling with nothing else. So ENCSR191FOV is committed only when BOTH land:
proven resume, and the live build's clean in-pipeline rate. Neither is on the critical path.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
