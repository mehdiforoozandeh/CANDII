# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-20.

## Goal now
Final miniCANDI recipe on EIC validation, MOESM2, the correction-calibration board and MOESM4.
No recipe step fitted on target data (D97). Main agent and every subagent Opus 5.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind hold LIFTED (D172).

### The recipe is SETTLED and IN CODE (e6a393ae, 824fa839)
Three-seed mean; run-type tag cap (30 M single-end/mixed ChIP, 60 M paired ChIP, 50 M
accessibility); mean-matched blend with the neighbour-cell ridge at model share 0.25; NO
SHRINKAGE. recipe_v2.json sha256 ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f,
`fits` map EMPTY, so D97 holds. Deck 30 slides + a PDF. Training is DETERMINISTIC at a fixed seed.
The search run was a TIE; the retrain runs the UNCHANGED configuration.

### THE REGRESSION DISSOLVED, AND REVERSED (D183, D190, in LOG.md)
Recipe v1 placed 2 of 11 and our earlier entry 1 of 11, which is NOT a regression: the two
filled tracks are byte-identical in both, the paired median over the other 43 is exactly 0.00
with CI [-0.65, 1.03], and on QUALITY v1 is AHEAD (median nMSE 0.8124 vs 0.8271, gwcorr 0.6269
vs 0.6123). The cause is a missing 20 M depth cap, worth -1.09 mean combined rank at the same
model and seed. RECIPE V2 HAS A CAP AND IS UNSCORED HERE. Never say the work went backwards; do
not stamp the validation row until v2 runs on the retrained model; never mix the two scales.

### THE FIVE (D186); TWO BUILDING, ONE STOPPED
ENCSR191FOV, ENCSR269SIA, ENCSR275ICP, ENCSR921NMD, ENCSR437AYW (validation). ENCSR437AYW has built since this morning;
ENCSR921NMD (30817556) and ENCSR275ICP (30817572) run on Nibi, the latter measured in parallel
by 30819446. Plan against 2026-12-27. ENCSR269SIA IS STOPPED (D205): its run-type prediction was
false on BOTH replicates, caught before the build started, 63.5 GiB download intact. Replicate 1
mixes 191,236,492 pairs with 71,707,605 unpaired records in ONE file; replicate 2 is wholly
paired. The gap was 12 lines of our staging code, which had reached for
ANOTHER ASSAY'S rule (D206); our accessibility kit already handles mixed replicates. That rewrite
also caught a LIVE bug: a guessed mapping-quality threshold of 0 against the real 10, which
cancelled the ENCSR275ICP build 20 min in. The kit now COUNTS every fetched file before writing
and refuses on a contradiction. Both fetch builds wait only on the budget RESERVATION, which
frees when the validation pair ends; the agent resubmits them unasked. NEVER raise the limit. STILL OWED: the PI's reproduce-the-
published-track test, which EXISTS NOWHERE; `--check-refilter` is NOT it.

### NO PROCESSED COPY CAN SUBSTITUTE (D187, D193, in LOG.md)
All three clusters hold 25 bp counts for nearly every challenge accessibility experiment; none
can stand in, being BINNED, ONE replicate where we pool, and other pipelines. Use them as the
CHECK, with the organizers' tracks at /project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/.

## Seven traps found (D181, D185, D188, D191, D197, D199, D200, in LOG.md)
Each looked like coverage and was not. NO GUARD STAYS RED. Never read a capability from a
listing or one submission test; the job history is authoritative.

## THE MEASURED RATE (D194, D200, D201, in LOG.md)
The slow step is `bwa sampe`, NOT samtools merge, and it has NO threading option: the probe shows
99.4% of ONE core against four allocated. It is per replicate. Across our 11 completed builds the
36 bp rate spans 361 to 1,582 s per million pairs (76 bp: 80 to 405). The probe's 1,238 was
measured under different flags, node and library: NEVER average it with that table. Both past failures of the validation build are explained and neither
was the data: a 1-day limit for a 50-hour step, then a lost NODE at 52 h. RESUBMIT not RESIZE.

## THE HELD BUILD: ENCSR191FOV, 387,382,517 pairs in ONE 36 bp replicate
THREE OF FOUR FASTER ROUTES ARE CLOSED. Solar: same 7-day ceiling, proven three ways (D199).
Chunking: the aligner seeds its generator ONCE PER PROCESS and consumes it sequentially, so chunk
boundaries change which repeat copy every multi-mapping read lands at (D200). More cores: `bwa
sampe` has no threading option (D200). RESUME does not work today either, proven by the live build
re-running 69 min of finished work on its third attempt, but it CAN be made to work with a small
config change, now being built and PROVEN by killing a small build and showing a cache hit (D201).
PI RULING D202: AN OVERNIGHT WATCHER MAY LAUNCH IT WITHOUT WAKING HIM, AND MAY RESUBMIT A
NODE FAULT ONCE (never twice, and never anything that is not a node fault). COMMIT IT ONLY WHEN BOTH LAND: proven resume, and the live build's clean in-pipeline rate.
TWO BREAK-EVEN RATES, from the catalog (D203): the under-4.5-day
condition PASSES BELOW 1,003.7 s per million pairs; the 7-day ceiling BREAKS ABOVE 1,561.3. Of our
eleven measured rates SEVEN PASS, FOUR FAIL. Resumption is disproved at scale: 1,545 caching
records on the whole cluster, ZERO hits, and the fix is in the code but OFF and used by no run,
so it needs a build deliberately run twice. The rate arrives late 2026-12-20 at the earliest. Neither is on the critical path; the two cheap builds land first.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
