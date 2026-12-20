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
Recipe v1 placed 2 of 11 and our earlier entry 1 of 11: NOT a regression. The two filled tracks
are byte-identical in both, the paired median over the other 43 is exactly 0.00 (CI -0.65 to
1.03), and on QUALITY v1 is AHEAD (median nMSE 0.8124 vs 0.8271, gwcorr 0.6269 vs 0.6123). The
cause is a missing 20 M depth cap, worth -1.09 mean combined rank at the same model and seed.
RECIPE V2 HAS A CAP AND IS UNSCORED HERE. Never say the work went backwards; do not stamp the
validation row until v2 runs on the retrained model; never mix the two scales.

### THE FIVE (D186); ONE BUILT, ONE BUILDING, TWO ON HEADROOM, ONE HELD
ENCSR437AYW built this morning; ENCSR921NMD (30817556) runs. ENCSR275ICP and ENCSR269SIA are
restaged and wait only on the budget RESERVATION, which frees when the validation pair ends; the
agent resubmits them unasked. NEVER raise the limit. Both their run types were PREDICTED and both
predictions FALSE (D205): one replicate mixes 191,236,492 pairs with 71,707,605 unpaired records
in ONE file. The gap was 12 lines of our staging code reaching for ANOTHER ASSAY'S rule (D206);
that rewrite also caught a LIVE guessed mapping-quality threshold of 0 against the real 10. The
kit now COUNTS every fetched file before writing. STILL OWED: the PI's reproduce-the-published-
track test, which EXISTS NOWHERE; `--check-refilter` is NOT it.

### NO PROCESSED COPY CAN SUBSTITUTE (D187, D193, in LOG.md)
All three clusters hold 25 bp counts for nearly every challenge accessibility experiment; none
can stand in, being BINNED, ONE replicate where we pool, and other pipelines. Use them as the
CHECK, against the organizers' tracks at /project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/.

## Nine traps found (D181 D185 D188 D191 D197 D199 D200 D205 D216, in LOG.md)
Each looked like coverage and was not. NO GUARD STAYS RED. Never read a capability from a
listing or one submission test; the job history is authoritative. COUNT, never predict: a paired
fraction strictly between 0 and 1 means MIXED, never paired with noise (D218). Take a decision
number from the MAXIMUM across the register AND every rotated part (D216).

## THE MEASURED RATE (D194, D200, D201, D203, in LOG.md)
The slow step is `bwa sampe`, NOT samtools merge, with NO threading option: 99.5% of ONE core
against four allocated, writing 313 KB/s. IT IS PER REPLICATE, so the LARGEST REPLICATE decides
whether a job fits, never the total (my error, D206). Across 11 builds the 36 bp rate spans 361
to 1,582 s per million pairs. The probe's 1,238 used other flags, node and library: never
average it in. The live build measured 1,485.4, SECOND-WORST of five comparable builds.

## THE HELD BUILD: ENCSR191FOV, 387,382,517 pairs in ONE 36 bp replicate
IT IS A TRAINING EXPERIMENT (D208), one of 34, NOT the validation one: it touches neither the
entry rule nor the headline count. We routed it all day as if the dataset depended on it.
ALL FOUR FASTER ROUTES CLOSED (D199, D200, D201). RESUMPTION IS NOW PROVED ON DISK (D207): a
build killed by its time limit resumed and reused exactly the 8 calls it had finished, the
aligner among them; a completed one hit 15 of 15. Behind a switch, OFF by default, live builds
untouched. File count a non-issue, a resubmission nearly free (hits soft-link), but a first run
parks 400-500 GB and its I/O on the shared filesystem, UNMEASURED.
THE RATE IS MEASURED, NOT WAITED FOR: 1,485.4 s per million pairs over five consecutive batches,
spread 1,423 to 1,549. NEAR THE BAD END of our 361-to-1,582 range: it removes the hope. That is
6.66 days of alignment alone and about 169 h overall AGAINST A 168 H CEILING, so D202(A)'s
second condition FAILS and the build STAYS HELD. A KILL MID-CALL LOSES THE WHOLE CALL, MEASURED (D217), so the
alignment must finish in ONE reservation and the split is THREE jobs, not two. One reservation
misses by ~40 min (3.09 + 159.83 + 5.74 = 168.66 h against 168). The middle job's margin is 7.7 h,
4.8%, against within-run variation ALREADY AT 4.3%. The failure is DETERMINISTIC: too slow fails
identically every time, resumption cannot help, each attempt costs ~2,600 CPU-h and buys nothing.
A ONE-HOUR PROBE on its OWN reads with the pipeline's flags decides it. THRESHOLD SET BEFORE THE
RESULT: under 1,400 s per million the route is reasonable, near 1,500 or above it is DEAD. The
shared-filesystem worry is RETIRED: the aligner is 99.5% of one core and writes 313 KB/s.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
