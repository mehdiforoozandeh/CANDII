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

## THE MEASURED RATE (D194, D200, D201, D203, D225, in LOG.md)
The slow step is `bwa sampe`, NOT samtools merge, with NO threading option: 99.5% of ONE core
of four allocated, writing 313 KB/s. IT IS PER REPLICATE, so the LARGEST REPLICATE decides
whether a job fits, never the total (my error, D206). Across 11 builds the short-read rate
spans 361 to 1,582 s per million. The probe's 1,238 used other flags, node and library: never
average it in. TRIMMING CHANGES THIS RATE BY UP TO A FACTOR OF SEVEN, so an untrimmed number
and a pipeline number are different quantities (D225).

## ENCSR191FOV IS PARKED, ON A MEASUREMENT (D227)
Its own trimmed rate is 1,752.1 s per million pairs, 17% PAST a dead line FIXED IN WRITING
BEFORE ANY PROBE EXISTED, so the alignment alone is 188.5 h against a 168 h ceiling. A kill
mid-call loses the whole call (D217), so the one call that must fit in one reservation does not,
and the three-job split has nothing to split. Dead by arithmetic, not by a margin. The method
control misses 8.4% LOW and correcting by it makes the case WORSE (1,913; 205.9 h); both numbers
are on record. THE UNTRIMMED PROBE SAID 245 AND WOULD HAVE RECOMMENDED THE RUN: trimming costs
THIS library a factor of SEVEN (34.4% of reads carry adapter) and the control 2.3% (0.0%). SO
1,752 IS SPECIFIC TO THIS LIBRARY AND DOES NOT TRANSFER. The concern was UNDERSTATED, not
overblown: at 1,485.4 it would have fitted with ~8 h to spare. The dataset proceeds at 33 OF 34
accessibility training experiments; it touches neither the entry rule nor the headline count.
AN ALLOCATION WITHOUT THE CEILING IS THE PI'S ALONE, offered, not a blocker. Parking is
reversible. RESUMPTION IS UNAFFECTED: proved, behind a switch that is off, and simply unable to
rescue a call that does not fit.
PREDICTOR REFUTED (D228): readthrough does NOT predict the rate -- the highest-readthrough
experiments are the FASTEST. READ LENGTH separates cleanly and is the one usable predictor.
Something else drives the 4.4-fold spread among short-read builds and WE HAVE NOT FOUND IT.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
