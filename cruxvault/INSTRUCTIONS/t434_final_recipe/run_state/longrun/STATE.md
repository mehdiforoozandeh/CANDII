# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-20.

## Goal now
Final miniCANDI recipe on EIC validation, MOESM2, the imputation-correction-calibration board
and MOESM4. No recipe step fitted on target data (D97). Main agent and every subagent Opus 5.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind hold LIFTED (D172).

### The recipe is SETTLED and IN CODE (e6a393ae, 824fa839)
Three-seed arithmetic mean; run-type tag cap (30 M reads single-end and mixed ChIP-seq, 60 M tags
paired-end, 50 M accessibility); mean-matched blend with the neighbour-cell ridge at model share
0.25; NO SHRINKAGE. recipe_v2.json sha256 ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f,
`fits` map EMPTY, so D97 holds by construction. Deck 30 slides, verified. Training is DETERMINISTIC
at a fixed seed (byte-identical checkpoint), so arm height shifts are real. Search run was a TIE,
not adopted; the retrain runs the UNCHANGED configuration.

### THE REGRESSION DISSOLVED (D183, D185)
The organizers' all-45 statistic has been computed on EVERY board run and nobody read it. On it
recipe v1 placed 2 of 11 at 0.273889 and our earlier entry placed 1 of 11 at 0.255185, which looked
like a regression. IT IS NOT ONE. (1) The two Average-filled tracks carry BYTE-IDENTICAL rows in
both entries, so the gap lives only in the 43 that are our model. (2) Paired over those 43: v1 worse
on 18, better on 17, 8 tied, paired mean +0.186 rank places, MEDIAN EXACTLY 0.00, 95% bootstrap CI
[-0.653, +1.030] containing zero. No model regression. (3) THE CAUSE IS A MISSING DEPTH CAP. The
earlier entry carried a 20 M ChIP cap; recipe v1 carries NO cap. An earlier one-variable contrast on
the SAME model and SAME seed measured the cap alone at -1.09 mean combined rank, better on 18 and
worse on 6, moving position 2 to 1: about six times our gap and directional where ours is not.
Positions track cap status, not recency: capped 0.2394 and 0.2406 place 1, uncapped 0.2739 (v1) and
0.2893 place 2. RECIPE V2 ADDS A RUN-TYPE TAG CAP AND HAS NEVER BEEN SCORED ON VALIDATION. So the
true statement is that the final recipe is unscored on this board, not that the work went backwards.
NEVER MIX THE TWO SCALES: the earlier figures carry no Average fills and the 0.2552/0.2739 pair does.
valboard.py ALREADY headlines the organizers' all-45 number with no assay filter, so the summary
change is a run, not a change; the nine-assay macro never existed in the validation board path.

### The five missing experiments: ROUTE SETTLED, SPEND NOT APPROVED (D180)
None is lost. Two that looked absent are archived and superseded, not deleted. IDENTITY: always the
accession the challenge used, never the superseding one. THREE are fetched (same aligner, same
version, same pipeline generation, and they include the two most expensive); TWO are aligned here
(2017-2018 generation, different adapter trimming). FETCH THE UNFILTERED FILE AS SOURCE OF RECORD:
base view and BOTH counterfactual arms come from re-running our filter on it with one setting
changed, so the filtered file cannot produce the arms. Fetch the filtered one too, as a CHECK: our
regenerated filtered file against theirs is the PI's reproduce-the-published-track test at the
alignment level. Route is a STAGING STEP under the names the downstream expects, NO new workflow code.
Cost about 6,300 reserved, under 3,000 estimated; 17,900 if all five must be aligned.

### WHAT SOLAR HOLDS, unverified and possibly decisive (D184)
25 bp binned counts exist for 46 of the 47 challenge accessibility experiments at
/project/compbio-lab/<biosample>/<assay>/signal_DSF1_res25/, built Apr 2024 from the portal's
RELEASED FILTERED alignments, 23 chromosomes, no chrY or chrM, verified non-zero on chr21. Only
C02M02 (ENCSR191FOV) is absent anywhere. ALSO: /project/compbio-lab/EIC/validation_data holds all
45 validation bigwigs and training_data all 267. THE CATCH: built from FILTERED alignments, so by
D180's finding they cannot produce the arms, and they were never checked against the challenge's own
tracks. Treat as a possible shortcut for the BASE view only, never for the arms, and only after a
reproduction check. The source BAMs are deleted; .failed markers there are wrong, do not trust them.

## Running
Fir: table rebuild LANDED (2,780 rows, 0 failures, 50 min, 6.6 of 16 CPU-h, at
/scratch/mforooz/t434_rebuild/tables/eic_v1_4; accessibility training base views 16 to 30 of 34,
validation 1 to 2 of 3). Nibi: validation build 30813318 stage, 30813320 build, 30813322 signal,
chained, 7-day limit, OVER-PROVISIONED at 150 GB on both stages: its reservation is NOT a
measurement, do not kill it. Probe 30812254: partial read projects about 22 h for the merge step,
inside the limit. Agents: data ab5dcda65e3c7afbd (handed back near context limit), blind
ac697b1d864d08ba6 (the regression), Fir and Nibi sweeps still out.

## The four traps found today, all live
(1) fusion_job.sh:58 falls back to model share 0.625, the v1 value: a v2 pass would blend wrong and
say nothing. Fixed in the submitter, NOT at source. (2) The signal stage inherits the build's shape:
7 days and 150 GB for a stage that measures under an hour, 31,920 reserved across five builds.
(3) The submission script projects 7.5 h for the never-built experiment against a measured 50 h plus:
wrong by sevenfold, and every attempt built on it failed. (4) A job can exit in 69 s REPORTING
SUCCESS when a missing tool is skipped rather than fatal.

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
