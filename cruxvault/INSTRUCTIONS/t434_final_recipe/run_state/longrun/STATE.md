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
at a fixed seed, so arm height shifts are real. The search run was a TIE; the retrain runs the
UNCHANGED configuration.

### THE REGRESSION DISSOLVED (D183)
The organizers' all-45 statistic has been computed on EVERY board run and nobody read it. On it
recipe v1 placed 2 of 11 at 0.273889 and our earlier entry 1 of 11 at 0.255185, which looked like a
regression. It is not one. The two Average-filled tracks are BYTE-IDENTICAL in both entries. Paired
over the other 43: worse on 18, better on 17, 8 tied, paired mean +0.186 rank places, MEDIAN
EXACTLY 0.00, 95% CI [-0.653, +1.030] containing zero. THE CAUSE IS A MISSING DEPTH CAP: the
earlier entry had a 20 M ChIP cap, recipe v1 has none, and that cap alone measured -1.09 mean
combined rank on the same model and seed, six times our gap and directional where ours is not.
RECIPE V2 HAS A TAG CAP AND HAS NEVER BEEN SCORED ON VALIDATION. Stronger still (D190): v1 is
AHEAD on both quality measures, median nMSE 0.8124 against 0.8271 and median gwcorr 0.6269 against
0.6123, and loses only on a coarse discrete rank. Say the final recipe is unscored, never that the
work went backwards. Do NOT stamp the validation row until recipe v2 runs on the retrained model. NEVER MIX THE SCALES: the earlier figures carry no Average
fills and the 0.2552/0.2739 pair does. valboard.py already headlines the all-45 number with no
assay filter, so the summary change is a run, not a change.

### The five: ROUTE SETTLED, SPEND NOT APPROVED (D180, D187)
None is lost. THREE are fetched from the portal (same aligner, version and pipeline generation, and
they include the two most expensive); TWO are aligned here (2017-2018 generation, different adapter
trimming). IDENTITY: always the accession the challenge used, never the superseding one. FETCH THE
UNFILTERED FILE AS SOURCE OF RECORD, since base and both arms come from re-running our filter on it;
fetch the filtered one too, as a check. A STAGING STEP, NO new workflow code. About 6,300 reserved
and under 3,000 estimated; 17,900 if all five must be aligned.

### THE FIVE ARE NAMED (D186): C02M02 ENCSR191FOV, C15M02 ENCSR269SIA, C18M02 ENCSR275ICP,
C24M02 ENCSR921NMD, C50M02 ENCSR437AYW (validation). Confirmed independently by a sweep that was
not told the set. C18M02 may already have a paired-end track in the PI's own store (ENCFF291ZMA,
depth 263,293,552): check before aligning it. C24M02's raw reads are LIVE on Nibi scratch; C50M02's
tar now reads as on disk after a failed restore earlier today. Nibi /project is NEAR FULL.

### PROCESSED COPIES EXIST EVERYWHERE AND NONE CAN SUBSTITUTE (D184, D187)
All three clusters hold 25 bp counts for essentially every challenge accessibility experiment, and
NONE can stand in for the missing base view: they are BINNED, so they cannot produce the read-level
arms; the Fir old-store ones use ONE replicate where we pool; and they come from other pipelines.
Four of the five ARE paired-ended in the Fir old store, which confirms the real tracks exist and
were never run through our pipeline. USE THEM AS THE CHECK: with the organizers' bigwigs at
/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/ (267 + 45 + 51) they give the PI's
reproduce-the-published-track test with no download. STAGE EVERY BUILD TO SCRATCH: both project
filesystems are nearly out of FILE COUNT (Fir 4,983 K of 5,000 K), which fails as a quota error
while terabytes remain free (D188).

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

## Budget
Tool reads 17,000; I said 18,000 on the record. Used about 6,743. PI APPROVAL OUTSTANDING for the
five builds and for raising the limit; nothing is fetched, staged or submitted without it.
