# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-20.

## Goal now (G35-G39, D240)
Complete EIC dataset (all 363 tracks), processing audited against each experiment's own
metadata, verified by regenerating the challenge's published tracks, a dataset deck, THEN
train and score the four boards. No training before that. The provisional retrain is DROPPED.

## Where
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind hold LIFTED (D172). Subagents Opus
(D140). Compute limit 28,000 CPU-h in tools/t434/budget.py; NEVER raise it, PI only.

### The recipe is SETTLED and IN CODE (e6a393ae, 824fa839)
Three-seed mean; run-type tag cap; mean-matched blend with the neighbour-cell ridge at model
share 0.25; NO SHRINKAGE. recipe_v2.json `fits` map EMPTY, so D97 holds. V2 is UNSCORED.

### Dataset (D234, D237-D240)
The store's missing list was FALSE for 112 of 148 entries; the rebuilt table holds 30 of 34
digestion-assay training experiments (16 before). Gaps are filled from RELEASED ENCODE4
v3.0.0 alignments, from the named experiment (its successor only if it reproduces the published track); substitutions ship as a
documented OVERLAY, never an edit of the challenge table copy. The adrenal row comes from its NAMED experiment's 2018 ENCODE alignment (D249, reversing
the successor); the challenge used the named experiments (D245, D248). Each row uses the
fragment length published for its own alignment (D246).
A running build STOPS only after its published replacement is fetched, counted and fit (D240b).

### Work in flight
Census of every gap with its fetch source -> results/t434/eic_complete/MANIFEST_GAPS.tsv.
Fetching: one writer, the staging agent; it also judges whether the two self-builds
(validation ENCSR437AYW, ENCSR921NMD) can be replaced.
Processing audit (fragment length vs ENCODE's per-experiment value, run type, read length,
MAPQ 10, duplicates, controls, build, blacklist) -> results/t434/eic_audit/AUDIT.md.
Reproduction of the published tracks, chr21 pilot first -> results/t434/eic_verify/.
Table chain proven end to end as a one-command rerun; it reruns on the complete dataset.

### Limits on "reproduce exactly" (D240d)
Corrected blind tracks and the organizers' quantile normalisation are not public: exactness is
testable on training, validation and uncorrected blind tracks only.

## Traps (in LOG.md)
NO GUARD STAYS RED. The job history is the authority, never a listing (D185, D235: Fir's
122-day partition is refused at submission). COUNT, never predict (D218). ONE ASSERTION PER
ASSERT (D230). CHECK WHAT IS ALREADY PUBLISHED OR ON DISK BEFORE COMPUTING (D234, D237).
The aligner is single-threaded and the LARGEST REPLICATE decides fit (D206, D225).

## Budget
Limit 28,000; real spend ~7,113; committed ~27,585 because three 6,384 reservations of the
two running builds and a pending signal pass count in full until they end.
