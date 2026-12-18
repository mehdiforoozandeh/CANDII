# Zero-shot baseline of miniCANDI: whole cell types left out of training

Date: 2026-12-18. Branch `exp/t434-lead-xcell-zeroshot`. **Status: interim.** The training run
and the jobs behind it are queued or running on Fir. This file holds the setup, the checks that
are complete, and the plan for the numbers. No zero-shot number exists yet.

Terms. **Zero-shot** means prediction for a cell type that was never in training, with no
gradient step. A **core** is the model's predicted read density relative to a uniform library,
before read processing. **Rendering** turns a core into a signal track at a stated processing
(run type, read depth, removal of duplicate reads). The **ridge** is the per-library linear
regression, with a penalty on large weights, that the recipe blends with the model. The **model
share** is the model's weight in that blend. The **shape-only blend** keeps the rank order of the
blend and takes every value from the model.

## 1. The answer

Not available yet. The first true zero-shot numbers of miniCANDI will come from the jobs of
section 7.

## 2. What was built and verified

**The left-out cell types** (confirmed on the measurement table
`/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv` and on the calibration
lead's library table; `lists/libs_zs.tsv`):

| Cell type | Training libraries left out | Paired-end or mixed |
|---|---|---|
| NCI-H929 | 7 | 6 (4 paired-end, 2 mixed) |
| trophoblast cell | 18 | 0 |
| DND-41 | 9 | 0 |
| K562 | 10 | 0 |
| Total | 44 | 6 |

The design's count of 44 holds. KMS-11 stays in training.

**The meaning of "left out".** Every training row of the four cell types changed its role to
validation in a copy of the tables: 409 rows (`zs0_rows.tsv`, `zs0_check.tsv`). This covers the
44 libraries in every view, one K562 DNase-seq row that has no base view, and the control
experiments of the four cell types. The cross-cell average input was rebuilt from the new tables.
The configuration equals the run record of the scored run in every key except the path of the
average file and one comment key.

**Verification that no left-out library is a training row** (three routes):

1. The built table holds 0 training rows of the four cell types (`zs_tables.py` asserts it;
   `zs0_check.tsv`).
2. The role check of the average build reports 0 bad ids in 34 assay groups
   (`rolecheck_zs0.tsv`).
3. The training code's own dataset class, opened on the new tables in training mode
   (`zs_verify.py`, result `verify_zs0.json`): 0 readable rows of the four cell types, 0 of their
   tracks among the 255 training tracks, 0 of their members among the 255 members of the average,
   and 0 draws of a left-out cell type in 20,000 draws of the training sampler. 48 training cell
   types remain.

The check of the training log (the run record names the new tables and their hash
`00b842be...a758c4`) waits for the end of training.

**Two libraries test a new assay, which is a different question.** After the holdout, no
training cell type holds H3F3A (NCI-H929 only) or H4K12ac (trophoblast cell only). The zero-shot
model never trains these two output tracks, and the ridge has no fit cell type for them. They
will be reported apart. Arm comparisons use the other 42 libraries.

**What the ridge reads** (`zs_ridge_prep.py`, one table and one member list per library). For
the target library of assay a in cell type c: (1) as features, the other libraries of c (base
views, the control included), each with its 21-bin mean; the cross-cell average of a over the
remaining 47 training cell types; assay a in up to 5 nearest of those cell types. (2) As fit
targets, assay a in up to 5 of the remaining 47 training cell types, with the same features built
for each fit cell type. The rows of the three other left-out cell types and of the target library
are marked unreadable, and the ridge code refuses unreadable rows. So no left-out cell type is a
fit cell type, a nearest cell type, or a member of the average. The fit uses chr8 and chr21.
42 ridges are fitted; 2 could not be fitted (the two new assays).

**Data fault check.** The H3K4me3 training library of KMS-11 (paired-end) has an empty count
track on chr8 and is below 0.2 of its own mean on 18 chromosomes (sibling scan, Fir
`/scratch/mforooz/t434/leads/xcell-blendfix/scan.tsv`). KMS-11 is not left out. The library is
therefore a training target, an average member and a possible ridge fit cell type in every arm
and every baseline alike. No library of the four left-out cell types has a chromosome below 0.2.
H3K4me3 results on chr8 will carry this caveat.

**The scoring path was tested on one existing core** (the library-fold model, H3K4me1 in
NCI-H929, paired-end): against the official track the correlation was 0.543 and the best slope
0.151; against the track built from the same library's observed counts with the rendering's own
conversion the correlation was 0.529 and the best slope 0.179 (Fir
`/scratch/mforooz/t434/leads/xcell-zeroshot/scores/smoke_official`, `.../smoke_counts`). The two
truths agree, so the count-built truth is usable for the two views of the same reads.

## 3. The comparisons that will be reported

All on chr8 and chr21 (7.67 million bins), window step 512 bins, rendered at each library's
recorded processing, mixed control, no ceiling, no shrinkage. Measures: correlation, best slope,
squared error over variance. Every difference is paired by library; the standard error is over
libraries. The rules of the design (section 3.1) are copied unchanged in `DECISIONS.md`.

- **Yardstick Z.** On the left-out libraries, each predicted from the other libraries of its
  cell type: the model alone; the ridge alone; the blend at model shares 0.625 and 0.25; the
  shape-only blend at both shares. Statistic: arm minus model alone, same libraries.
- **Zero-shot cost.** 9 of the 44 libraries were also left out by the library fold. On these 9,
  with the same inputs and bins: the zero-shot model (cell type never seen) against the
  library-fold model (cell type seen, library not seen) and against the full model, seed 0
  (library fitted). The first comparison isolates the cell type. The comparison with the full
  model on all 44 libraries and with three seeds does not fit the cap.
- **Yardstick P.** The 6 paired-end or mixed NCI-H929 libraries, each in two views of the same
  reads: the paired-end view rendered at paired-end processing against its own counts, and the
  single-end view rendered at single-end processing against its own counts. Statistic:
  paired-end minus single-end, in correlation and in log best slope, for the model and for each
  blend.

## 4. Proposal

None yet.

## 5. Next steps

1. Collect the scores and write the tables (`zs_analyze.py`), about 1 hour of work after the
   last job ends. No compute.
2. If the cap is raised: the full model on all 44 libraries with three seeds (about 60 CPU-h),
   and the 9 validation experiments of the four cell types under the zero-shot model, which
   would tie the zero-shot numbers to the validation board (about 5 CPU-h).

## 6. Not determined

Everything in section 3. Also: chr1 is not scored (the cap); the eight measures of the frozen
scorer are not computed; the rendering's class-average control still includes the controls of
the other three left-out cell types (it is a fixed file of the recipe, the same in every arm).

## 7. Jobs

`JOBS.tsv` holds every job. Reserved: 137.3 of 140 CPU-h. Files on Fir are under
`/scratch/mforooz/t434/leads/xcell-zeroshot/` only.

**TL;DR:** The zero-shot training run of the unchanged model is running on Fir with NCI-H929,
trophoblast cell, DND-41 and K562 left out (44 libraries, 409 table rows, the controls
included), and three independent checks show that no library of these cell types can reach
training. Prediction, the ridge and scoring are chained behind it. No zero-shot number exists
yet; the tables will follow when the jobs end.
