# Results of the two approved experiments (2026-12-18)

No model was trained. No blind data was read. All numbers are on the pilot chromosomes (chromosomes
1, 8 and 21) and come from the files named in each section. The model is the three-seed mean of
the frozen recipe. "The ridge" is the neighbor-cell regression that the frozen recipe blends with
the model. "Model share" is the weight of the model in that blend (frozen: 0.625; candidate: 0.25).
"Best slope" is the multiplier of a prediction that fits the truth best; a value above 1 means the
prediction is too low. SE is the standard error over experiments.

## 0. What was found, in five lines

1. **The ridge fails the processing rule that was written in advance.** On 16 paired-end or mixed
   training libraries the ridge fits the single-end view of the same reads better than the
   paired-end view (correlation 0.633 against 0.539; difference -0.094, SE 0.025), and its height
   error differs by a factor of 1.31 between the two views (limit 1.25).
2. **The height failure is in the accessibility assays.** The factor is 1.89 for the 5 accessibility
   libraries (5 of 5 in the same direction) and 1.11 for the 11 histone libraries (inside the limit).
3. **The processing of the ridge's inputs is a minor cause.** Replacing the paired-end inputs by their
   single-end views did not raise the correlation (+0.003, SE 0.004, against the single-end view).
4. **The shape-only blend keeps about 40% of the blend's gain on the validation board.** Projected
   board mean over 45 experiments (lower is better): model alone 0.2957; shape-only blend 0.2839
   (model share 0.625) and 0.2781 (0.25); unchanged blend 0.2654 and 0.2554. The best published
   entry is at about 0.269, so the shape-only blend does not rank first on the mean.
5. **The earlier evidence from the paired-end validation experiment was confounded by a data fault.**
   The stored ridge of both KMS-11 validation experiments read a defective H3K4me3 library that has
   reads on 4 chromosomes only. After a refit without it, the blend no longer lowers the
   correlation of the paired-end experiment (+0.010), but it still makes the prediction too low
   (best slope 1.39 to 1.95). The shape-only blend removes that height error (best slope 0.97).

## 1. Processing test of the ridge (round 1a)

**Files:** `ptest.py`, `ptest_job.sh`, `ptest_long.tsv` (one row per library), `ptest_summary.tsv`,
`ptest_analyze.py`. On Fir: `/scratch/mforooz/t434/leads/xcell-design/ptest/<experiment>.json`.

**Method.** For each paired-end or mixed training library, the ridge was fitted as if the library
were the target. The fit never reads the target library, and the cell type of the target is left
out of every average and every fit. The prediction was rendered twice with the frozen conversion:
once at the recorded processing of the paired-end view, once at the processing of the single-end
deduplicated view of the same reads. Each rendering was compared with the observed counts of that
view, passed through the same conversion. The rules are those of DESIGN.md section 3.1 and were
logged before scoring (DECISIONS.md, entry 10).

**How many libraries can be scored.** This is the limit of the test.

| count | what |
|---|---|
| 20 | paired-end or mixed training libraries |
| 19 | after removing the defective H3K4me3 library of KMS-11 |
| 19 of 19 | single-end view file opened and read on the pilot chromosomes |
| 16 | scored: the ridge has a fit |
| 3 | no fit possible: two DNase-seq libraries are the only training track of their cell type, and H3F3A exists in no other training cell type |
| 16 of 16 | scored without a model, so no fitted model is in the result |
| 2 | could also carry a test of the blend with a model that never fitted them (3 libraries were left out of the existing fold model; one of the 3 has no ridge fit) |

The three-seed model fitted all 20 libraries. A blend or shape-only test on these libraries is
therefore possible on 2 libraries only; the sibling agent runs that test. The 16 libraries are 10
paired-end and 6 mixed; 11 histone and 5 accessibility; 10 of the 16 are in two cell types
(KMS-11 and NCI-H929). Of the 69 fit libraries the ridge used, 57 are single-end.

**Result against the rules** (`ptest_summary.tsv`).

| set | n | correlation, paired-end view | correlation, single-end view | difference (SE) | best-slope ratio, paired-end over single-end |
|---|---|---|---|---|---|
| all scored | 16 | 0.539 | 0.633 | -0.094 (0.025) | 1.31 |
| histone | 11 | 0.487 | 0.587 | -0.100 (0.029) | 1.11 |
| accessibility | 5 | 0.655 | 0.734 | -0.079 (0.054) | 1.89 |
| paired-end | 10 | 0.568 | 0.646 | -0.079 (0.035) | 1.37 |
| mixed | 6 | 0.493 | 0.611 | -0.118 (0.036) | 1.21 |

- Rule "correlation difference within 2 SE of zero": **failed** (3.7 SE).
- Rule "log best-slope difference below log 1.25": **failed** for all libraries (1.31) and for
  accessibility (1.89); **passed** for histone (1.11; the SE of the log is 0.051).
- Rule "the correlation rises by more than 2 SE when paired-end inputs become single-end views":
  **not met**. On the 10 libraries with a paired-end or mixed input, the change was +0.003
  (SE 0.004) against the single-end view and -0.022 (SE 0.012) against the paired-end view.

**Two facts that limit the reading.**
- The ridge is too low against both views: the mean best slope is 2.4 against the paired-end view
  and 1.8 against the single-end view. The larger part of the height error is therefore common to
  both views of these libraries. The part that depends on the view is the factor 1.31.
- The two views of the same reads agree only in part at 25 bp (mean correlation 0.73; 0.25 for
  H3K27me3 in KMS-11). A lower correlation against the paired-end view can come from that view
  being a different target, without any fault of the ridge. A control added after the scores were
  seen (exploratory): if the paired-end view were the single-end view plus unrelated noise, the
  expected correlation would be 0.475; the measured value is 0.539 (+0.064, SE 0.021). The
  correlation failure is therefore weak evidence. The height failure does not have this weakness.

## 2. Shape-only blend on the validation board

**Files:** `board_views.py`, `board_job.sh`, `board_scores.tsv` (the frozen scorer's measures, 43
experiments x 5 variants, per chromosome and pooled), `board_analyze.py`, `board_by_group.tsv`,
`board_per_experiment.tsv`, `board_paired.tsv`, `board_kms11.tsv`. On Fir:
`/scratch/mforooz/t434/leads/xcell-design/board/scores/<variant>/<experiment>.tsv` (215 files).

**Method.** Five variants went through one code path: the recipe's rendering with its fitted
shrinkage and no ceiling, then the frozen scorer's measures on the pilot chromosomes. The
shape-only blend takes the rank order of the blend and the value distribution of the model
(file label `qm`). The board value is projected to the genome-wide board by the method on record:
each genome-wide value of the model alone is scaled by the pilot ratio of the variant to the
model, then ranked among the ten published entries. Check of the projection: the two blends
project to 0.2654 and 0.2554; their genome-wide values are 0.2713 and 0.2557. The projection error
is therefore at most 0.006. The stored ridge was used, including its fault for KMS-11 (section 3).

**Projected board mean, lower is better** (`board_by_group.tsv`).

| set | n | model alone | blend 0.625 | shape-only 0.625 | blend 0.25 | shape-only 0.25 |
|---|---|---|---|---|---|---|
| whole board | 45 | 0.2957 | 0.2654 | 0.2839 | 0.2554 | 0.2781 |
| experiments with a model prediction | 43 | 0.2876 | 0.2558 | 0.2752 | 0.2453 | 0.2692 |
| sharp active marks | 12 | 0.2076 | 0.1729 | 0.2021 | 0.1965 | 0.2188 |
| other acetylation and H2A.Z | 11 | 0.2447 | 0.2341 | 0.2333 | 0.2205 | 0.2235 |
| broad active marks | 13 | 0.3833 | 0.3333 | 0.3590 | 0.2885 | 0.3321 |
| repressive marks | 6 | 0.3361 | 0.3056 | 0.3319 | 0.3042 | 0.3319 |
| accessibility | 1 | 0.1833 | 0.1833 | 0.1833 | 0.1917 | 0.1833 |
| cell types with more than 12 training assays | 21 | 0.3127 | 0.2460 | 0.2889 | 0.2298 | 0.2563 |
| cell types with 12 training assays or fewer | 22 | 0.2636 | 0.2652 | 0.2621 | 0.2602 | 0.2814 |
| without the two KMS-11 experiments | 41 | 0.2915 | 0.2563 | 0.2785 | 0.2366 | 0.2697 |

Mean rank among 11 entries on the 43 experiments: model 3.91, blend 0.625 3.44, shape-only 0.625
3.63, blend 0.25 3.20, shape-only 0.25 3.53.

**Reading.**
- Share of the blend's board gain that the shape-only blend keeps: 0.0118 of 0.0303 (39%) at model
  share 0.625, and 0.0176 of 0.0403 (44%) at 0.25.
- The 95% bootstrap intervals over experiments are wide. Shape-only minus model: -0.012
  [-0.035, +0.011] at 0.625 and -0.018 [-0.052, +0.013] at 0.25. Blend minus model: -0.032
  [-0.071, +0.005] and -0.042 [-0.090, +0.006]. No seed spread was measured for these variants.
- On the scorer's measures (`board_paired.tsv`), the shape-only blend gains correlation (+0.017,
  SE 0.003, at 0.625) and little squared error (log ratio -0.014, SE 0.004). The blend gains more
  squared error (-0.081, SE 0.034) with a tenfold larger spread. The height that the ridge brings
  is therefore the larger and the less stable part of the board gain.
- By mark group: shape is enough for other acetylation and H2A.Z (0.2333 against 0.2341). The
  height from the ridge carries the gain for broad active and repressive marks. At model share
  0.25 the shape-only blend is worse than the model on sharp active marks (0.2188 against 0.2076).
- By cell type: all of the gain of both forms is in cell types with more than 12 training assays.

**The paired-end validation experiment (H3K9ac in KMS-11), with the stored ridge.** Projected board
value: model 0.083 (rank 1.0); blend 0.625 0.158 (rank 1.9); shape-only 0.625 0.083 (rank 1.0);
blend 0.25 0.392 (rank 4.7); shape-only 0.25 0.183 (rank 2.2). The shape-only blend at model
share 0.625 does no harm to this experiment. Section 3 qualifies these values.

## 3. The data fault in KMS-11

**Files:** `kms11.py`, `kms11_job.sh`, `kms11_long.tsv`. Source of the fault: the sibling agent's
`scan.tsv` on Fir, and the run record of the model (`dropped_defective`).

- The H3K4me3 training library of KMS-11 (ENCSR539TKY) has reads on chromosomes 1 to 4 and is
  near empty on 18 chromosomes. It is the only such library among 312 scanned count tracks.
- The model never read it. The stored ridge did: it is a same-cell input of both KMS-11
  validation experiments (`inputs/<experiment>/assignment.tsv` of the stored ridge), and of no
  other validation experiment. Four other validation targets used KMS-11 as a fit cell; I did
  not check if the defective track entered those fits.
- Effect on the paired-end H3K9ac experiment, ridge refitted without the library (no shrinkage
  step, so the squared errors differ from section 2):

| variant | correlation, stored ridge | correlation, refitted ridge | best slope, refitted | squared error, refitted |
|---|---|---|---|---|
| model alone | 0.752 | 0.752 | 0.97 | 4.62 |
| blend 0.625 | 0.746 | 0.762 | 1.39 | 4.96 |
| blend 0.25 | 0.708 | 0.762 | 1.95 | 5.99 |
| shape-only 0.625 | 0.732 | 0.750 | 0.98 | 4.66 |
| shape-only 0.25 | 0.685 | 0.738 | 0.97 | 4.84 |
| ridge alone | 0.672 | 0.755 | 2.41 | 6.74 |

  With the stored ridge the best slope of the blend at model share 0.25 was 1.36 on chromosome 1
  and 4.3 on chromosomes 8 and 21. With the refitted ridge the three chromosomes agree (1.92 to
  2.06). The correlation loss of the blend on this experiment was the data fault. The height loss
  is not: the refitted blend is still too low by a factor of 1.4 to 1.9, and its squared error is
  7% and 30% above the model. The shape-only blend is within 1% and 5% of the model.
- The second KMS-11 validation experiment (H3K4me2, mixed) is itself in the defective list. Its
  best slope is 0.13 to 0.17 in every variant. I do not interpret it.
- **Not checked, outside my permissions:** the blend made for the blind set on Nibi. If a blind
  target is in KMS-11, its ridge may have read the same defective library.

## 4. What this means for the plan in DESIGN.md

- The ridge is not safe for processing as shipped. The measured harm is in height, it is largest
  for accessibility, and one validation experiment shows it for a paired-end histone library.
- The shape-only blend is safe on that experiment and keeps about 40% of the board gain. It does
  not reach the best published entry on the board mean. It is a floor for the in-model routes,
  with no training: a route that passes cross-cell shape into the model and lets the model set
  the height should score at 0.278 to 0.284 or better.
- The gain that the shape-only blend loses is height in broad active and repressive marks, in
  cell types with many training assays. That is the quantity the training rounds must recover
  from the model side (rounds 1b and 1c in DESIGN.md, which wait for the PI).
- Before any blend is registered, the ridge must be refitted without the defective library, on
  both boards.

## 5. Compute

| job | Fir id | tasks | state | CPU-h reserved | CPU-h used |
|---|---|---|---|---|---|
| `t434_xcell-design_board_probe` | 11609011 | 1 | completed | 0.67 | 0.17 |
| `t434_xcell-design_ptest_probe` | 11609012 | 1 | completed | 1.33 | 0.05 |
| `t434_xcell-design_board_full` | 11610261 | 8 | completed | 5.33 | 2.27 |
| `t434_xcell-design_ptest_probe2` | 11610262 | 1 | completed | 1.33 | 0.35 |
| `t434_xcell-design_ptest_full` | 11610843 | 17 | completed | 17.00 | 3.20 |
| `t434_xcell-design_kms11` | 11612320 | 1 | completed | 1.33 | 0.42 |
| total of this round | | | | 27.0 of 50 | 6.5 |

## 6. Not verified

- No genome-wide score was run. Board values are projections from three chromosomes.
- No seed spread exists for the five variants; the model is one three-seed mean.
- The projected board of the KMS-11 experiments with the refitted ridge was not scored with the
  frozen scorer.
- The "truth" of the processing test is the observed counts of each view through the frozen
  conversion. It is not a scored challenge track.
- The 5 accessibility libraries are 4 ATAC-seq and 1 DNase-seq. The factor 1.89 rests on them.
