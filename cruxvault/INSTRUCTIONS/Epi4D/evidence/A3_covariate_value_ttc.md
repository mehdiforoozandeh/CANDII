# A3: covariate value, handling class, and the TTC of counterfactual views for Epi4D

Date: 2026-12-16. Inputs: A1, A2, R1, R3, R4, R5 in this folder, and the draft `cruxvault/INSTRUCTIONS/Epi4D/VISION.md`. Marks: [m] measured, [d] derived by me (arithmetic shown), [a] assumed in a plan. "job-h" is the wall hour of one 4-CPU job. "E+E" is ENCODE + EpiATLAS.

## 0. Numbers checked against the source (`git show <ref>:<path>`)

Build branch = `origin/data-acquisition/t405-epi4d-build`.

| # | number | source | result |
|---|---|---|---|
| 1 | paired-end to single-end view 0.84 job-h | build branch `cruxvault/results/t399/PILOT.md` L108 | agrees; it is per replicate, on 2 replicates, 8 CPUs |
| 2 | filter pass 0.653 / 0.806 / 0.987 job-h; other production 0.73 | same file, "Unit costs" | agrees |
| 3 | 1.49 job-h per measurement; fractions 0.281, 0.323, 0.103 | same file L124 | agrees |
| 4 | download 10.467 TB filtered, 17.156 TB unfiltered, 30.131 TB total | build branch `cruxvault/results/t405/inputs/bytes_summary.tsv` | agrees |
| 5 | 150 concurrent 4-CPU jobs, 10,000 job-h in 67 h | build branch `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/PLAN.md` L38 | agrees; it is an assumption of the plan |
| 6 | view counts: crop36 3,713; crop50 2,947; single-end view 1,787 (ENCODE 1,265, EpiATLAS 522); no-dedup 1,041; MAPQ 0 539 | build branch `DECISIONS.md` row A46, `results/t405/inputs/INPUTS.md` L50-53 | agrees; INPUTS.md still lists the crops at 5,392 each (stale, superseded by A46) |
| 7 | copier: gap closed 0.377 -> 0.018; alignment views 48% and 27% of rows; about 96% shared reads | `origin/main:cruxvault/INSTRUCTIONS/t370_recipe/analysis/views_nodedup_mapq0.md` L29-30, 48, 72, 84 | agrees |
| 8 | knob ranking (depth 3.73 / 3.01 / 2.99; antibody proxy 1.86 / 1.64; crop36 1.34 / 1.97; MAPQ 0 0.45 / 1.03; paired-end 1.87 / 0.35 / 0.87; no-dedup 2.57 / 0.34 / 0.89) | local `cruxvault/results/t133/ranking.tsv` | agrees |
| 9 | learned read-length response 0.54-0.84 of the physical 2.05x; run-type flag alone 0.99-1.07 | `origin/main:cruxvault/results/t390/blind_diag/cause/output_covariates.md` L24-36 | agrees |
| 10 | prompt test: run type 2/8, dedup 0/8, MAPQ 1/8, read length 7/8 | `origin/main:cruxvault/results/t370/recal_study/covariate_prompt_methyl.md` (counted from the table) | agrees |

Mismatches and corrections found:

1. A1 reported "8 targets vs 16 in the finding" as unresolved. It is resolved. A second file, `covariate_prompt_acetyl.md`, holds 8 more targets. Over 16 targets: depth up 16/16, depth down 16/16, read length 12/16, run type 4/16, MAPQ 2/16, dedup 1/16, unknown antibody 0/15, unknown lab 1/16.
2. The budget formula multiplies 0.84 job-h by the paired-end share per measurement. The 0.84 is per replicate. The single-end view cost is an undercount for measurements with 2 or more paired-end replicates. Replicates per measurement: not measured.
3. The read-length factor (L+24)/G belongs to overlap counting, i.e. a read adds 1 to every 25 bp bin it touches (`output_covariates.md` L24). Epi4D counts a fragment pileup at the bin centre. Under that rule, coverage per read did not change with a crop: ratio 0.997 to 1.007 (`origin/main:cruxvault/results/t412/covstudy/COVSTUDY.md` L45). The factor is therefore not needed for E+E in Epi4D. It is needed for ChIP-Atlas, where the extension equals the read length L.
4. The knob ranking does not state its counting rule. Its crop effect (1.34 / 1.97 log2) can contain the overlap-counting factor. Not checked.

## 1. Value table

**Rule for "value".** Value is the expected gain on the time-split test from doing more than the current recipe does. It is the product of three terms: (a) the effect on the signal, (b) the shift between train and test, (c) the share of the effect that the current recipe gets wrong. High = all three are large for at least one assay class. Medium = two are large, or all three are large in a small part of the genome or of the data. Low = the shift is near zero, or the recipe already responds correctly. ChIP-Atlas is rated in its own column, because its shift differs.

Effect sizes: |log2| change of the mean count in the top-1% bins at the strongest level, counts space, as DNase / narrow marks / broad marks (7 tracks, exploratory) [m].

| covariate | effect on the signal | shift, E+E train -> test (capped, 2018-07-12) | shift in ChIP-Atlas | current recipe responds correctly? | value |
|---|---|---|---|---|---|
| depth | 3.73 / 3.01 / 2.99 at 8x thinning; largest knob | median 38.7 M -> 85.1 M reads (2.2x); test lies above most of train | flat at 32-39 M; 9% of ChIP-seq below 3.75 M; 15-19% are 4x or more shallower than typical | yes: 16/16 both directions, total ratio 1.99-2.03; linear over 64x; the fixed offset does it, the learned path is near inert | **Low for more data, high as a rule.** The effect and the shift are the largest, and the fixed offset already follows them. |
| run type with single-end duplicate removal (one mechanism) | paired-end arm 1.87 / 0.35 / 0.87; measured single-end/paired-end peak ratio 0.53 H3K4me3, 0.42 DNase-seq, 0.81 H3K27ac, 0.91-1.01 other marks | paired-end 18.8% -> 71.6% (74.5% in the final test window); the largest shift | paired-end share rose from about 25% (2015) to 73% (2024) | no: 4/16; the flag moves the total by 0.96-1.07 against the 1.5x required; learned heads reproduce 0-28% | **High.** All three terms are large, for DNase-seq, H3K4me3 and H3K27ac. For the other marks the effect is near zero. |
| read length | under Epi4D counting: 0 on coverage per read; single-end 36 vs 76 bp loses 0.53-0.99 log in the least mappable 10% of bins (n=8); paired-end crops about 0 (n=4) | reads of 36 bp or less: 40.9% -> 0.4% | histone median 52 bp; extension = L, so L sets the mass of the track | partly: direction 12/16; magnitude 0.54-0.84 of physical, measured under overlap counting | **Medium for E+E.** The shift is large, the effect is limited to low-mappability bins of single-end data. **High for ChIP-Atlas**, by a fixed rule. |
| duplicate removal on/off (as a switch) | 2.57 / 0.34 / 0.89 | none: every E+E track is deduplicated | none: all deduplicated (`samtools rmdup`) | no: 1/16; it lowers the NB size and leaves the total | **Low** as a switch. Its value is inside the run-type row. |
| MAPQ filter | 0.45 narrow / 1.03 broad; +1.0 to +7.0 log in low-mappability strata | none in E+E | total: every ChIP-Atlas track keeps MAPQ 0 reads | no: 2/16; it moves counts between regions (shape r 0.77-0.96) | **Low for E+E, high for ChIP-Atlas.** |
| fragment length / extension | 2-54% of variance in p-value space; 25 bp bins absorb +-80 bp in counts (at most 0.014 left) | not measured; single-end estimates it, paired-end knows it | extension = L in place of d; narrow targets show two lobes | not an input; untested | **Low for E+E, high for ChIP-Atlas** (part of the pipeline row). |
| antibody efficiency / library strength | control-mix proxy 1.86 narrow / 1.64 broad; highest shape change (0.53 / 0.58); 2.5-fold spread inside an assay; one number per library lifts raw R2 0.145 -> 0.249 | not measured for Epi4D; in the challenge data the median height differed by assay (H3K4me3 1.43 vs 0.89); no fitted slope transferred in 5 tests | not measured | no: only a categorical antibody id; unknown antibody 0/15; strength as a model input was tested and not adopted | **High effect, low value for views.** No recorded covariate predicts it, so a view cannot be prompted at test time. |
| pipeline and aligner | ENCODE vs EpiATLAS on the same reads: R2 0.94; ENCODE3 vs ENCODE4 changes p-values only | small: train 66% ENCODE, test 95% ENCODE | the ChIP-Atlas bigWig is a pipeline of its own: Bowtie2, MAPQ 0, `rmdup`, extension L, mates counted apart | untested (learned embedding) | **Low for E+E, high for ChIP-Atlas.** |
| lab / platform | lab SD 0.24 between experiments; 35% of the strength variance is between labs; lab adds nothing to the mean | not measured; new labs after the cutoff map to the "unknown" id | 376 new studies after the cutoff | partly: other lab 6/9, other platform 15/16; unknown lab 1/16 | **Low.** The effect goes through strength, and no data can teach an unseen lab. |

## 2. Handling class per covariate

Classes: (D) a fixed rule in the architecture or the counting convention; (C) counterfactual training data; (N) neither, a per-library estimate.

| covariate | class | rule or view | evidence, and where it is thin |
|---|---|---|---|
| depth | D, built | offset s = 2^(log2 depth - 24) on the input and on the mean | 16/16; 0.98-1.00 of depth changes captured. Thin: above the training range, rendering at the library's own depth lost 0.038 to rendering at typical depth; thinning cannot make deeper libraries; a simulation of 4-16x deeper libraries failed. Building cost: 0. |
| run type + single-end dedup | D in part, C, N in part | D: kept fraction (1 - e^-rho)/rho on the predicted distribution. C: paired-end to single-end view at full depth, with single-end duplicate removal. N: a PCR duplication factor per library | D reproduces 98% of the H3K4me3 effect from true counts, and 51% (H3K4me3) / 0% (DNase-seq) inside the small model, because the network predicts peaks at 1/2 to 1/6 height. The formulas tie or lose to a learned head on accuracy on fresh data. C: 20 experiments with a single-end view moved peaks x0.96-1.10 against x1.5; those views had rho 0.03-0.6 against 4-7 in the test libraries. Up-weighted to 2/5 of the windows, the contrast was learned on those libraries only. Conflict: 31 natural pairs showed no detectable run-type effect. |
| read length | D | E+E: the counting rule removes the mass factor [m]. Residual: a mappability track at read length L as a fixed input or mask (the crop view itself is planned as a Umap rule, build decision A31). ChIP-Atlas: rescale by d/L | Thin: the mappability rule inside the model is untested. In the overlap-count model, the factor (L+24)/25 alone matched views + covariates on 36 bp crops (+0.407 non-peak) and lowered counts R2 by 0.062. Building cost: one Umap track per read length, small. |
| duplicate removal switch | D by convention | store deduplicated counts everywhere; optionally store both (supervisor's request D6) | deduplicate-then-invert restored H3K4me3 peak density 0.76 -> 0.93 and failed for DNase-seq (0.69 -> 0.76). |
| MAPQ filter | D by mask for ChIP-Atlas; C if taught | mask low-mappability bins of ChIP-Atlas tracks; or the MAPQ 0 view | no formula exists. Views + covariates gave +0.077 on MAPQ 0 targets, and the same views made the U-Net copy its input. |
| fragment length | D | fixed extension in the counting rule; ChIP-Atlas: d/L rescale, which restores mass and not shape | the ChIP-Atlas recipe check decides. Not measured. |
| library strength | N | one strength number per library from its own reads, or the control-mix view if strength becomes a model input | control-mix views are cheap, and the model has no input that carries strength at test time. |
| pipeline (ChIP-Atlas bigWig) | D + C from natural pairs | D: de-normalize by N/1e6, sample at 25i+12, rescale, mask. C: the 9,980 experiments that exist in both ENCODE and ChIP-Atlas are same-read pairs | no view can be built on a ChIP-Atlas bigWig except depth thinning, and that thinning is approximate, because the file holds a pileup and no reads. |
| lab / platform | N | none; category dropout is an option | unknown category does not lower the model's confidence. |

## 3. TTC of the class-C covariates rated high or medium

Counts apply to the 5,392 measurements of the build. Only train rows (3,773 of 5,140 dated, 73%) need views for training; views of later rows serve evaluation only.

| view (covariate) | applies to | job-h per measurement | total job-h | extra download | wall time at 150 jobs [a] | agent effort | training side |
|---|---|---|---|---|---|---|---|
| paired-end to single-end (run type) | 1,787 [m]; in train about 0.188 x 3,773 = 709 [d] | 0.84 per replicate [m, n=2] | 1,787 x 0.84 = 1,501 [d]; train only 709 x 0.84 = 596 [d] | unfiltered paired-end BAMs for 1,265 ENCODE rows; at 6.1 GB mean, at least 7.7 TB [d]; exact share of the 17.156 TB: not measured | 1,501 / 150 = 10 h; download 7.7 TB at 150-190 MB/s [m] = 11-14 h | medium: the emulation gate on 49 reference rows has never run; pipeline code exists | adds pairs, not rows of new biology; needs source and target from disjoint read halves; rho must reach test levels, so no depth cap before the view |
| crop 36 / 50 (read length) | 3,713 + 2,947 = 6,660 view builds [m] | not measured; plan bound 1 or less [a] | not measured; bound 6,660 [a] | 0 (needs a Umap track) | bound 44 h | medium to large: gate on 83 reference rows never ran; cost never measured | copies 100% of the kept reads from the source, so the copier risk applies |
| MAPQ 0 (ChIP-Atlas pipeline) | 539 planned [m]; all 5,392 is possible | 1.108 [m] | 539 x 1.108 = 597 [d]; all rows 5,975 [d] | unfiltered BAM for each row; all rows: not measured, above the current 17 TB | 4 h; all rows 40 h | small for the sample; large for all rows | made the U-Net copy (about 96% shared reads); needs disjoint halves |
| ChIP-Atlas natural pairs (pipeline) | up to 9,980 linked experiments; the count inside our scope: not measured | under 0.1 core-h [m, one file] | under 250 [d] | 9,980 x 0.12 GB = 1.2 TB [d] | hours | small to medium: it rides on the recipe check | pairs share reads; same sampling rule |
| control mix 25 / 50% (strength) | 4,097 [m] | 0.07 [m, n=16] | 287 [d] | 0 | 2 h | small | useful only if strength becomes an input |
| for reference: depth 50/25/10 | 5,392 | 0.052 [m] | 280 [d] | 0 | 2 h | built | class D already; kept for denoising and for ChIP-Atlas |
| for reference: read halves | 5,392 | 0.075 [m] | 404 [d] | 0 | 3 h | built | required by every other view to stop the copier |

ChIP-Atlas: no reads exist, so no run-type, crop, MAPQ or dedup view can be built there. Each of those covariates must be handled on ChIP-Atlas by a fixed rule, by the mask, or by transfer from E+E views through the covariate columns.

## 4. Packages

Compute is the increment over the base build (base about 0.55 job-h per measurement plus source filters; total plan 8,080-8,450 job-h [m, d]).

| | package 1 (recommended): rules first, one taught switch | package 2: the view list of 2026-12-04 | package 3: rules only |
|---|---|---|---|
| views | read halves, depth 50/25/10, paired-end to single-end at full depth, control mix, ChIP-Atlas natural pairs | package 1 + crop 36/50 + no-dedup (1,041) + MAPQ 0 (539) | read halves, depth 50/25/10 |
| teaches | run type with single-end saturation; the ChIP-Atlas pipeline; denoising across depth | the same + read length + MAPQ + dedup switch | depth only |
| left to fixed rules | depth offset; read length by the counting rule and a mappability input; MAPQ by a mask on ChIP-Atlas; extension by the recipe | depth offset only | everything: saturation formula, mappability input, mask |
| extra compute | 404 + 280 + 1,501 + 287 + under 250 = about 2,700 job-h [d] | 2,700 + 949 + 597 + crops (not measured, bound 6,660) = 4,250 to 10,900 job-h [d] | 684 job-h [d] |
| extra download | at least 7.7 TB + 1.2 TB [d] | up to the full 17.156 TB unfiltered [m] | 0 beyond the base sources |
| wall time [a] | about 18 h compute + about 1 day download + 1 gate | 28 to 73 h compute + 3 gates | about 5 h |
| main risk | the single-end emulation gate has never run; train has about 709 paired-end rows, so the view may be too rare without up-weighting | the alignment views share about 96% of reads and made the model copy; 2 more gates before any build | the saturation formula reproduced 0% for DNase-seq inside the small model and needs a per-library PCR factor |

Reason for package 1: the single-end duplicate saturation is the only covariate with a large effect, a large shift and a wrong model response, and no fixed rule reproduces it inside the model.

**Second line of reasoning (what the test set demands).** The final test window is 74.5% paired-end, 0.3% short reads, median 81.8 M reads and 98% ENCODE (972 of 994). (1) It demands unsaturated paired-end targets from a train set that is 81% single-end: only the paired-end to single-end view ties the flag to the effect inside one library. (2) It holds almost no short reads, and paired-end crops showed no effect, so a crop view teaches a contrast the test does not ask for. (3) It holds no MAPQ 0 and no undeduplicated track, so those two views serve only ChIP-Atlas, where natural pairs do the same at 1.2 TB and no filter pass. (4) It is deeper than train; thinning cannot reach upward, and the offset already extrapolates linearly. Both lines give package 1. They also agree on its weak point: the view exists for about 19% of train rows, and the effect lives in 3 of 15 assays.

**Cheapest test of "weight or presence".** Existing data: the `eic_v1` training rows (base 678, depth 936, MAPQ 0 308, no-dedup 312, single-end 38, crop 56). Hold the data fixed and change only the sampling share of one view: 3 shares (for example 2%, 10%, 30% of sampled pairs) x 3 seeds = 9 small-model trainings on the pilot chromosomes, scored on the prompt test and on the correction-only term for that view. New data: none. GPU-hours per training: not stated in the evidence files. Evidence in hand points both ways: (1) the synthetic-data share sweep was flat from 0.10 to 0.39 (+0.034, +0.035, +0.032); (2) the copy harm grew with share (gap closed 0.377 at 0%, 0.272 at 27%, 0.018 at 48%); (3) the single-end view at 20 experiments did not teach the contrast, and at 2/5 of the windows it did, on those libraries only.
