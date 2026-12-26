# Fourth data gaze: EIC epigenomic tracks with RNA-seq gene expression

Date: 2026-12-25. Cluster: Solar. Branch `exp/t434-gaze4-rna`. Status of every claim: conjecture, not confirmed by an independent experiment.
Every number here is in `numbers.json` (key paths are in `leads.tsv` and in each conjecture file) or in `cell_match.tsv`, `downloads.tsv` and `JOBS.tsv`.

## Charter in brief

- Aim: method. A lead must change a design or modelling choice of miniCANDI or of the later CANDI on Epi4D.
- Data: the EIC training and validation tracks (blind tracks excluded at the read) and ENCODE RNA-seq gene quantifications for the EIC cell types that have them.
- Fairness: RNA-seq is not usable as a model input or a training target for the challenge entry. Each conjecture has a flag: (i) usable now with no RNA-seq at run time, or (ii) informs the later CANDI only.
- Discovery chromosomes: chr1 (fits), chr8 and chr21 (tests). Confirmation chromosomes: chr12 and chr17, chosen before any look and opened once, after `ATTACK.md` was committed (commit 53d25a67).
- Independent unit: the cell type (or the assay, where stated). Bins and genes are never the unit of a test.
- Full text: `CHARTER.md`.

## Cell-type match

40 of the 51 EIC cell types have matched RNA-seq: 32 on the same donor and 8 on the same biosample term only. 11 have none. 23 experiments are total RNA-seq and 17 are polyA plus RNA-seq; 18 have replicates.
265 of the 312 non-control tracks are in the 40 cell types (226 training, 39 validation in 22 cell types). The table is `cell_match.tsv`; the 60 downloaded files are in `downloads.tsv`. More in `census.md`.

## Conjectures

All five passed the predictions written in `ATTACK.md` before the confirmation chromosomes were opened. Conjectures 4 and 5 are nulls with a bound.

| n | conjecture | effect on discovery, against noise floor or baseline | n | confirmation | design choice | flag |
|---|---|---|---|---|---|---|
| 1 | [Expression adds information on a track at genes only when the cell type has no other track](conjectures/1-expression-adds-track-information-only-for-single-assay-cell-types.md) | R2 gain +0.043 [0.011, 0.076] at promoters with 0 other tracks; 0.000 with 4 or more; wrong-cell control 0.000 | 14 and 17 cell types | passed: +0.035 [0.013, 0.049]; 0.000 | RNA-seq as an input assay of the later CANDI pays only for cell types with 3 or fewer tracks | (ii) |
| 2 | [A per-experiment enrichment level at promoters is half of the pilot model's promoter error; cell-mates predict part of it](conjectures/2-promoter-enrichment-level-is-a-per-experiment-nuisance.md) | oracle rescale removes 47% [41%, 59%] of squared error; cell-mates r 0.61 against pilot 0.59; "level = 1" error 0.333 against 0.218 for the mean of the two | 26 cell types, 45 targets | passed: 52% [42%, 61%]; 0.58 against 0.64; 0.353 against 0.228 | an explicit level covariate set from the cell type's known tracks at run time; a level and pattern split of promoter error | (i) |
| 3 | [Between labs, track similarity carries no information on expression similarity](conjectures/3-track-similarity-follows-expression-only-within-a-lab.md) | Spearman 0.343 inside a lab against 0.020 between labs; the same-lab flag explains 16% of track similarity | 8 assays, 40 cell types | passed: 0.371 against 0.008; 7 of 8 assays | lab as a covariate; lab-aware cross-cell statistics and neighbor choice | (i) |
| 4 | [An evaluation on cell-specifically expressed genes ranks models the same](conjectures/4-expression-stratified-evaluation-ranks-models-the-same.md) | excess-error ratio 1.086 [1.045, 1.196]; winner changes 3 of 39; rank agreement 0.94 | 22 cell types, 39 targets | passed: 1.095; 3 of 39; 0.94 | no expression-weighted metric | (i) |
| 5 | [The oriented shape around a TSS needs no strand input](conjectures/5-oriented-gene-shape-needs-no-strand-input.md) | share of the TSS asymmetry reproduced 1.085 (pilot), 0.881 (linear); gap +0.016 [-0.012, 0.034] | 22 cell types | passed: 1.018; 0.909; gap +0.014 [-0.017, 0.036] | no strand or gene-annotation input | (i) |

## Figures

- `figs/expression_gain_by_number_of_other_tracks.png` (conjecture 1)
- `figs/pilot_error_removed_by_oracle_rescale.png`, `figs/promoter_enrichment_level_predicted_vs_true.png`, `figs/expression_identifies_the_cell_type_of_a_track.png` (conjecture 2)
- `figs/track_similarity_follows_expression_only_within_a_lab.png` (conjecture 3)
- `figs/pilot_error_against_cell_specific_expression.png` (conjecture 4)
- `figs/expression_predicted_from_tracks.png` (look 2)

## Dead leads

- Expression improves the choice of neighbor cell types when one assay is known: +0.031, p = 0.029; it failed the correction for the number of looks.
- An expression proxy computed from training tracks explains the linear baseline's residual: void, because the proxy contained the target track.
- Distal context (flanks and rings to 100 kb) carries the missing cell-specific signal: the proxy without promoter features did worse than the promoter-only proxy.
- Promoter classes (bidirectional, CpG island, long, dense, several TSSs) have a large excess error: all ratios are between 0.92 and 1.12 for the pilot model.
- The pilot model misses the 3' gradient along gene bodies: gap -0.010 [-0.035, 0.015].
- A lab-matched cross-cell average repairs the between-lab similarity or the identity ranking: no (0.028; 35.8% against 36.8%).
- The cell-specific part of expression is well readable from the tracks: skill 0.16 over the other cell types' mean; known from the literature.
- The enrichment level is set by assay, lab or sequencing depth: leave-one-out R2 of 0.04 or below; depth correlation -0.20.

## Looks

13 looks with about 2,700 tests on discovery (`leads.tsv` has the estimate per look; the counts are estimates). Bonferroni threshold on discovery: 1.9e-5. 10 predictions on confirmation, threshold 0.005.
No discovery p-value over cell types reached 1.9e-5 except the oracle-rescale share (positive in all 26 cell types; the smallest possible Wilcoxon p for 26 units is 3.0e-8). The other conjectures rest on the written predictions and their replication.

## Limits

1. One pilot model (trained on chr1, run on CPU over tiles at protein-coding loci) stands for "the model" in conjectures 2, 4 and 5. The current miniCANDI recipe was not tested.
2. The linear baseline of the third gaze was fitted on the target track. It is not a fair comparator for the enrichment level.
3. The prediction bands in `ATTACK.md` were wide. A pass means that the discovery pattern repeated, and it does not mean that the effect size is exact.
4. Lab, cell-type family and RNA-seq lab are confounded in EIC. Conjecture 3 cannot separate them.
5. All 14 single-assay tracks of conjecture 1 are DNase-seq from one lab.
6. 8 of 40 RNA-seq matches are on the biosample term only. One matched experiment is a DMSO vehicle treatment.
7. Wilcoxon p-values of ratios in `numbers.json` test against 0; ratios are judged by their interval.
8. The track index has 52 cell labels against 51 cell types in the match table; the 52nd label was not checked.
9. The literature check used the references named in the conjecture files only.

## Decisions

| decision | options | reason |
|---|---|---|
| Confirmation chromosomes chr12 and chr17 | any pair not used by earlier gazes | gene-rich, different sizes, not used for discovery by the third gaze's leads; fixed in the charter before any look |
| Expression as log2(TPM + 1) over protein-coding genes, replicates averaged | counts; all genes | TPM is comparable across total and polyA plus RNA-seq after the renormalization |
| Match ranking: same donor, untreated, no disease, same biosample, replicated, polyA plus, newer | first hit | one cell type had first matched a donor with multiple sclerosis; the disease penalty fixed it |
| One TSS per gene, chosen by the training-average H3K4me3 | 5' most TSS | 43% of chr1 genes have their strongest TSS away from the 5' most one; the choice is the same for every cell type |
| Pilot predictions on CPU over tiles at protein-coding loci | whole chromosomes; GPU | the GPUs were in use by other work; tiles cover every gene region used |
| Short jobs (45 minutes or less) and arrays of 3 to 4 tasks | long single jobs | longer jobs did not start on the node; total stayed at or under 16 CPUs except for about 8 minutes at 20 CPUs (my error, corrected) |
| Reverse-lens baseline includes the cross-cell averages of 9 assays | target assay only | a model always has them; the first version over-stated the gain |
| Expression proxy used for validation targets only | all tracks | the proxy contains the target track when the target is a training track |
| `numbers.json` split into a main file and 8 detail files | one file | the 1 MB limit per file |
| Five conjectures, two of them nulls with a bound | three positive ones only | each null closes a design idea (expression-weighted metric; strand input) |

## Reproduction

On Solar, in `/project/compbio-lab/mfa76/gaze4_rna/code`: `rna_match.py`, `expr.py`, `cache4.py`, `wins4.py`, `pred4.py` (through `pred_job.sh`), `predsum.py`, `ladsum.py`, then `a_forward.py`, `b_reverse.py`, `c_resid.py`, `d_cells.py`, `e_census.py`, `x_extra.py`, `y_gain.py`
(each with no argument for discovery and with `chr12,chr17` for confirmation), then `collect.py`. Locally: `python code/figs.py <this folder>`. All jobs are in `JOBS.tsv` (58 jobs, 19.9 CPU-hours).
The folder `/project/compbio-lab/mfa76/gaze4_rna/` holds 11 GB on disk. The third gaze's cache was read and not changed.
