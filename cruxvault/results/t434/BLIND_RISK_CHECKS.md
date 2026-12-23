# Blind-board risk checks for the candidate miniCANDI recipe

Date: 2026-12-18. No blind truth, blind score or blind core was read. Nothing ran on the blind set or on Nibi. Nothing was committed. All measurements below use validation libraries and left-out training libraries.

Terms. The **core value** is the model's predicted read density relative to the genome mean. The **model share** is the weight of the model in the log-space blend with the neighbor-cell ridge regression. The **shrinkage factor** multiplies the deviation of the rendered track from its own mean. The **best slope** of an experiment is the least-squares multiplier of the rendered track's deviation that fits the official track's deviation (covariance over the variance of the rendering), before any shrinkage. A best slope below the shrinkage factor in use means the shipped track is still too tall (it over-shoots). A best slope above the factor means the shipped track is too short (it under-shoots). The **challenge blacklist** is the organizers' own file of 38 regions (17,040 bp). The **ENCODE version 2 blacklist** has 636 regions (227 Mb).

Sources of the new numbers: `cruxvault/results/t434/BLIND_RISK_CHECKS.summary.tsv` (written by the Fir job `t434_blindrisk_full`, script `fir:/scratch/mforooz/t434/leads/blindrisk/code/blindrisk.py`, per-experiment files `fir:/scratch/mforooz/t434/leads/blindrisk/full/*.json`). The job used the frozen kit `fir:/project/def-maxwl/mforooz/onion_kit/T434C30` (the recipe's own `render`, `blend_v`, `ridge_core`), the three-seed mean cores in `fir:/scratch/mforooz/t434/cores/base_mm_nd_trainonly/`, the ridge predictions in `fir:/scratch/mforooz/t434/valboard/cores_late/_ridge/`, and the validation truth cache of the frozen scorer. All 23 scored chromosomes were used.

## 1. Blacklist and number of ranked measures

**Blacklist.** The frozen scorer deletes the challenge blacklist, not the ENCODE version 2 blacklist.
- `tools/onion_eval/eic_score.py` lines 185 to 189 pin the file `hg38.blacklist.bed.gz`. Lines 222 to 229 turn it into bin ids. Lines 231 to 235 delete those bins. Lines 446 to 458 apply the deletion to every prediction.
- `src/candi/bench/annotations.py` lines 43 to 44 and 54 pin its sha256 and its 38 lines. Lines 161 to 173 state that it is the organizers' 38-region file and that it is not the ENCODE list.
- The recipe computes its shrinkage mean on the same bins: `tools/t434/recipe.py` lines 501 to 506 and 622 to 624, through `tools/t406/common.py` lines 105 to 113.
- Second method: I counted the file. It has 38 lines and covers 17,040 bp. Its sha256 equals the pin. The frozen scorer copy on Fir (`/scratch/mforooz/t399/entry/code/src/candi/bench/assets/hg38.blacklist.bed.gz`) has the same sha256.
- Consequence: 6.4% of the scored bins lie inside the ENCODE version 2 blacklist and are scored. Max's later advice (mask the ENCODE version 2 blacklist) is not part of our scorer and is not part of the organizers' statistic.

**Measures.** The blind collect ranks nine measures.
- `cruxvault/results/t434/blind1/blind_job.sh` lines 92 to 96 run `score_ext.py collect --board blind` and then `tools/t399/board_stats.py`.
- `tools/t399/board_stats.py` line 41 calls `E.global_ranks(rows + mine)` with no measure list. The default is `MEASURES9` (`tools/onion_eval/eic_score.py` lines 94 to 95 and 711). The per-experiment rank in `tools/eic_entry/score_entry.py` line 322 also uses the default nine (`combined_ranks`, `eic_score.py` line 698).
- The eight-measure rule exists only on the validation board (`score_entry.py` line 107, used at lines 392 and 403).
- Second method: the frozen scorer copy on Fir has the same two definitions at the same lines.

**Is it the organizers' statistic?** Yes, as far as the stored evidence goes.
- Rule (`eic_score.py` lines 698 to 749): per experiment and resample, each entry gets the rank of the sum over nine measures of log(rank / (n + 1)). That rank is divided by n + 1 and capped at 0.5. A missing experiment counts 0.5. Entries are ranked per resample on the sum. The position sorts on the second-best of the ten resample ranks, then on the mean capped rank.
- Evidence on record: `cruxvault/results/t390/moesm2/MOESM2.md` lines 38 to 41 and `checks.tsv` line 23. The scorer reproduced the published 2019 values to 1.9e-8 on seven measures, and the stored check reports identical ranks.
- Caution: Max quotes the mean capped rank (0.197). Our `board_stats.tsv` position sorts first on the second-best resample rank. Both columns are in `board_stats.tsv`; compare like with like.

## 2. Towers in the core value

**ATAC-seq cannot be measured from existing stores.** No ATAC-seq core of a non-blind library exists under `/scratch/mforooz/t434/`. The tables hold four pooled ATAC-seq libraries, all training, all paired-end (`fir:/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv`). No validation experiment is ATAC-seq. I used the three validation DNase-seq experiments and the three validation H3K27me3 experiments.

**No tower exists in any measured library.** Three-seed mean core, model alone, 121.2 million bins per experiment:

| Assay | Experiment | Max | 99.999th percentile | Bins above 640 | Bins above 100 | Bins above 5 (in ENCODE version 2 blacklist) |
|---|---|---|---|---|---|---|
| DNase-seq | ENCSR080PZL | 90.4 | 41.0 | 0 | 0 | 2,676,392 (15,052) |
| DNase-seq | second validation experiment | 112.5 | 45.7 | 0 | 13, all in both blacklists | 3,135,760 (19,955) |
| DNase-seq | third validation experiment | 91.3 | 41.1 | 0 | 0 | 2,889,899 (13,674) |
| H3K27me3 | ENCSR241JLU | 25.8 | 8.6 | 0 | 0 | 99,742 (1,558) |
| H3K27me3 | ENCSR000DQU | 25.1 | 10.0 | 0 | 0 | 123,071 (1,408) |
| H3K27me3 | ENCSR000EWB | 29.8 | 10.7 | 0 | 0 | 102,243 (2,001) |

- The largest single-seed value in any of the 14 measured experiments was 125.4 (DNase-seq). Max's ATAC-seq value was about 64,900.
- The second and third DNase-seq experiments come from the DNase-seq fill lead's three-seed cores (`fir:/scratch/mforooz/t434/leads/dnase-fills/cores3_*`).
- The highest bins sit at chr3:93.47 Mb, chr16:46.39 Mb and chr1:0.634 Mb. The first two are inside the challenge blacklist, so the scorer deletes them. For H3K27me3, all 30 highest bins are in the challenge blacklist in all three experiments.
- A ceiling of 640 changed nothing: the rendering with and without it is identical for all three DNase-seq experiments. The left-out training DNase-seq grids of the shrinkage lead say the same on three more libraries (rows `cap=640` and `cap=inf` are equal).
- The frozen H3K27me3 ceiling of 5 is not a tower guard. It clips about 100,000 to 123,000 ordinary bins per experiment (0.1%), and 98% of them are outside the ENCODE version 2 blacklist. After shrinkage its effect on raw R2 was at most 0.002 in every experiment and share.
- The ENCODE version 2 blacklist holds 6.4% of the scored bins and carried 0.2% to 1.6% of the squared error for the histone marks, and 1.5% to 19.6% for DNase-seq. The DNase-seq share comes from tall official signal there (official maximum 3,539 to 8,586 against a rendered maximum of 142 to 243), not from model towers.

**The blend does not damp the tail. It raises the maximum.** The ridge has taller values than the model at the blacklisted sites:

| Experiment | Max at share 1.0 | 0.625 | 0.25 | Ridge alone | 99.999th percentile at 1.0 | at 0.25 |
|---|---|---|---|---|---|---|
| DNase-seq ENCSR080PZL | 90.4 | 78.9 | 69.8 | 64.3 | 41.0 | 37.5 |
| H3K27me3 ENCSR241JLU | 25.8 | 43.0 | 74.5 | 107.4 | 8.6 | 11.7 |
| H3K27me3 ENCSR000DQU | 25.1 | 42.1 | 70.7 | 99.6 | 10.0 | 8.5 |
| H3K27me3 ENCSR000EWB | 29.8 | 34.5 | 40.0 | 44.2 | 10.7 | 5.0 |
| H3K27ac ENCSR054BKO | 38.9 | 73.6 | 150.6 | 249.9 | 30.8 | 35.8 |
| H3K4me3 ENCSR901SIL | 55.2 | 68.4 | 90.2 | 108.4 | 48.4 | 51.9 |

All blended bins above 100 are inside the challenge blacklist and are deleted by the scorer. No blended value exceeded 151. The statement in the comparison document that the blend damps a tower is true as arithmetic for a model-only tower, but no such tower was found, so it has nothing to damp here.

**Verdict for item 2.** The "no ceiling" choice carries no measured risk on DNase-seq and H3K27me3. For ATAC-seq the risk is not measured.

## 3. Peak height on H3K4me3 and H3K27ac

Best slope per validation experiment, genome-wide, three-seed mean, recorded processing, mixed control, no ceiling:

| Mark | Experiment (depth, run type) | Share 1.0 | Share 0.625 | Share 0.25 |
|---|---|---|---|---|
| H3K4me3 | ENCSR234YIU (22.3 M, single-end) | 0.289 | 0.369 | 0.456 |
| H3K4me3 | ENCSR901SIL (98.5 M, single-end) | 0.545 | 0.614 | 0.676 |
| H3K4me3 | ENCSR611DJQ (46.5 M, single-end) | 0.640 | 1.169 | 2.217 |
| H3K27ac | ENCSR430RVP (26.9 M, single-end) | 0.228 | 0.326 | 0.441 |
| H3K27ac | ENCSR000AQW (65.2 M, single-end) | 0.815 | 1.047 | 1.232 |
| H3K27ac | ENCSR054BKO (17.3 M, single-end) | 1.257 | 1.187 | 1.047 |
| H3K4me3 mean (SE, n 3) | | 0.491 (0.105) | 0.717 (0.237) | 1.116 (0.554) |
| H3K27ac mean (SE, n 3) | | 0.767 (0.298) | 0.853 (0.267) | 0.907 (0.239) |
| Both, mean (SE, n 6) | | 0.629 (0.154) | 0.785 (0.162) | 1.012 (0.274) |
| Both, median | | 0.593 | 0.830 | 0.861 |

Factors in use: Max 0.67, our frozen 0.701, our candidate 0.565.

- Model alone: the mean best slope (0.63, SE 0.15) agrees with all three factors, and is nearest to the candidate's 0.565.
- At share 0.25 the blend has already lowered the tracks. The mean best slope rose to 1.01 (SE 0.27). The candidate factor 0.565 is below the best slope in four of six experiments (under-shoot) and above it in two (over-shoot). The mean gap is 0.45 (SE 0.27), which is 1.6 SE: a direction toward under-shooting, not a measured effect.
- The cost on validation is nil. Mean raw R2 of the six at share 0.25: 0.420 (SE 0.102) with 0.565, 0.419 (SE 0.106) with 0.701, 0.423 (SE 0.105) with 0.67, 0.273 (SE 0.157) with no shrinkage. The paired difference candidate minus frozen factor is +0.001 (SE 0.031).
- The spread is the main fact. Best slopes run from 0.44 to 2.2 at share 0.25. On five left-out training H3K4me3 libraries under the fold model they run from 0.18 to 10.1 (grids on `origin/exp/t434-lead-shrink-train`, `cruxvault/results/t434/leads/shrink-train/grids/fold/`). No single factor fits. This agrees with Max's finding that a fitted slope does not transfer between batches of libraries.
- Second method: the same slopes computed from the stored pilot-chromosome grids (`cruxvault/results/t434/arms/default/grid`, model alone; `cruxvault/results/t434/arms/fork8/grid`, share 0.625) equal the job's pilot-chromosome values to three decimals for the model alone (0.299, 0.554, 0.652, 0.240, 0.827, 1.291) and within 0.02 at share 0.625. The job's correlation for the paired-end experiment below (0.7612 and 0.6525) matches the stored validation boards (0.7612 and 0.6541).

**Reading for the blind board.** Max measured that the blind H3K4me3 libraries needed taller tracks than his rendering gave (best slope about 1.4). Our candidate lowers the height twice: the blend at share 0.25 (height ratio of ENCSR611DJQ fell from 1.37 to 0.40) and the lower factor. Validation does not punish this, because two of the six validation experiments are far too tall and gain what the other four lose. If the blind libraries all need taller tracks, the candidate loses on every one of them.

## 4. What needs the blind set, and the available proxy

**Not learnable without the blind set.** (1) The rendered height at the blind experiments' own processing (paired-end, about 60 million tags, no single-end deduplication). 41 of the 43 validation experiments with a model core are single-end with deduplication. (2) Whether the ridge, which is fitted on deduplicated single-end training tracks, keeps its validation gain on paired-end targets. (3) ATAC-seq towers under the model trained on training plus validation data. (4) The effect of training on validation data.

**A proxy exists: one paired-end validation experiment.** H3K9ac in the cell type of ENCSR521AIV (paired-end, 48.8 M tags, 76 bp, rendered with no single-end deduplication). The model never fitted it. It was already in the job, so no further compute was needed.

| Share | Correlation | Height ratio | Best slope | Raw R2, no shrinkage | Raw R2 at 0.701 | Raw R2 at 0.565 | Combined rank on the validation board (of 11) |
|---|---|---|---|---|---|---|---|
| 1.0 (model alone) | 0.761 | 0.749 | 1.02 | 0.579 | 0.523 | 0.465 | 1 |
| 0.625 (frozen) | 0.737 | 0.457 | 1.61 | 0.461 | 0.365 | 0.310 | 4.2 |
| 0.25 (candidate) | 0.652 | 0.310 | 2.10 | 0.300 | 0.228 | 0.189 | 6 |

- At its own paired-end processing the model alone rendered the right height (best slope 1.02) and ranked first. Each candidate step made it worse: the blend lowered the correlation and the height, and the shrinkage lowered the height again. The combined ranks are from the stored boards `cruxvault/results/t434/capsweep/boards_w/`.
- This is one experiment and one mark. It is a direction. It points the same way as Max's blind observation.
- The second non-single-end validation experiment (H3K4me2, ENCSR806XIU, 59.8 M tags, run type "mixed") is rendered as single-end by our code and is 4.6 times too tall at every share (best slope 0.12 to 0.17, raw R2 below -1.4 with any factor). It is not a clean proxy. It shows a processing case the rendering does not handle.
- Training-side proxies exist but need new predictions: 13 paired-end or mixed histone training experiments (among them H3K4me3 ENCSR539TKY at 15.3 M and H3K27ac ENCSR987PNT at 103.6 M), three paired-end or mixed DNase-seq training libraries (56 to 61 M) and four paired-end ATAC-seq libraries (37 to 134 M). The three-seed model fitted all of them. An honest test needs a fold model that leaves them out, at about 110 CPU-h per seed, which is above this check's cap. An in-sample ATAC-seq tower check (prediction only, four libraries) is cheaper, but no core exists, and I did not run it.

## Unverified

- ATAC-seq towers: no measurement. No non-blind ATAC-seq core exists.
- The frozen scorer copy on Nibi was not read (rule: nothing on Nibi). The Fir copy and the repository copy agree.
- I did not rerun the reproduction of the published 2019 board. It reads blind truth. I relied on the stored record.
- The second and third DNase-seq validation experiments have no ridge prediction in the store, so their blend was not measured.
- For ENCSR521AIV and ENCSR806XIU the share-0.625 slope differs between the genome-wide value (1.61) and the pilot chromosomes (1.26). The pilot chromosomes flatter the ridge for this cell type. I did not find the cause.
- Whether a "mixed" run type on a blind experiment would be rendered as single-end was not checked, because the blind table was not opened.
- All per-mark means rest on three experiments.

## Compute and jobs

Fir only. Reserved 10.0 CPU-h of the 20 CPU-h cap; used 1.2 CPU-h. Ledger: `cruxvault/results/t434/BLIND_RISK_CHECKS.JOBS.tsv`.

| Job name | Job id | Tasks | State |
|---|---|---|---|
| `t434_blindrisk_smoke` | 11596063 | 2 (chr21 only) | completed |
| `t434_blindrisk_full` | 11597049 | 14 (one per experiment, genome-wide) | completed, 14 of 14 result files |

No job is running. Files written on Fir: only under `/scratch/mforooz/t434/leads/blindrisk/`.

## TL;DR

The scorer deletes only the challenge's own 38-region blacklist and the blind collect ranks nine measures with the organizers' rule, so the ENCODE version 2 regions are scored. The three-seed model has no towers on DNase-seq or H3K27me3 (maximum core value 112 against Max's 64,900; zero bins above 640; the highest bins are in the challenge blacklist and are deleted), so dropping the ceiling is safe there; ATAC-seq stays unmeasured because no non-blind ATAC-seq core exists. The blend does not damp the tail; it raises the maximum, harmlessly. On validation H3K4me3 and H3K27ac the candidate's factor 0.565 under-shoots the height in four of six experiments at share 0.25 (mean best slope 1.01, SE 0.27), with no cost in raw R2 on validation (difference to the frozen factor +0.001, SE 0.031). The one paired-end validation experiment, which is the closest proxy for blind processing, went from first with the model alone to rank 4.2 at share 0.625 and rank 6 at share 0.25, and its raw R2 fell from 0.58 to 0.19 under the candidate. The evidence therefore says the candidate is riskier than the frozen recipe on the sharp marks that carry the 2019 ranking, on a proxy of one experiment; a blind entry with the model alone or with the frozen share as a second registered look would hedge that risk.
