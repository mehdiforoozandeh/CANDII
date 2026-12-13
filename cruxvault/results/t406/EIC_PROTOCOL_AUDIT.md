# EIC protocol audit (2026-12-08)

Three read-only audits compared our EIC comparison with the challenge protocol. Sources: Schreiber et al. 2023 (Genome Biology, doi 10.1186/s13059-023-02915-y) main text and methods; Additional file 5 (fixture `tests/fixtures/eic_published_accessions.tsv`); Synapse wiki syn17083203 pages 2.1, 2.3, 2.4, 2.7, 3.3; ENCODE-DCC `imputation_challenge` code (`score.py`, `score_metrics.py`, `rank.py`, `bw_to_npy.py`, `validate.py`). Additional files 1-4 and 6 were not read.

## What entrants had

- Entrants had bigWigs of MACS2 -log10 p-values for 267 training and 45 validation tracks (35 assays, 51 cells, hg38, chr1-22 and chrX). They received no reads, BAMs or controls (paper pp. 14-15, 18-19; wiki 3.3).
- For the blind set they had only the (cell, assay) list. The blind experiments were run during the challenge (paper p. 6; wiki 2.4).
- Outside data was forbidden. Features from DNA sequence were allowed (wiki 2.7).
- In the blind round, validation tracks could be used for training (wiki 2.3, 2.4).

## Departures in our setup

| # | Departure | Verdict |
|---|---|---|
| 1 | Blind target covariates come from the blind experiments' metadata | unfair |
| 2 | Count-to-p-value conversion uses the blind observed control (45 of 51 targets) | unfair |
| 3 | Fragment length is estimated from the blind reads (cross-correlation) | unfair |
| 4 | MOESM4 entry is quantile-normalized with levels read off the blind truth | unfair |
| 5 | ChIP control experiments are training rows and inputs (408 rows, 64 experiments, none in Additional file 5; 20 without a cell, 8 cited by no EIC experiment) | unclear |
| 6 | Read counts from re-mapped reads of the same experiments, in place of p-value bigWigs | fair (the PI ruling of 2026-12-08) |
| 7 | Counterfactual views of the same experiments | fair |
| 8 | Average input, from training tracks only, own cell left out | fair |
| 9 | Target depth 50 M (the published cap) | fair |
| 10 | MOESM2 scorer: same 9 measures, 25 bp bins, blacklist, chromosome-group bootstraps, log-rank aggregation; reproduces 25 of 25 published positions | fair |
| 11 | Only the `all_published` board scope follows the organizers' rule; `scored_only` is not the EIC board | quote `all_published` only |

Unused fair lever: our blind model did not train on the validation tracks, which the EIC allowed.

## Overturned

Our earlier MOESM4 placements are inflated by departure 4. Our blind numbers so far also include departures 1 to 3.

## The paper on the blind shift

The blind experiments were new, paired-end and mostly from one lab; most training experiments were older single-end data (p. 6). On the original truth, the average-activity baseline beat all but 2 of 23 submissions. After single-end reprocessing and quantile normalization of the truth, 16 beat it (pp. 7-8).

## Fix

The EIC-fair protocol is given in `DECISIONS.md` (2026-12-08) and implemented under `fair/`.
