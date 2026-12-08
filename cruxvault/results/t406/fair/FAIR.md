# t406 FP: the EIC-fair prediction protocol

Rebuild: `bash runall.sh`. Tool: `tools/t406/fair_protocol.py`. Job body: `slurm/t406/submit_fair_val.sh`. Blind submitter (prepared, not submitted): `slurm/t406/submit_fair_blind.sh`. Decision: `DECISIONS.md`, 2026-12-08, "EIC-fair blind protocol".

## Status

Validation pass submitted on Fir; results pending. `fair_val_per_target.tsv` and `fair_val_summary.tsv` are written by step 3 of `runall.sh`. Job ids are in `JOBS.txt`.

## Protocol (applied the same way to validation and blind)

1. Target covariates C'. Each of the 11 `META_COLUMNS` of the target's C' is replaced by the training-typical value of the target's assay class. A numeric column takes the median, and a categorical id takes the mode (ties go to the smallest id). Both are taken over the encoded C' of the in_eic = train rows of that class in the run's own training tables (`eic_v1_3`). log2_depth is then set to log2(50 M) = 25.575, the published EIC read cap. Inputs and their C stay unchanged.
2. Count to -log10 p. ChIP-seq uses the model's predicted control: a second forward pass asks for the control channel at the target's fair C', as `predict.py` does. The control is written to `<pred>/control/<track>.h5` (group `mu`), so the scorer labels it `predicted_control`. Control depth is 50 M. DNase-seq and ATAC-seq use the existing local-background route, which reads no control.
3. Fragment length d (the scorer's `extsize`, extended counting). For ChIP-seq, d is the median `ext.tsv` extsize over the class's training rows. control_extsize is the median extsize of the control rows that those training rows name. DNase-seq and ATAC-seq use d = 150, which is the route's fixed value.
4. Scoring. Validation uses the validation board, as in S1 (`score_ext.py run --board validation`). Blind scores MOESM2 and MOESM4 both on the raw track, with no quantile normalization (`fair_protocol score-raw`). The blind number to quote is the `all_published` scope of `board_stats.py`.

Every prediction window is built by the kit's `Predictor` (its `OnionDataset.window` and `contract.collate`, the run's saved config). Only the target's c_out row and the control request change, so extra batch keys pass through unchanged.

Class setups (from `fair_protocol cov`, Fir and Nibi `eic_v1_3`, sha-identical):

| class | d (bp) | control_extsize (bp) | read length (bp) | training rows |
|---|---|---|---|---|
| broad histone | 178 | 178 | 36 | 704 |
| narrow histone | 150 | 154 | 36 | 1,059 |
| DNase-seq | 150 (fixed) | none | 36 | 133 |
| ATAC-seq | 150 (fixed) | none | 100 | 30 |

## Not checked

- The eval set still lists the cell's observed control as a model input, as in Nibi array 29501961. So the predicted control is conditioned on that input. The audit rated ChIP controls as inputs UNCLEAR, and this protocol leaves that question open.
- The blind tables hold 2,394 train rows, against 2,328 in `eic_v1_3`. The blind setup is taken from `eic_v1_3`, which is the run's training tables. The 66 extra rows were not audited.
