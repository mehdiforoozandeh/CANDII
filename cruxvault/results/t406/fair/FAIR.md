# t406 FP: the EIC-fair prediction protocol

Rebuild: `bash runall.sh`. Tool: `tools/t406/fair_protocol.py`. Job body: `slurm/t406/submit_fair_val.sh`. Blind submitter (prepared, not submitted): `slurm/t406/submit_fair_blind.sh`. Decision: `DECISIONS.md`, 2026-12-08, "EIC-fair blind protocol".

## Status

Smoke done (Fir 9295331, C09M20 on chr21, 200 s on 4 CPUs). Its echo:

- fed C': log2_depth 25.575 (50 M), run_type_pe 0, read_length 36, dedup_on 1, mapq_threshold 30, pipeline_id 2, pipeline_version_id 2, lab_id 2, platform_id 11, antibody_id 113 ("mixed"), donor_id 3. Against the target's own C', the switch changed depth (25.137), pipeline_id (4), pipeline_version_id (1), antibody_id (44) and donor_id (49).
- route chip, lambda predicted_control; predicted control on chr21: min 0.0026, mean 2.15, all finite.
- d = extsize 178, control_extsize 178, depth 50 M, read length 36.
- Cost: 148.5 s for the two passes on chr21. The projection is 148.5 x 66.1 + 300 s per target, x 4 CPUs x 43 targets = 483 CPU-h, plus about 60 CPU-h of scoring. That is under the 800 CPU-h budget.

The validation arrays are not submitted yet. `fair_val_per_target.tsv` and `fair_val_summary.tsv` are written by step 3 of `runall.sh`. Job ids are in `JOBS.txt`.

## Protocol (applied the same way to validation and blind)

1. Target covariates C'. Each of the 11 `META_COLUMNS` of the target's C' is replaced by the training-typical value of the target's assay class. A numeric column takes the median, and a categorical id takes the mode (ties go to the smallest id). Both are taken over the encoded C' of the in_eic = train rows of that class in the run's own training tables (`eic_v1_3`). log2_depth is then set to log2(50 M) = 25.575, the published EIC read cap. Inputs and their C stay unchanged.
2. Count to -log10 p. ChIP-seq uses the model's predicted control: a second forward pass asks for the control channel at the target's fair C', as `predict.py` does. The control is written to `<pred>/control/<track>.h5` (group `mu`), so the scorer labels it `predicted_control`. Control depth is 50 M. DNase-seq and ATAC-seq use the existing local-background route, which reads no control.
3. Fragment length d (the scorer's `extsize`, extended counting). For ChIP-seq, d is the median `ext.tsv` extsize over the class's training rows. control_extsize is the median extsize of the control rows that those training rows name. DNase-seq and ATAC-seq use d = 150, which is the route's fixed value.
4. Scoring. score_entry's blind collect labels the MOESM4 board kind `qn` and titles it QN, but the track was scored raw. The job's collect step runs `fair_protocol relabel-moesm4`, which rewrites board_moesm4.tsv kind to `raw` and replaces the SUMMARY.md title. Validation uses the validation board, as in S1 (`score_ext.py run --board validation`). Blind scores MOESM2 and MOESM4 both on the raw track, with no quantile normalization (`fair_protocol score-raw`). The blind number to quote is the `all_published` scope of `board_stats.py`.

Every prediction window is built by the kit's `Predictor` (its `OnionDataset.window` and `contract.collate`, the run's saved config). Only the target's c_out row and the control request change, so extra batch keys pass through unchanged.

Class setups (from `fair_protocol cov`, Fir and Nibi `eic_v1_3`, sha-identical):

| class | d (bp) | control_extsize (bp) | read length (bp) | training rows |
|---|---|---|---|---|
| broad histone | 178 | 178 | 36 | 704 |
| narrow histone | 150 | 154 | 36 | 1,059 |
| DNase-seq | 150 (fixed) | none | 36 | 133 |
| ATAC-seq | 150 (fixed) | none | 100 | 30 |

## Same model on validation and blind

The validation run (Fir `runs_t401/rcp_combo_w2x_unet_ext/seed0`) and the blind run (Nibi `runs_t399_blind/t401_seed0_blindavg`) hold the same weights. The checkpoint sha256 differs (c9b0fe93... and ca347cf3...). The two state_dicts have the same keys, and every tensor is equal (`torch.equal`, checked 2026-12-08 on copies of both ckpt.pt). The only difference in the embedded checkpoint config is `average_h5`: `eic_v1_3_average.h5` for validation and `eic_v1_3_blind_t399_average.h5` for blind. The run.json config hashes are equal (sha256 of the sorted JSON, 49ba4cad...). Both runs record tables `eic_v1_3`, sha256 8a1b1b32bed6. This agrees with the blind run's SOURCE.md.

## The 66 extra training rows of the blind tables

The blind tables hold 66 in_eic = train rows that are not in `eic_v1_3`. eic_v1_3 has no train row that the blind tables lack. All 66 are DNase-seq views of 9 EIC training experiments. Each experiment is already in eic_v1_3 as its `.pooled.uniform.se` row, with in_eic = train and the same EIC track:

| experiment | EIC track | extra views |
|---|---|---|
| ENCSR000ENI | C08M02 | 8 |
| ENCSR000EQB | C44M02 | 8 |
| ENCSR000FEK | C41M02 | 8 |
| ENCSR083STA | C28M02 | 8 |
| ENCSR620QNS | C19M02 | 8 |
| ENCSR620WAR | C40M02 | 8 |
| ENCSR184LMY | C42M02 | 6 |
| ENCSR237WJY | C49M02 | 6 |
| ENCSR731QLJ | C27M02 | 6 |

The views are pooled base, depth 0.125, 0.25 and 0.50, mapq0 and nodedup, plus br1 and br2 base for six of the experiments. Most are paired-end or mixed (45 paired-end, 18 mixed, 3 single-end). 63 of the 66 have a counts path under `NOT_BUILT/`, which does not exist. All 66 are EIC training data, and none is new data. The fair setup does not read them, because it takes the class statistics from `eic_v1_3`.

## Not checked

- The eval set still lists the cell's observed control as a model input, as in Nibi array 29501961. So the predicted control is conditioned on that input. The audit rated ChIP controls as inputs UNCLEAR, and this protocol leaves that question open.
