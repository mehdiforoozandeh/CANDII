# t406 CS: covariate shift of the blind targets against the training rows

Metadata only. No count, signal or truth value was opened. Rebuild: `bash runall.sh`. Tool: `tools/t406/covshift.py`.

## Results

1. The blind targets carry a sequencing setup that the training rows of their assay class never had. 48 of 51 blind targets are out of the class training range on read length, lab or platform. 1 of 43 validation targets is out of range on any of these three covariates (platform) (`covshift_summary.tsv`, kind `flags`; `covshift_targets.tsv`).
2. Read length shifts most. All 33 broad-histone blind targets have 100 bp reads. The broad-histone training maximum is 83 bp, with median 36 bp (`covshift_summary.tsv`, `train_range`, `read_length`, `broad_histone`). The 3 DNase-seq blind targets have 76 bp; the DNase-seq training maximum is 36 bp. The 12 narrow-histone blind targets have 100 bp, which is in range (max 100) but above the 99th percentile (76 bp).
3. Lab and platform shift with read length. 48 of 51 blind targets are from one lab ("Michael Snyder, Stanford"), and all 51 are on platform OBI:0002049. In the 704 broad-histone training rows, 0 have that lab, 0 have that platform, and 0 have 100 bp reads. In the 1,059 narrow-histone training rows, 11 have that lab, 0 have that platform, and 8 are paired-end with 100 bp reads (counted from the extract of Fir `tables/eic_v1_3/measurements.tsv`, in_eic = train).
4. Run type is in range but rare. All 51 blind targets are paired-end. The median class quantile position is 0.98 (broad histone: 24 of 704 training rows are paired-end). 41 of 43 validation targets are single-end.
5. Donor: 44 of 51 blind targets have a donor that no training row of the class has; 7 have a donor unknown to the vocabulary (id 0). For validation, 1 of 43 (the DNase-seq target C03M02).
6. Antibody: 36 of 51 blind targets have antibody id 0 (not in the vocabulary), against 4 of 43 validation targets. Id 0 is common in training, so this is not flagged.
7. Depth is not shifted. Median target log2 depth is 25.58 on blind (the 50 M read cap) and 25.18 on validation. The median class quantile positions are 0.88 and 0.82. No target is out of range. dedup and MAPQ threshold do not shift.
8. The blind inputs are not shifted out of range. 0 of 148 blind inputs and 0 of 589 validation inputs are out of the class range on any covariate. 49 of 148 blind inputs and 98 of 589 validation inputs are beyond the class 1st/99th percentile on some covariate, mostly donor and antibody.

| target counts, class reference | blind n | blind out of range | blind beyond p1/p99 | val n | val out of range | val beyond p1/p99 |
|---|---|---|---|---|---|---|
| broad histone | 33 | 33 | 33 | 19 | 1 | 5 |
| narrow histone | 12 | 12 | 12 | 23 | 0 | 4 |
| DNase-seq | 3 | 3 | 3 | 1 | 1 | 1 |
| ATAC-seq | 3 | 3 (donor only) | 3 | 0 | 0 | 0 |
| all | 51 | 51 | 51 | 43 | 2 | 10 |

Source: `covshift_summary.tsv`, covariate `any`, columns `n_oor_class`, `n_tail_class`. For the 12 narrow-histone blind targets, the out-of-range covariates are platform and donor.

Interpretation (intent, not tested): the blind target's C' asks the decoder for a read length, lab and platform combination that it never decoded in that class. This can shift the predicted count profile, and it fits the fall of `r_mu_obs` from 0.718 to 0.511. A counterfactual check is to re-predict blind or validation targets with C' set to a training-typical setup, and compare `r_mu_obs`.

## Method

- Covariates: the 11 `META_COLUMNS` (`tools/minicandi/contract.py`), encoded by `CovariateEncoder.meta` with the run's `covariates.json` (sha256 3a9c86d1, identical on Fir `eic_v1_3` and on the Nibi blind tables). `qc_on_input` is false in the run config, so no QC column is read.
- Training rows: in_eic = train in Fir `/project/6014832/mforooz/ONION/tables/eic_v1_3` (the `tables` of `run.json`, sha256 8a1b1b32bed6), 2,328 rows. For log2 depth, rows with pseudoreplicates also add log2 depth - 1, because the run has `train_halves = pairs`.
- Validation: the 43 `leave_one_assay_out` val targets of Fir `eval/eic_v1_3/evalset.json` and their inputs (the control counts as an input).
- Blind: the exact arguments of Nibi array 29501961 (`sacct` SubmitLine): run `runs_t399_blind/t401_seed0_blindavg`, tables `eic_v1_3_blind_t399_cap50M`, eval set `eval_tv_cap50M/evalset_blind.json`, 51 targets. This array produced the 0.357: the blind rows of `../tracks.tsv` read `entry/blind_t401_seed0_cap50M`, and their `board_gwcorr` median is 0.3568.
- Flags: out of range = outside the training minimum and maximum; beyond p1/p99 = outside the 1st and 99th percentile. A categorical value is out of range when no training row has its id. Reference `class` uses the row's own assay class; reference `all` uses every training row.

## Not checked

- Arrays 28973115 and 29236714 were not audited. The uncapped tables differ only in depth (Nibi `tables/eic_v1_3_blind_t399_cap50M/CHANGES.md`).
- The average input track has no covariate row and is not in the table.
- Training sampling weights are not used: each training row counts once.
- The new files are not in `../MANIFEST.tsv`.
