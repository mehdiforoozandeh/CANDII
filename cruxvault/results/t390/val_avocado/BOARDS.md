# Avocado (training only) on the validation board, next to miniCANDI (2026-12-01)

The Avocado baseline was retrained on the EIC training tracks only (Fir chain 6291945-6291948; see `slurm/onion_eval/avocado_train_only.sh`). Its 45 validation predictions were scored with the same truth, binning, measures and round-1 field (MOESM6, 10 entries) as miniCANDI. miniCANDI's board is its primary board, the 20 M ChIP depth cap (`../val_boards_final45/rcp_s0_depthcap/`).

## Signal space

- Avocado trains on arcsinh of the challenge's -log10 p-value bigWigs (dataset d3, binned raw: `hpc_bin_tracks.py`, `hpc_train.py` applies `np.arcsinh`).
- `hpc_predict.py` inverts the output with `sinh` and clips at 0 (`torch.sinh(yh).clamp_(min=0.0)`). `hpc_make_bigwig.py` writes these values unchanged, one 25 bp interval per bin. Task 0 of 6291948 verified the round trip: max abs difference 0.000e+00 (log `/project/def-maxwl/mforooz/ONION/logs/rcp_avocado_bigwig_6291948_0.out`).
- So the bigWigs hold raw -log10 p, the space of the truth. The scorer applies no transform: `score_entry.py score-bw` bins each bigWig with the truth's own binning (`eic_score.bin_bigwig`, blacklist deleted) and scores it.

## Sanity check

The truth bigWig of C02M22 scored against itself gave mse 0, gwcorr 1, gwspear 1, every MSE measure 0, nMSE 0 and combined rank 1 (`sanity_truth_C02M22/board_validation.tsv`).

## Placement

| Field | Avocado (training only) | miniCANDI (depth cap) | Source |
|---|---|---|---|
| Alone among the 10 round-1 entries (of 11) | 5 | 1 | `avocado_train_only/board_validation.tsv`, `../val_boards_final45/rcp_s0_depthcap/board_validation.tsv` (row `all`) |
| Both added to the 10 entries (of 12) | 6 | 1 | `joint_leaderboard.tsv` |
| Mean combined rank, field of 12 | 6.36 | 3.39 | `joint_combined.tsv` (mean over 45 experiments) |

In the field of 12, the published Avocado_p0 entry is second, ahead of the training-only Avocado (`joint_leaderboard.tsv`).

## Per measure, 45 experiments

Rank = rank against the 10 round-1 entries (1 to 11), mean over the 45 experiments. Better / worse = experiments where Avocado's value beats / trails miniCANDI's. Source: `MEASURES.tsv` (from `compare.py`); per-experiment values: `PER_EXPERIMENT.tsv`.

| Measure | Avocado median | miniCANDI median | Avocado mean rank | miniCANDI mean rank | Avocado better | Avocado worse |
|---|---|---|---|---|---|---|
| Combined rank (of 11) | 6 | 2 | (mean 5.54) | (mean 3.22) | 7 | 32 |
| nMSE | 0.950 | 0.827 | | | 12 | 33 |
| mse | 1.53 | 0.977 | 5.51 | 3.84 | 12 | 33 |
| gwcorr | 0.448 | 0.612 | 5.96 | 2.69 | 3 | 42 |
| gwspear | 0.200 | 0.424 | 4.62 | 1.69 | 5 | 40 |
| mseprom | 5.34 | 4.52 | 5.69 | 4.36 | 15 | 30 |
| msegene | 2.03 | 1.64 | 5.38 | 4.09 | 12 | 33 |
| mseenh | 7.13 | 4.25 | 5.76 | 4.13 | 15 | 30 |
| mse1obs | 84.9 | 49.3 | 5.62 | 3.89 | 8 | 37 |
| mse1imp | 92.1 | 78.2 | 6.49 | 6.16 | 18 | 27 |

- The combined rank tied on 6 experiments; no other measure tied.
- Avocado had nMSE above 1 on 19 of 45 experiments (miniCANDI: 11 of 45, `../val_boards_final45/BOARDS.md`). Avocado had combined rank 3 or better on 16 experiments and 10 or worse on 8 (`PER_EXPERIMENT.tsv`).
- msevar is not ranked: MOESM6's msevar weights are not reproduced (`tools/eic_entry/score_entry.py`, VAL_MEASURES).
- The board scorer reproduced MOESM6's round-1 Average on the eight ranked measures to at most 1.3e-6 relative (`../validation_dryrun`), so Max's scorer was not rerun as a cross-check.

## Jobs and cost

Fir, account def-maxwl, CPU only, code deployed to `/scratch/mforooz/eicx/avocado/code` (commit c2f1d4c0), outputs under `/scratch/mforooz/eicx/avocado/`.

- 7668403 (sanity, truth vs itself) and 7668408 (Avocado C02M22 probe), with collects 7668406 and 7668410.
- 7676173, 7676174, 7676175 (15 experiments each, `run_entry.sh val-bw`) and collect 7676176.
- `place_joint.py` ran on the Fir login node (seconds).
- All 8 jobs COMPLETED; 17.98 allocated CPU-hours, the sum of AllocCPUS x ElapsedRaw (`sacct.tsv`).
