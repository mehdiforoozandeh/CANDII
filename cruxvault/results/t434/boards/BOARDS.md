# t434 boards

One section per schema board of `leaderboard/boards.json`. Every number here is printed by
`tools/leaderboard.py`, never read off a score file by hand. Rebuild any number with the commands
each section names.

## icc.p256 — imputation, correction and calibration on the 256 confirmation regions

Board: `icc.p256`, single view `store.V_confirm.p256_same_view`. Row schema `icc_v1`. Rows stamped
2026-12-15 by chunk C24a. Eval set: `eic_v1_3 evalset.json`, 41 imputation targets, 1,408
correction pairs, 29 replicate pairs, 256 regions. Every row below carries
`evalset_sha256 = 4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb` and
`tables_sha256 = 8a1b1b32bed6cd00b6713bd9e12222d1abc080813e37d2b05fb732feaf58e068`, the board's
frozen pair. A row whose hashes differ is refused by `add`, so the nine rows are one comparison.

### Position, next row, noise floor, looks

| field | value |
|---|---|
| our row | `miniCANDI@1` — recipe v1, run `runs_t434/base_mm_nd_trainonly`, seeds 0, 1, 2 |
| composite rank, best achievable | **1** (`position --board icc.p256 --method miniCANDI`, rank interval [1, 8]) |
| strict first place (A8 rule) | **2** (`position … --strict`, exit code 1) — we do NOT place first |
| what denies first place | `specific_variance_recovered_above_noise`: ours 0.4336, next row 0.5041, gap -0.0705 against a pairwise floor of 0.0478 |
| next row under `--strict` | `max-head-on-minicandi-unet-train-only@t408` (Max's head on the miniCANDI U-Net, 3 seeds, stamped 2026-12-08) |
| headline metrics led over the next row | 1 of 11, by more than the floor (`count_crps`, +0.0693 against floor 0.0446) |
| noise floor, rule | `pairwise_2x_larger_seed_sd`, `measured: true` — two rows tie on a metric when their gap is at most 2 x the larger of the two seed SDs; a one-seed row takes the other row's SD |
| our seed SDs on the four reported metrics | `count_crps` 0.0223, `count_crps_oracle_scaled` 0.0152, `pit_deviation_pooled` 0.0104, `pit_deviation_worst_stratum` 0.0040 (n = 3 seeds) |
| registered looks naming this board | **0** of the 32 looks in `cruxvault/results/t434/prereg/LOOKS.tsv` (every look is registered for `moesm2` or `moesm4`). `icc.p256` is not a blind board and carries no look rule |

### The field, by best achievable composite rank

| rank interval | composite | row | kind | seeds |
|---|---|---|---|---|
| [1, 8] | 1.67 – 5.56 | `miniCANDI@1` | model | 3 |
| [1, 7] | 1.69 – 5.17 | `max-head-on-minicandi-unet-train-only@t408` | model | 3 |
| [1, 6] | 1.92 – 4.97 | `miniCANDI-calibrated-nb@1` | ablation | 1 |
| [1, 8] | 2.08 – 5.92 | `minicandi-unet-ext-counts@t401` | model | 3 |
| [1, 8] | 3.36 – 6.11 | `miniCANDI-shrink-mu-keep-n@1` | ablation | 1 |
| [1, 9] | 4.72 – 6.86 | `eDICE@published-e50` | rival | 1 |
| [2, 9] | 5.11 – 7.19 | `ChromImpute@published` | rival | 1 |
| [3, 9] | 5.36 – 7.69 | `Average@published` | rival | 1 |
| [6, 9] | 6.36 – 8.25 | `Avocado@published-e60` | rival | 1 |

### The strict test against the three rivals alone

The two prior miniCANDI models (`@t401`, `@t408`) carry no `family`, so `--strict` keeps them in
the field. Recompiling the view with only `miniCANDI@1` and the four rival rows gives a unique
composite rank of 1 ([1, 1]) and still fails the strict test at 2, denied by
`depth_law_abs_log2_error_never_trained`: ours 0.1489 against ChromImpute 0.0004, floor 0.0341.
That metric is degenerate for a rival, because a rival does not correct and the scorer gives it the
depth-only scaling reference, which is what the metric measures. The board's own caveat records
that. Strict first place therefore fails on both fields, for two different metrics.

### The scale-corrected count CRPS against eDICE

eDICE at 50 epochs scores 1.1208 on `count_crps_oracle_scaled` against our 1.1489, so it is 0.0281
better. The pairwise floor is 2 x 0.0152 = 0.0304, so the tool calls it a tie, at 92 per cent of
the threshold. Two further facts the hand reading did not carry. First,
`count_crps_oracle_scaled` is a **companion** metric in `leaderboard/registry.json`, not a
headline one, so it never enters the composite rank or the strict test. Second, on the headline
`count_crps` we lead eDICE by 0.1330 against a floor of 0.0446, and on `count_crps_scale_error` by
0.1611 against 0.0175.

### Rows that were not stamped

- **The fork 5 per-library enrichment-strength arm.** It has no score file on this board. The PI
  stopped it before its calibration-board score (decision D42, 2026-12-15). Its three run jsons
  under `arms/fork5_strength/` carry no `evalset_sha256`, so they are not score files and `add`
  would refuse them.
- **eDICE on CPU** (`rivals/edice/scores/edice.json`). It was trained to a step count fitted to
  the CPU cap, not to the published 50 epochs (`rivals/edice/DECISIONS.md` item 6). Decision D25
  bars a reduced-training row from being the next row of this claim, which the tool cannot
  express, so the row is left off and the published-recipe `eDICE@published-e50` stands for eDICE.

### How to rebuild

```bash
python -m tools.t434.board_rows icc --scores <score jsons> --method M --kind model|ablation|rival \
    [--family F] [--label L] --out row.json
python tools/leaderboard.py add --board icc.p256 row.json --method M --version V --date D
python tools/leaderboard.py check
python tools/leaderboard.py position --board icc.p256 --method miniCANDI --strict
```

## eic.challenge

Not written here. The challenge-board rows are chunk C24b and wait on two measurements in flight.
