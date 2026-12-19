# miniCANDI hyperparameter search (Sonnet lead): plan, budget and decision rule

Status: before any trial score. Everything below was fixed before a trial score existed.

## Timing of the pipeline (smoke job, 300 steps, 6 CPUs, one Fir node)
Source: `score/smoke_1` log and `log.jsonl` on Fir (job 11733378, 2026-12-19).
- Training speed after warm-up: step 50 at 107 s, step 300 at 530 s, so (530 - 107) / 250 = 1.69 s per step on 6 CPUs.
- Fixed start-up of the training process: 1,448 s of job time minus 530 s of training = about 900 s.
- Prediction of one chr21 track: 69 to 122 s, mean 98 s, on 6 CPUs. For 43 tracks: 43 x 98 = 4,200 s.
- Scoring: 12 s for 3 tracks (negligible).

## Proxy
Short training of 2,500 steps (20,000 windows, batch 8, one eighth of the 160,000-window full run), full training set, seed 0.
The learning-rate schedule is computed from the total step count (warm-up is 5% of the steps, cosine decay to 10%), so it scales with the proxy length.
Score: mean over the four mark groups of the mean Pearson correlation of the rendered 25 bp track, chr21, 43 validation experiments, model alone.
Squared error over variance (log) is reported beside it.

Cost of one proxy run, expected: (900 + 2,500 x 1.69 + 4,200 + 60) / 3,600 = 2.6 h on 6 CPUs = 15.8 CPU-h.
Reserved: 6 CPUs x 3:15 h = 19.5 CPU-h. A node that is slower by more than 1.25 times can time out. Such a trial is reported as failed and is not rerun without a note.
A 5,000-step proxy would cost (900 + 8,450 + 4,200 + 60) / 3,600 x 6 = 22.7 CPU-h used and about 30 reserved. It buys 8 runs, not 13.

## Budget (reserved CPU-h; the cap is 500)
| item | count | each | total |
|---|---|---|---|
| smoke (done) | 1 | 5.0 | 5.0 |
| base proxy runs (noise) | 2 | 19.5 | 39.0 |
| trials | 11 | 19.5 | 214.5 |
| full training, 12 CPUs x 7 h | 2 | 84 | 168.0 |
| full scoring, chr8 + chr21, 12 CPUs x 3 h | 2 | 36 | 72.0 |
| sum | | | 498.5 |

Full scoring of the finalists on chr1 as well would add about 40 CPU-h per run (chr1 is 5.3 times chr21 in length; prediction of chr21 costs about 600 CPU-s per track, so chr8 + chr21 is about 29 CPU-h and chr1 + chr8 + chr21 about 67 CPU-h per run). It does not fit with 11 trials.
The three stored baseline seeds already have cores on disk, so only their scoring is paid, once.

## Decision rule (committed before any trial score)
1. Proxy noise: the two base proxy runs (seeds 0 and 1) give the difference d of the proxy score. Noise sigma = |d| / sqrt(2) as a one-pair estimate (two runs do not give a precise value; I state the estimate and its weakness). If |d| is below 0.002, I use sigma = 0.0014 as a floor.
2. A trial wins when its proxy score is above the seed-0 base proxy score by more than 2 sigma, and its group-mean log squared error is not above the base by more than 0.1 log units.
3. Round 2 combines the winners of round 1 (at most three settings at once) and refines the best single one.
4. Finalists: the two best distinct configurations by proxy score among trials that satisfy rule 2 (round 1 and 2). If fewer than two satisfy rule 2, the best configuration by proxy score is the single finalist and I state that no second trial won.
5. Full runs (20,000 steps, seed 0) are scored on chr8 and chr21 and compared with the three stored seeds of the unchanged model, scored by the same script. Seed noise is the standard deviation over the three stored seeds. A finalist is adopted when (a) its mean correlation gain over the three-seed baseline mean is above 2 times the seed noise, and (b) no mark group loses more than 2 times its seed noise in correlation or more than 5% in squared error.
6. The winner is chosen on the validation experiments, so its validation score is optimistic. No blind data is read.

## Round 0: proxy noise (measured, `scores_round0.tsv`)
Two base proxy runs, seeds 0 and 1, 2,500 steps each, 43 experiments, chr21.
| seed | group-mean correlation (proxy score) | mean log squared error over variance |
|---|---|---|
| 0 | 0.5052 | sharp active 0.16, broad active 0.02, repressive 0.06, accessibility -0.18 |
| 1 | 0.5131 | sharp active 0.68, broad active 0.62, repressive 0.05, accessibility -0.15 |

Difference d = 0.0079. Noise sigma = 0.0079 / sqrt(2) = 0.0056 (one pair; a weak estimate). A win needs more than 2 sigma = 0.011 in the proxy score.
Plain statement: this proxy can rank only large effects. A setting that gains 0.005 to 0.01 in correlation is a tie. The squared error moved by 0.5 log units between seeds in two mark groups (sharp and broad active), so the 0.1 log-unit squared-error guard of rule 2 is below the noise there. I change the guard for the proxy to: the guard applies only to the repressive and accessibility groups, where seed noise is under 0.05 log units. The squared-error guard of the full-run rule (5%) stays.

## Cost found in round 0 and the change
Actual cost was 12.8 and 13.1 CPU-h per run (reservation 19.5). Prediction took 5,200 to 5,600 s of 7,700 s. The log shows one process with 6 threads, one track at a time, about 110 s per track. Training took 1,850 to 2,550 s.
Change: the trial job now predicts with 3 processes of 2 threads (each takes every third target by `--task-id`), the layout that the full-scoring step already used. Same code, same tiles (stride unchanged), same per-target output; only the thread layout changes, so scores can differ at floating-point level only. The 43 experiments are unchanged. The saving is unmeasured until round 1 finishes. Time limit of a trial lowered from 3:15 to 2:45 (16.5 CPU-h reserved). If round 1 shows the saving is real, the limit falls again for round 2.
Budget: reserved so far 44.0. Round 1: 8 x 16.5 = 132.0 (total 176.0). Finals 240.0 (total 416.0). Left for round 2: 84.0 = 5 trials of 16.5 (total 498.5). So 13 trials in all.

## Round 1 (written before any trial score; one factor changed at a time around the base)
Parameter count budget is 1.0 million unless stated. The model refits its width, so more layers or levels give a narrower model of similar size. The short proxy favors a high learning rate, so I did not test a lower one.
| trial | setting | reason (stated before the score) |
|---|---|---|
| r1_1 | learning rate 0.002 (base 0.001) | the largest single lever; the base value was never tuned against 2x |
| r1_2 | weight decay 0.05 (base 0.01) | stronger regularization; zero-shot transfer to new cell types may profit |
| r1_3 | 3 transformer layers (base 2) | more cross-position mixing at the bottleneck, at the price of width |
| r1_4 | convolution kernel 9 (base 5) | wider local receptive field in the signal tower and decoder |
| r1_5 | 3 down-sampling levels (base 4) | longer bottleneck (128 positions) gives attention finer resolution; costs 1.18x |
| r1_6 | hidden share of a cell's assays 0.4 to 0.9 (base 0.2 to 0.8) | harder imputation task in training, closer to zero-shot use |
| r1_7 | covariate modulation at every site (base: ends) | the covariates then steer the trunk, not only input and output |
| r1_8 | parameter budget 1.4 million | capacity check: a bigger model on the same windows |

Submitted 2026-12-19 (job ids in JOBS.tsv). Parameter count and forward cost relative to base: r1_1 993,615 (1.00); r1_2 993,615 (1.00); r1_3 1,005,754 (0.96); r1_4 978,151 (1.05); r1_5 1,003,673 (1.18); r1_6 993,615 (1.00); r1_7 983,731 (0.93); r1_8 1,420,641 (1.26). Known risk: r1_8 may near the 2:45 limit if its node is slow.

## Round 1 scores (`scores_round1.tsv`, proxy score = group-mean correlation, chr21, 43 experiments)
Base seed 0: 0.5052; base seed 1: 0.5131; sigma 0.0056; a win is above 0.5052 + 0.0112 = 0.5164. Cost per trial measured: 6.5 to 8.6 CPU-h (prediction now 2,450 to 3,000 s).
| trial | setting | score | gain vs base seed 0 | repressive log squared error (base 0.060, 0.054) | accessibility log squared error (base -0.184, -0.154) | verdict under rule 2 |
|---|---|---|---|---|---|---|
| r1_8 | 1.4M parameters | 0.5295 | +0.024 | 0.318 | -0.221 | correlation win; fails the squared-error guard |
| r1_1 | learning rate 0.002 | 0.5224 | +0.017 | 0.226 | -0.236 | correlation win; fails the guard |
| r1_3 | 3 transformer layers | 0.5199 | +0.015 | 0.443 | -0.210 | correlation win; fails the guard |
| r1_6 | hidden share 0.4 to 0.9 | 0.5086 | +0.003 | 0.192 | -0.143 | tie |
| r1_2 | weight decay 0.05 | 0.5045 | -0.001 | 0.052 | -0.185 | tie |
| r1_7 | covariates at every site | 0.4992 | -0.006 | 0.232 | -0.220 | tie |
| r1_5 | 3 levels | 0.4948 | -0.010 | 0.077 | -0.185 | tie (lower) |
| r1_4 | kernel 9 | 0.4889 | -0.016 | 0.230 | -0.177 | lower, beyond noise |

## Caution on the proxy, and the earlier full-length test of a bigger model
A 2,500-step proxy favors settings that learn faster (a higher learning rate, a larger model). That advantage can vanish at 20,000 steps.
The earlier full-length test (lead on a bigger model, `cruxvault/results/t434/leads/bigger-model/RESULT.md`, branch `origin/exp/t434-lead-bigger-model`): a model of 4,005,705 parameters, one seed, 20,000 steps, tied with the three seeds of the base model on the pilot board (projected board value 0.2830 against 0.2731 to 0.3050). Its linear correlation was +0.002 above the base (seed noise 0.006) and its held-out loss was equal (1.2487 against 1.2498 to 1.2511).
This does not agree with my proxy result for 1.4 million parameters (+0.024 correlation at 2,500 steps). The two tests differ in size and in length, but the proxy gain from size is the kind that can vanish at full length. So I test the proxy itself in round 2: the base and the 1.4 million parameters + learning rate 0.002 setting, each at 5,000 steps (the base is compared with the 2,500-step base and the 5,000-step gain with the 2,500-step gain).

## Round 2 plan (written before any round 2 score)
Rankings: every table from here on gives the correlation-only ranking and the ranking with the squared-error guard, the guard judged against three base seeds (seed 2 is run in this round; the guard threshold is the larger of 0.1 and 3 times the standard deviation of the three base seeds in that group).
Budget, reserved: so far 176.8; base seed 2, 12.0; four trials, 4 x 12.0 = 48.0; two 5,000-step runs, 2 x 18.0 = 36.0; total 272.8. Finals 216.0 (2 full runs 168.0 + scoring 48.0). Sum 488.8 of 500. The trial limit is now 2:00 (12 CPU-h; round 1 took at most 1:26).
| trial | setting | reason (before the score) |
|---|---|---|
| base seed 2 | none | third noise point for the proxy score and for the squared-error guard |
| r2_1 | 1.4M parameters + learning rate 0.002 | the two largest correlation gains of round 1 together; do they add up |
| r2_2 | r2_1 + 3 transformer layers | the third gain on top, to see whether the gains add up |
| r2_3 | learning rate 0.003 | the learning-rate gain (0.002) may continue; a short proxy may over-reward it |
| r2_4 | 1.45M parameters + learning rate 0.002 + weight decay 0.05 | weight decay was the one setting that kept the repressive squared error at the base level; does it repair the cost of the other two |
| r2_5 | base, 5,000 steps | proxy test: reference of the length test |
| r2_6 | r2_1 setting, 5,000 steps | proxy test: does the gain of r2_1 over the base persist at twice the length |
I dropped the combination of 1.4M and 3 layers (it is covered by r2_2) and the 4-layer test.

Prediction layout check (job 11782320, `score/r0_1.predcheck.txt`): one chr21 track predicted with 2 threads in the 3-process layout equals the stored 6-thread single-process core exactly (1,868,399 bins; maximum absolute difference 0, correlation 1.00000000). So the layout change moves no score, and round 0 and later rounds are comparable. One track only.

Submitted (names t434_hpo_<id>): base seed 2 = r0_3 (job 11783211); r2_1 1.4M + lr 0.002 (11783217); r2_2 = r2_1 + 3 layers, 1,377,479 parameters (11783225); r2_3 lr 0.003 (11783231); r2_4 (11783234); r2_5 base 5,000 steps (11783241); r2_6 r2_1 setting 5,000 steps (11783247). Note: r2_4 asked for 1.45M, but the width fit gives the same model as r2_1 (1,420,641 parameters), so r2_4 is r2_1 plus weight decay 0.05. Reserved total 272.8 of 500.
