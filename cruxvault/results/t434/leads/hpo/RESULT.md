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

## Round 2, interim (2026-12-19): what finished, what timed out
Finished: base seed 2 (r0_3), r2_2, r2_4, r2_5 (base at 5,000 steps). Timed out: r2_1 and r2_3 during training, r2_6 during prediction. Slow nodes caused it: the same step took 6.3 s (r2_1, step 1,100 of 2,500 after 6,922 s), 3.0 s (r2_3, step 2,100 after 6,267 s) and 1.5 s (r2_6) against about 0.3 to 0.8 s on the round-1 nodes.
Where each stopped (files on Fir): r2_1 trained to step 1,100 of 2,500 (checkpoint kept); r2_3 to step 2,100 of 2,500 (checkpoint kept); r2_6 finished training (5,000 steps, DONE) and wrote 39 of 43 predictions.
Rerun only what is missing, under new job names (`gate.py rerun`): a resume of training is exact on CPU (train.py documents it), a finished run skips training, and finished predictions are skipped. The five nodes seen to be slow (fc30603, fc30567, fc30607, fc30556, fc30557) are excluded. Reruns: r2_6 limit 0:45 (4.5 CPU-h), r2_1 limit 2:30 (15.0), r2_3 limit 2:00 (12.0). Reserved 304.3 of 545.
The PI raised the cap from 500 to 545 CPU-h for reruns (2026-12-19). Finals reservation stays 216 (2 full runs 168 + scoring 48); a full run on a slow node (3 times slower than the best) could time out at 7 h and would then resume from its checkpoint under a new job name; that needs reserve (545 - 304.3 - 216 = 24.7 CPU-h left now).

## Amendment 1 (2026-12-19, after the round 1 scores were seen): squared-error guards
Reason. A diagnosis finished today by another lead (`origin/exp/t434-lead-height-shift`, `DIAGNOSIS.md`, sections 1 and 2) found that the overall peak height of this model varies between training runs by 26% to 47% at equal held-out loss, and that this alone moves squared error by 20% to 35%. So the squared error of one run against one other run is mostly height, not skill. My rule 2 guard in round 1 blocked three correlation winners on a raw one-run squared error in the repressive group. That is a change of the rule after round-1 scores were seen; it was caused by this finding, not by my wish to pass a trial. Both readings are shown below.
New rule: no setting is blocked on a raw one-run squared error. The proxy guard and the finalists' guard use the height-matched squared error: log(1 - r^2) per experiment, which is the squared error over variance after the best linear map a + b x of the prediction fitted to the truth (height and offset fitted per experiment), computed from the stored correlation (`analyze.py`; no new prediction job). This is simpler than the diagnosis lead's swap method and it removes more than height (it also removes an offset), so it is a reading of ranking skill, not of the final board's squared error. The median best slope is shown beside it (1 is the right height). A setting fails the guard when its repressive or accessibility height-matched value is worse than the mean of the three base seeds by more than the larger of 0.05 and 3 standard deviations of the three base seeds. The raw squared error is reported for information. The full-run rule (rule 5) judges squared error with the best slope beside it, not on the raw value alone.
Base seeds (three): proxy score 0.5052, 0.5131, 0.5030, mean 0.5071, standard deviation 0.0053 (replaces the one-pair estimate 0.0056; the win threshold is the base mean + 2 x 0.0053 = 0.5177, and 0.5164 against seed 0 alone; the same trials qualify).

## Rounds 1 and 2: both rankings (`analysis.tsv`, `scores_round*.tsv`)
Raw = mean log squared error over variance (repressive group; base seeds 0.060, 0.054, 0.188, mean 0.101). Matched = mean of log(1 - r^2) (repressive; base seeds -0.115, -0.121, -0.100, mean -0.112). Old guard: raw worse than base mean by more than max(0.1, 3 sd = 0.225), so above 0.326. New guard: matched worse than base mean by more than 0.05. Lower is better for both.
| trial | setting | proxy score (corr. only rank) | median best slope | repressive raw | repressive matched | old guard | new guard |
|---|---|---|---|---|---|---|---|
| r1_8 | 1.4M parameters | 0.5295 (1) | 0.69 | 0.318 | -0.128 | pass | pass |
| r2_2 | 1.4M + lr 0.002 + 3 layers | 0.5244 (2) | 0.79 | 0.339 | -0.149 | fail | pass |
| r2_4 | 1.4M + lr 0.002 + wd 0.05 | 0.5227 (3) | 0.57 | 0.509 | -0.135 | fail | pass |
| r1_1 | lr 0.002 | 0.5224 (4) | 0.75 | 0.226 | -0.136 | pass | pass |
| r1_3 | 3 layers | 0.5199 (5) | 0.56 | 0.443 | -0.123 | fail | pass |
| r1_6 | hidden share 0.4 to 0.9 | 0.5086 | 0.87 | 0.192 | -0.110 | pass | pass |
| r1_2 | weight decay 0.05 | 0.5045 | 0.77 | 0.052 | -0.109 | pass | pass |
| r1_7 | covariates at every site | 0.4992 | 0.83 | 0.232 | -0.100 | pass | pass |
| r1_5 | 3 levels | 0.4948 | 0.95 | 0.077 | -0.100 | pass | pass |
| r1_4 | kernel 9 | 0.4889 | 0.79 | 0.230 | -0.093 | pass | pass (lower in correlation beyond noise) |
| base | seeds 0, 1, 2 | 0.5052, 0.5131, 0.5030 | 0.80, 0.82, 0.95 | 0.060, 0.054, 0.188 | -0.115, -0.121, -0.100 | | |
| r2_5 | BASE at 5,000 steps (reference of the length test) | 0.5289 | 0.81 | 0.219 | -0.120 | | |
Reading. The correlation-only ranking and the ranking under the new guard are the same: the best five are 1.4M parameters, the three-setting combination, the weight-decay combination, learning rate 0.002 and 3 layers, all above the win threshold 0.5177. Under the old raw guard, three of them would be blocked. The matched squared error does not differ between winners and base beyond the base seed range (-0.100 to -0.121), apart from small gains (-0.123 to -0.149).
The length test so far: the plain base at 5,000 steps scores 0.5289, which equals the best 2,500-step trial (0.5295) and is 0.022 above the 2,500-step base mean. So most of the gain that the 2,500-step proxy gives to size and to learning rate is also given by simply training twice as long. Whether the gain of the 1.4M + lr 0.002 setting persists at 5,000 steps is the question for r2_6 (job below). The finalists are not chosen before r2_6 is in.
Combinations do not add: r2_2 (0.5244) and r2_4 (0.5227) are not above r1_8 alone (0.5295); r2_1 (1.4M + lr 0.002) is pending.

Reruns submitted: r2_6 job 11808903, r2_1 job 11808908, r2_3 job 11808911 (names t434_hpo_<trial>_rerun1).

## Round 2, complete (2026-12-19; `scores_round2.tsv`, `analysis.tsv`)
Reruns: the logs show "resume: step 996 (r2_1) and step 1,678 (r2_3) of 2,500" and "skip: DONE exists" (r2_6), and no failed prediction. All three have 43 experiments. (The state column of `scores_round2.tsv` shows the first job, TIMEOUT; the scores come from the reruns.) Each resume restarted from the last saved checkpoint, before the step where the first job stopped; the training is exact on CPU by design, which I did not test on these nodes.
Proxy score (group-mean correlation, chr21, 43 experiments), median best slope, repressive matched squared error (log(1 - r^2); base seeds -0.115, -0.121, -0.100):
| trial | setting | steps | proxy score | by group: sharp / broad / repressive / accessibility | median slope | repressive matched |
|---|---|---|---|---|---|---|
| base, 3 seeds | none | 2,500 | 0.5052, 0.5131, 0.5030 (mean 0.5071, SD 0.0053) | | 0.80, 0.82, 0.95 | -0.115, -0.121, -0.100 |
| r1_8 | 1.4M parameters | 2,500 | 0.5295 | 0.664 / 0.539 / 0.322 / 0.592 | 0.69 | -0.128 |
| r2_1 | 1.4M + lr 0.002 | 2,500 | 0.5285 | 0.674 / 0.546 / 0.336 / 0.558 | 0.77 | -0.138 |
| r2_3 | lr 0.003 | 2,500 | 0.5249 | 0.666 / 0.537 / 0.333 / 0.564 | 0.66 | -0.135 |
| r2_2 | 1.4M + lr 0.002 + 3 layers | 2,500 | 0.5244 | 0.657 / 0.544 / 0.348 / 0.548 | 0.79 | -0.149 |
| r2_4 | 1.4M + lr 0.002 + wd 0.05 | 2,500 | 0.5227 | 0.658 / 0.539 / 0.332 / 0.561 | 0.57 | -0.135 |
| r2_5 | base | 5,000 | 0.5289 | 0.671 / 0.531 / 0.319 / 0.594 | 0.81 | -0.120 |
| r2_6 | 1.4M + lr 0.002 | 5,000 | 0.5434 | 0.679 / 0.537 / 0.333 / 0.624 | 0.67 | -0.137 |

## Key question: does tuning survive longer training?
1. At 5,000 steps the tuned setting beats the unchanged model: 0.5434 against 0.5289, a gain of +0.0145. Noise: there is one base run at 5,000 steps, so I use the 2,500-step SD of the three base seeds, 0.0053, as the best available noise (it may be different at 5,000 steps). A win needs more than 2 SD = 0.0106. The gain is 2.7 SD, a win by that yardstick but a narrow one (1.4 times the threshold). The gain is spread over the groups: +0.008 sharp active, +0.006 broad active, +0.014 repressive, +0.030 accessibility. The height-matched squared error is also better (all experiments -0.476 against -0.454). The raw reading is not shown as a guard (Amendment 1).
2. The gain shrinks with length but does not vanish. Same setting: +0.0214 at 2,500 steps (0.5285 against the base mean 0.5071; 4.0 SD) and +0.0145 at 5,000 steps (2.7 SD). That is a drop of a third. The difference between the two gains, 0.007, is 1.3 SD, so the shrinkage itself is inside the noise.
3. Training twice as long helps the base by +0.022 (0.5071 to 0.5289, 4.1 SD) and the tuned setting by +0.015. Going to 20,000 steps is a further factor of 4. If the trend continues, the gain at 20,000 steps is smaller than +0.0145 and may be inside the noise. The bigger-model lead found a tie at full length for a 4 million parameter model with learning rate 0.001; it did not test learning rate 0.002 and did not test 1.4 million parameters.
4. No other round-2 setting beats r2_1 or r1_8. Combinations do not add (r2_2, r2_4 below r2_1); the higher learning rate 0.003 (r2_3) is at 0.5249, so the learning-rate gain saturates near 0.002.
5. Taller peaks: the median best slope drops from 0.81 (base, 5,000 steps) to 0.67 (tuned). The height-shift diagnosis says that taller peaks raise correlation of the unrendered core. My score uses the rendered correlation, which that diagnosis found to move little (+0.005 to +0.007). Part of the gain may still be height; I did not separate it.

## Recommendation (the PI decides)
(b) One full 20,000-step run of the single best setting, 1.4 million parameters + learning rate 0.002 (the only tuned setting with a 5,000-step confirmation), scored on chr8 and chr21 against the three stored base seeds. Reason: a gain of +0.0145 at 5,000 steps is real but small and shrinking; a second configuration has no 5,000-step support (r1_8 equals r2_1 at 2,500 steps and adds nothing); a full run is the only test that settles whether the gain survives. Reserved 84 + 24 = 108 CPU-h, so total 304.3 + 108 = 412.3 of 545. (a) is the option if the PI treats a shrinking gain of this size as not worth the model change: it saves 108 to 216 CPU-h. (c) as planned (two full runs, 216) adds a second configuration that has no better evidence than r1_8. If the PI wants a stronger test, the remaining budget (545 - 412.3 = 132.7 CPU-h) pays for a second seed of the same setting (108): then the full-length gain has its own seed noise, not only the three stored base seeds. The decision rule 5 applies to the full run: gain over the three-seed baseline above 2 times the seed noise, no group losing more than 2 times its seed noise in correlation, squared error judged with the best slope beside it. The winner is chosen on the validation experiments, so its score is optimistic.
Nothing submitted. CPU-h reserved 304.3. Used about 185: 167.6 CPU-h summed from the `cpu_h_used` column of the three score tables (sacct, first jobs including the timed-out ones), plus the three reruns (elapsed 0:10, 1:07, 1:08 on 6 CPUs = 14.5) and about 3 for the smoke and check jobs.

## Full run: the decision (2026-12-19, written before any full-run score)
Decision by the coordinator, inside the approved plan and budget: option (b). One full run, seed 0, of the setting 1.4 million parameters (1,420,641) + learning rate 0.002, 20,000 steps, 160,000 windows, batch 8, every other setting equal to the base. No chr1, no second seed and no second configuration now; those are questions for the PI after this result.
Chain (slow-node protection; the five known slow nodes fc30603, fc30567, fc30607, fc30556, fc30557 are excluded in every job): (1) training, 12 CPUs, 7 h, 84 CPU-h reserved; (2) a resume job, afterany of (1), 12 CPUs, 7 h, 84 CPU-h reserved: it resumes from the checkpoint if (1) timed out and exits at once if the run is done; (3) prediction and scoring on chr8 and chr21, afterok of (2), 12 CPUs, 3:30 h, 42 CPU-h reserved (sized for a node 3 times slower than the best: about 1.2 h expected on a fast node, 3.7 h at 3 times slower is the edge). The scoring job also scores the three stored base seeds with the same script. Reserved total: 304.3 + 84 + 84 + 42 = 514.3 of 545 CPU-h. If (2) also times out, a third resume job (84) does not fit in the cap; I will report instead of submitting.
Expected duration: base full runs took 1.9 to 5.3 h on 12 CPUs; a 1.4M model costs 1.26 times more per step: about 2.4 to 6.7 h for training, 1.0 to 1.5 h for prediction.

Full-run rule (rule 5, restated):
1. Data: the 43 validation experiments, chr8 and chr21, model alone (no blend, no ridge), one scorer (`score_trial.py`) for the run and for the three stored base seeds.
2. Score: group-mean correlation (mean of the four mark-group means of the Pearson correlation of the rendered 25 bp track). Seed noise: the standard deviation of that score over the three stored base seeds (a sample of three; its own uncertainty is large, stated in the report).
3. Win in correlation: the full run's score exceeds the mean of the three base seeds by more than 2 times that seed noise.
4. Group guard: no mark group (sharp active, broad active, repressive, accessibility) loses correlation against its three-seed mean by more than 2 times that group's seed standard deviation.
5. Squared-error guard (Amendment 1): never judged on the raw value alone. The height-matched squared error, mean of log(1 - r^2) per group, must not be worse than the three-seed mean by more than the larger of 0.05 and 3 seed standard deviations, in any group. The raw log squared error over variance and the median best slope are printed beside it (a slope below 1 means peaks too tall; the diagnosis of the height shift says this alone moves squared error by 20% to 35%).
6. Verdict: win = 3, 4 and 5 all hold. Tie = gain inside 2 seed noise. A gain that fails 4 or 5 is reported as a mixed result with the failing group named.
7. Selection used the validation experiments (the winner was picked from 21 proxy runs scored on the same 43 validation experiments), so any validation gain is optimistic. The full run is one seed. A win is a direction; adopting the setting in the recipe is the PI's decision.

## Full run: the result (2026-12-20)
Jobs, all COMPLETED, not to be resubmitted: training 11821343 (02:30:34, 12 CPUs), resume
11821348 (00:00:42, it found the run finished), prediction and scoring 11821353 (02:08:51).
`score/r2_1_full.run.json`: param_count 1420641, steps 20000, windows_seen 160000, seed 0,
n_resumes 0, last_heldout_loss 1.2464044972615689, host fc30611. Scores:
`score/r2_1_full__s0.tsv`, `score/base_full__s0.tsv`, `s1`, `s2`. One scorer for all four, as
rule 1 requires: `job.sh fullscore` calls the same `score_trial.py` with the same targets file
and the same `chr8,chr21` for the run and for the three stored base seeds
(`/scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed{0,1,2}/val`). `full_rule.py` recomputes
every figure below from those four tables; its group means use the same group file and the same
expressions as `analyze.py`, which was written before the result existed.

### Verdict: TIE
Rule 3 does not hold. The gain is 1.0730 seed noise, and the rule needs more than 2. Rules 4 and
5 both hold, in every group, so there is no failing group to name.

### Rule 3, the score
Group-mean correlation (mean of the four mark-group means):

| run | group-mean correlation |
|---|---|
| r2_1_full seed 0 | 0.55184390124457527 |
| base seed 0 | 0.54978125418417167 |
| base seed 1 | 0.5080889725991441 |
| base seed 2 | 0.5304967875789004 |
| base mean | 0.52945567145407202 |
| base standard deviation (sample, n = 3) | 0.02086563030512955 |

Gain 0.022388229790503256. Seed noise 0.02086563030512955. Gain in seed noise: 1.072971650657464.
The threshold is 2, so this is a tie under rule 6.

### Rule 4, the group guard (correlation)
A group fails if its delta is below -2 times its own seed standard deviation. Every group gained.

| group | n | full run | base mean | base SD | delta | delta / SD |
|---|---|---|---|---|---|---|
| sharp active | 12 | 0.70463184309010374 | 0.70248561846252522 | 0.0016266753252537375 | +0.0021462246275785191 | +1.3194 |
| broad active | 13 | 0.52463155813650775 | 0.51797568248167469 | 0.0032175495305602222 | +0.0066558756548330544 | +2.0686 |
| repressive | 6 | 0.29920073215214704 | 0.2741515605471076 | 0.026516011707932937 | +0.025049171605039444 | +0.9447 |
| accessibility | 1 | 0.67891147159954246 | 0.62320982432498073 | 0.10538752548818293 | +0.055701647274561727 | +0.5285 |

Base seeds per group: sharp active 0.70428135459637808, 0.70206479485576023,
0.70111070593543734; broad active 0.51780543609227092, 0.51484663593804914,
0.52127497541470391; repressive 0.24369949476291092, 0.29213488268798904, 0.28662030419042284;
accessibility 0.73333873128512661, 0.52330957691477809, 0.61298116477503739.

### Rule 5, the squared-error guard
Height-matched squared error, mean of log(1 - r^2) per group. Lower is better. A group fails if
its delta is above max(0.05, 3 SD). Every group improved, so none is near its threshold.

| group | full run | base mean | base SD | delta | threshold | pass |
|---|---|---|---|---|---|---|
| sharp active | -0.81742968990340592 | -0.80601896038384124 | 0.0022373614365724728 | -0.011410729519564677 | 0.050000000000000003 | yes |
| broad active | -0.40473219871397598 | -0.39139322889540978 | 0.0035372140404775557 | -0.013338969818566193 | 0.050000000000000003 | yes |
| repressive | -0.10934382174923458 | -0.089596892758438837 | 0.016819612792460685 | -0.019746928990795748 | 0.050458838377382055 | yes |
| accessibility | -0.61789275462171023 | -0.52097570422077977 | 0.22993914605450186 | -0.09691705040093046 | 0.6898174381635056 | yes |

The raw figure and the median best slope beside it, as rule 5 requires. Raw is the mean of
log(squared error over variance) per group.

| group | raw, full run | raw, base mean | raw, base seeds | median best slope, full run | median best slope, base seeds |
|---|---|---|---|---|---|
| sharp active | 0.24025987925096678 | 0.22301717243515551 | 0.16204981710507968, 0.20269639338907908, 0.30430530681130774 | 0.62932027190677609 | 0.68201004834753443, 0.60700718506451667, 0.52455292745805238 |
| broad active | 0.59404671243306473 | 0.16771004232054296 | -0.05690529307876073, 0.66698192384464294, -0.10694650380425337 | 0.46723540334424851 | 0.84234355183128773, 0.32153746843293862, 1.1177711615959658 |
| repressive | 0.4682871120970355 | 0.16795043193334849 | 0.15756975025748404, 0.17022320636910251, 0.17605833917345895 | 0.47395475661851816 | 0.81181239960291895, 0.93628485138133122, 0.80859576639995057 |
| accessibility | -0.38587936601108291 | -0.28480946024006765 | -0.31965645995148873, -0.23096691768771896, -0.30380500308099528 | 2.2206189855229037 | 3.3090656022293845, 1.9571492019525585, 2.2033551402123499 |

Over all 43 experiments: height-matched -0.50744445378083647 against a base mean of
-0.49306256377189328; raw 0.23710674487336492 against a base mean of 0.054977913366098301;
median best slope 0.61554980454243879 against 1.008164741256609, 0.77066181928343536,
0.92917231236245423. The raw figure is worse in every group and the slope is below every base
seed. The run's peaks are taller than the base's, and the height-matched figure says the shape
is better once that height is absorbed. This is the split Amendment 1 was written to keep
visible, and it is the whole of the raw worsening I can see here.

### What the determinism result of 2026-12-20 does to Amendment 1
A control retrain of the unchanged model at seed 0 reproduced the stored seed 0 checkpoint
byte-identically. Amendment 1 was motivated by a worry that peak height drifts between reruns of
the same configuration. That worry is now falsified in the rerun-at-fixed-seed form, so one of
the amendment's motivations is gone. It is not falsified in the across-seed form, which is the
form the amendment's threshold actually uses: the three stored base seeds have median best
slopes 1.008164741256609, 0.77066181928343536 and 0.92917231236245423, a spread of 0.24 in
slope at one unchanged configuration. So the amendment's seed-standard-deviation threshold keeps
its basis, and I did not change it. What determinism does change is the reading of the raw
figure: the candidate's low slope (0.61554980454243879 over all experiments, below every base
seed) is a reproducible property of this configuration at this seed, not rerun noise, so the raw
worsening should be read as a real calibration shift of the candidate and not dismissed. That
reading makes Amendment 1 more conservative here, not less: the guard still passes, and the raw
figure that the amendment keeps beside it is now trustworthy enough to count against the
setting. Changing the amendment is the PI's call; I applied it as written.

### Two readings of rule 2 I had to choose between
The rule says "the 43 validation experiments" in clause 1 and "the four mark-group means" in
clause 2. These do not agree. 11 of the 43 experiments sit in a fifth group in the group file
`cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv`, "other acetylation / H2A.Z"
(C17M04, C17M19, C23M03, C23M07, C23M34, C27M03, C27M13, C32M08, C32M12, C46M10, C46M35). They
enter no mark group, so the score rests on 32 of the 43. I took the reading that `analyze.py`
and `gate.py` implement, both written before the score existed, and both the source of every
proxy number earlier in this file. The three readings:

| reading | full run | base mean | base SD | gain / SD | rule 3 |
|---|---|---|---|---|---|
| four mark-group means (applied) | 0.55184390124457527 | 0.52945567145407202 | 0.02086563030512955 | 1.0730 | tie |
| five group means | 0.56229227810246918 | 0.5452048533663757 | 0.017366568995282515 | 0.9839 | tie |
| flat mean over all 43 | 0.56732213670332021 | 0.56097320633933001 | 0.0026932857484947823 | 2.3573 | win |

The flat mean is not an allowed reading: clause 2 defines the score as the mean of the four
mark-group means, and I may not substitute a metric. I record it because it is the one reading
that flips the verdict, and because it shows where the verdict comes from. The group-mean score
is dominated by its small groups. Accessibility holds one experiment, C03M02 (DNase-seq), and
its seed standard deviation 0.10538752548818293 is 5 times the next largest. Weighting that one
experiment as a quarter of the score is what makes the seed noise 0.0209 instead of 0.0027.

### What this does not establish
One seed, one configuration, one full-length run. The setting was picked from 21 proxy runs
scored on the same 43 validation experiments, so any validation gain is optimistic; rule 7 says
so, written before the score. The gain is positive in all four groups and in every reading, but
it is inside the seed noise of the metric the rule names, so the run does not show that the
setting beats the unchanged model at full length. It also does not show the setting is worse.
A second seed of the candidate would give the full-length arm its own noise instead of borrowing
the base's; nothing here was run to decide that. Adopting the setting in the recipe is the PI's
decision.
