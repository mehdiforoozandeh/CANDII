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
