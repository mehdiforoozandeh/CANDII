# t396 iteration 2, chunk A6q: cut-down factorial for the meeting (decision D30)

Submitted 2026-11-29 19:31 UTC from kit `/project/def-maxwl/mforooz/onion_kit/SC2A6q` (`.kit_stamp`: git 85092367, dirty=0). Submit script: `/project/def-maxwl/mforooz/t396/factorial_quick/quick_submit.sh` (sha256 76e2ff09...). All 110 job ids are in `jobs.tsv` (8 train, 64 predict, 8 metrics, 6 dump, 16 fit, 8 score; the last four kinds are in the `stage` column as `predict`, `metrics`, `dump`, `fit`, `score`).

## What runs

- Arms: `count_in_count_out`, `start_in_start_out`, `start_in_count_out` (kernel head), `count_in_start_out`. Seed 0 only.
- Learning rate: 0.001. Source: the `lr` key of all four arm configs in `tools/minicandi/configs/t396/*.json` (read 2026-11-29). `train_arm.sh` writes it into `<run>/config.json`; no other key changes.
- Windows: 40,000 by `train.py --max-windows 40000`. The config keeps `windows_seen` 160000, so the batch sequence, the warmup and the cosine schedule are those of the full runs, truncated at step 5,000 of 20,000 (batch 8). At the cut, the cosine factor is about 0.1 + 0.9 x 0.5 x (1 + cos(pi x 0.25)) = 0.87 of the peak rate, so these models stopped before the decay. The run writes `CAPPED` and `DONE`. A rerun of the same command without `--max-windows` extends it to 160,000 windows from `ckpt.pt`.
- Parity: `cruxvault/results/t396/factorial/parity.tsv` shows `pass` for all four arms (one batch hash for seed 0 across arms; parameter counts 993,615 and 993,695, i.e. 8.05e-5 apart).
- Every arm runs twice, in parallel: run dirs `/project/def-maxwl/mforooz/t396/factorial_quick/runs/<arm>__<form>/seed0`. The foreman uses the copy that finishes first per arm. The two copies use the same batch stream (worker count > 0 in both; `train.py` docs).

## Forms and resources

| form | command | resources | --time | reason |
|---|---|---|---|---|
| slice | `slurm/t396/train_arm.sh ... --max-windows 40000` | `--gres=gpu:nvidia_h100_80gb_hbm3_1g.10gb:1 --cpus-per-task=2 --mem=24000M` (1 loader worker) | count_in_count_out 06:00:00; other arms 12:00:00 | 2 CPUs is the shape of the slice probes, which started 146 s after submit. The probes peaked at 10,194,824 KB MaxRSS against a 10000M limit, so memory was raised to 24000M. |
| cpu | `/project/def-maxwl/mforooz/t396/factorial_quick/train_arm_cpu.sh` (same arguments) | `--gres=none --cpus-per-task=40 --mem=160000M` (8 loader workers, 32 torch threads) | start_in_count_out 24:00:00; other arms 12:00:00 | 40 x 4000 MB per-core rule. 8 workers: `train.py` measured 0.081 s per batch with 8 workers against 0.93 s in process. |

`train_arm_cpu.sh` is `train_arm.sh` of the kit with four lines changed by `sed` in the submit script (sha256 7c77090a...): `--device cpu`, no GPU check, `WORKERS=${QUICK_WORKERS:-8}` (exported as 8), and `OMP_NUM_THREADS` = CPUs - workers. `train_arm.sh` itself has no CPU form (it hard-codes `--device cuda` and exits 2 without a GPU). The file lives on Fir only; it is not a repo file.

Every job: `--account=def-maxwl --exclude=fc10713,fc10715 --export=ALL`, names `sc_q_<stage>_<arm>_<form>`.

## Projected finish (UTC), training only

Slice, from the probes (training seconds per 2000 windows x 20):
- count_in_count_out: 452.96 x 20 = 9,059 s = 2.5 h, plus staging 69 s.
- start_in_count_out: 1422.41 x 20 = 28,448 s = 7.9 h, plus staging 139 s. 1.5 x 7.9 h = 11.9 h, so the 12 h limit is tight; a timeout resumes from `ckpt.pt` with the same command.
- start_in_start_out, count_in_start_out: not probed. Assumed no slower than the kernel head.

CPU, from the reference (130.7 CPU-h per 80,000 windows on 12 CPUs): 40,000 windows = 65.3 CPU-h = 5.4 h wall on 12 CPUs. On 40 CPUs the wall lies between 1.6 h (perfect scaling) and 5.4 h (no scaling); not measured. The reference is a read-start run; the kernel head was 3.1 x the count arm on the slice (1422.41 / 452.96), so its CPU copy got 24 h.

If the jobs start by 20:00 UTC: slice count_in_count_out about 22:40; slice kernel head about 04:10 on 2026-11-30; the CPU copies between 21:40 and 01:30 (kernel head later, unmeasured).

## Downstream chain (each `afterok` on the live job ids above it)

Per arm and copy:
1. predict: 8 shards of `slurm/onion_eval/predict.sh`, CPU, batch 8, `--cpus-per-task=8 --mem=32000M --time=12:00:00`, to `/scratch/mforooz/sc396/it2/quick/pred_store/<arm>__<form>/seed0/p256_dev`. Cost not measured for these arms; one iteration-1 count run (with the same-view requests, which are not run here) took 3.3 h per shard for 8 shards.
2. metrics: `slurm/onion_eval/score.sh` with `ONION_SCORE_PHASE=metrics`, `ONION_SCORE_DEVIANCE=1`, `ONION_KEEP_PRED_STORE=1`, `ONION_REFS_FROM=.../eval/eic_v1_2/baselines_p16`; 16 CPUs, 64000M, 3 h (iteration-1 measured 1:31:33). Writes `<run>/p256_dev/scores.json`.
3. dump (the 3 start-output arms): `slurm/t396/dump.sh model --regions all`, array 0-3, 8 CPUs, 32000M (iteration 1 peaked at 19.5 GiB), 6 h, to `/scratch/mforooz/sc396/it2/quick/arrays/<arm>__<form>/seed0`. Gate (a) is enforced inside the tool (exit 3, no file above 1e-4).
4. fit: `slurm/t396/calib_cov.sh fit --fit-regions odd` and `even`, 4 CPUs, 16000M, 6 h; `--arrays` for a start-output arm, `--ref-pred-store` for `count_in_count_out`. Output `/project/def-maxwl/mforooz/t396/factorial_quick/fits/<arm>__<form>_seed0_<half>.npz`.
5. score: `slurm/t396/score_spaces.sh records --regions all pair --rho-odd --rho-even`, array 0-3, 4 CPUs, 16000M, 6 h, to `/project/def-maxwl/mforooz/t396/factorial_quick/records/<arm>__<form>/seed0_<shard>.jsonl`. Spaces: overlap_count and sum_1kb_count (native and calibrated), start_sum (native, start-output arms only), each with its pseudoreplicate floor.

Truth arrays: `/scratch/mforooz/sc396/truth` (43 files, checked 2026-11-29).

## 30-minute progress check

```bash
ssh -o BatchMode=yes fir 'squeue -u mforooz -h -o "%i %j %T %M" | grep sc_q_train; for d in /project/def-maxwl/mforooz/t396/factorial_quick/runs/*/seed0; do echo "$d $(tail -1 $d/log.jsonl 2>/dev/null | cut -c1-160)"; done'
```

Rate = `windows_seen / wall_seconds` of the last line; projected training wall = 40,000 / rate. A missing `log.jsonl` after 30 minutes of RUNNING: read `<run>/train_<job>.out`.

## Collect the score table (foreman)

When the `score` jobs of `jobs.tsv` are COMPLETED, this takes per arm the first copy with 4 record files (slice first, else cpu), writes the table and the gate (b) check, and prints the headline rows:

```bash
ssh -o BatchMode=yes fir 'Q=/project/def-maxwl/mforooz/t396/factorial_quick; KIT=/project/def-maxwl/mforooz/onion_kit/SC2A6q; R=(); for a in count_in_count_out start_in_start_out start_in_count_out count_in_start_out; do for f in slice cpu; do n=$(ls $Q/records/${a}__$f/seed0_*.jsonl 2>/dev/null | wc -l); if [ "$n" = 4 ]; then R+=($Q/records/${a}__$f/seed0_*.jsonl); echo "$a: $f"; break; fi; done; done; bash $KIT/slurm/t396/score_spaces.sh $KIT table --records "${R[@]}" --out $Q/table > $Q/table.log 2>&1; bash $KIT/slurm/t396/score_spaces.sh $KIT check --records "${R[@]}" --out $Q/check.tsv > $Q/check.log 2>&1; cat $Q/check.tsv; head -1 $Q/table/table.tsv; grep -P "\tnative\t" $Q/table/table.tsv | grep -P "\tall\t" | grep -P "\tscorable\t|\tH3K36me3\t"'
```

One seed per arm gives no seed range, so `seed_range` is 0 and `every_seed_above` compares single runs. Any effect must be read against the pseudoreplicate floor and against the iteration-1 seed range of the full runs, not against this table alone.
