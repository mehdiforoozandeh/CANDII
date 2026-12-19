# Hyperparameter search for miniCANDI: brief for a search agent

You are one of four search agents. Each agent has its own copy of this folder and its own search
stance (file `STANCE.md`). You do not run any training. You write trial requests. A fixed script
(the gate) checks each request, trains the model on a cluster, and puts a score table in this
folder before the next round.

Do not load any skill. Skip any house rule about how to end a message.

## The model

miniCANDI predicts epigenomic signal tracks (histone ChIP-seq, DNase-seq, ATAC-seq) at 25 bp
resolution from the other assays of the same cell type, the DNA sequence, and the mean of the
target assay over other cell types. The data are the public ENCODE Imputation Challenge data.
The model is a 1-D U-Net with a transformer at the bottleneck: 993,615 parameters, 36 tracks,
windows of 1,024 bins (25.6 kb), batch 8.

Files to read:
- `arch.json`: the base model in numbers (blocks, parameter counts, tensor shapes).
- `code/unet.py`: the model. `code/components.py`: its blocks. `code/mm_head.py`: the output head.
- `code/train.py`: the optimizer and the learning-rate schedule (see its module docstring).
- `code/losses.py`: the loss and the loss weights. `code/dataset.py`: the masking (search for
  `mask_prob_range`, `bin_mask_frac`, `same_view_prob`).
- `space.json`: the ONLY settings that you may change, each with its type, its range or choices,
  and the base value.
- `scores/`: the score tables of the earlier rounds (empty before round 1), and `scores/NOISE.md`
  when the noise of the proxy is known.

## The trial proxy

One trial = one training run of 5,000 steps at batch 8 (40,000 windows; a full run has 160,000),
seed 0, on the full training set, with the full learning-rate schedule compressed to that length.
The trained model then predicts 43 validation experiments on chromosome 21. A trial costs about
15 to 20 CPU-hours. The whole search has a hard budget, so each round has few trials.

Score columns (one row per trial):
- `proxy_score`: the mean, over four mark groups, of the mean Pearson correlation between the
  predicted and the observed 25 bp signal. Higher is better. This is the number to raise.
  The groups are sharp active marks, broad active marks, repressive marks, and accessibility.
- `correlation_<group>` and `log_mse_over_var_<group>`: the same per group, and the log of the
  squared error over the variance of the observed track (lower is better).
- `heldout_loss`: the training loss on held-out training windows (lower is better).
- `param_count`, `cpu_h_used`, `params` (the settings that differ from the base).

A short run favors settings that learn fast. Keep this bias in mind: the two best settings will
get a full run later, and a setting that only looks good in a short run will fail there.

## What you write, each round

In the folder `requests/`, at most the number of files that the round message states. Name them
`r<round>_1.json`, `r<round>_2.json`, in your order of preference. Each file is exactly:

    {"params": {"<key>": <value>, "<key>": <value>}}

- Use only keys of `space.json`. A key that you leave out keeps its base value.
- Numbers must be inside `min` and `max`. A choice must be one of `choices`.
- No other top-level field. No comment. No text.

In the folder `reasons/`, one file `r<round>.md`: for each request, two or three sentences that say
what you expect and why, and what you learned from the earlier tables.

## What the gate rejects

- A key that is not in `space.json`, a wrong type, a value out of range.
- A model above 1,490,422 parameters (1.5 times the base) or below 300,000.
- A model whose forward cost is above 1.5 times the base (for example fewer levels together with
  a larger budget and a larger kernel).
- A combination that the model code refuses.
- A config that is equal to an earlier trial. The base config is already measured: do not ask for it.
- Requests above the cap of the round.

A rejected request is lost for the round, so check your values against `space.json`.

## Limits

Read only the files inside this folder. Do not try to reach the cluster, the data, or the
network. Do not write outside `requests/` and `reasons/`. The sequence (DNA) encoder and the cross-cell inputs are outside this search.
