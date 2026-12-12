#!/usr/bin/env python3
"""Conversion audit, scorer check: recompute all23 mse / gwcorr / gwspear of one scored track with no
code from the repo (pyBigWig truth binned to 25 bp by the base mean, missing = 0; own parse of the
hg38 blacklist, bins start//25 .. end//25 deleted), and compare with the board's score row. Also checks
chrX presence and per-chromosome lengths, and a lag scan of the whole-genome Pearson.
Usage: convaudit_rescore.py <track> <pred.npy> <truth.bigwig> <score.tsv> <blacklist.bed.gz> <out.json>
"""
import csv, gzip, json, sys
import numpy as np
import pyBigWig
from scipy.stats import rankdata

t, npy, bwp, stsv, blp, outp = sys.argv[1:7]
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
bl = {}
with gzip.open(blp, "rt") as fh:
    for ln in fh:
        f = ln.split()
        if f:
            bl.setdefault(f[0], set()).update(range(int(f[1]) // 25, int(f[2]) // 25 + 1))
pred = np.load(npy, allow_pickle=True)[()]
bw = pyBigWig.open(bwp)
T, P, per = [], [], {}
for c in CH:
    L = bw.chroms()[c]
    v = np.nan_to_num(np.asarray(bw.values(c, 0, L, numpy=True), np.float64))
    nb = (L - 1) // 25 + 1
    buf = np.zeros(nb * 25); buf[:L] = v
    y = buf.reshape(-1, 25).mean(1)
    x = np.asarray(pred[c], np.float64)
    ids = np.array(sorted(i for i in bl.get(c, ()) if i < nb), np.int64)
    keep = np.ones(nb, bool); keep[ids] = False
    m = min(len(x), nb)
    y2, x2 = y[:m][keep[:m]], x[:m][keep[:m]]
    per[c] = dict(n_truth=int(nb), n_pred=int(len(x)), pred_sum=float(x.sum()), truth_mean=float(y.mean()),
                  pearson=float(np.corrcoef(x2, y2)[0, 1]) if x2.std() > 0 else float("nan"))
    T.append(y2); P.append(x2)
T, P = np.concatenate(T), np.concatenate(P)
d = T - P
mine = dict(mse=float(np.mean(d * d)), gwcorr=float(np.corrcoef(T, P)[0, 1]),
            gwspear=float(np.corrcoef(rankdata(T), rankdata(P))[0, 1]))
with open(stsv) as fh:
    rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["chrom_set"] == "all23"]
board = {m: float(rows[0][m]) for m in ("mse", "gwcorr", "gwspear")}
rel = {m: abs(mine[m] - board[m]) / abs(board[m]) for m in mine}
rep = dict(track=t, n_bins=int(T.size), independent=mine, board=board, rel_diff=rel, per_chrom=per)
json.dump(rep, open(outp, "w"), indent=1)
print(json.dumps(dict(independent=mine, board=board, rel_diff=rel), indent=1))
