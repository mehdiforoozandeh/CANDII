#!/usr/bin/env python3
"""Conversion audit, MOESM4 path: does the peak mask of the QN step carry the depth error?
For one track: peaks called with the board's own caller (ladder_probe callpeaks; thresh 2, max gap = read
length, min length = d) on (a) the board's raw track and (b) the single-end reprocessed truth before QN
(the truth's own analogue at its own depth). Then the board's raw track is quantile normalized with mask
(b), and the all23 mse / gwcorr of both QN tracks (own mask = the board's qn npy; truth-analogue mask)
are computed against the qnorm truth with the repo's loader (E.load_prediction, E.align).
Usage: convaudit_qnmask.py <code> <track> <out_dir>
"""
import argparse, json, sys
from pathlib import Path
import numpy as np

code, t, out = sys.argv[1:4]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as S  # noqa
LP, E = S.LP, S.E
B = "/scratch/mforooz/eicx_blind/score_raw"
cov = S.read_cov(f"{B}/covariates.tsv", t)
o = Path(out); o.mkdir(parents=True, exist_ok=True)
se = f"/scratch/mforooz/onion/eic/truth/se_unnormalized/{t}.bigwig"
pk_se = o / f"{t}.se_peaks.bed"
LP.cmd_callpeaks(argparse.Namespace(x=se, out=str(pk_se), thresh=2.0, max_gap=float(cov["read_length"]),
                                    min_len=float(cov["frag_len"]), cap=S.PEAK_CAP[cov["route"]]))
qn_se = o / f"{t}.qn_semask.npy"
LP.cmd_qnorm(argparse.Namespace(x=f"{B}/raw/{t}/{t}.npy", mask=str(pk_se), ref=f"{S.QN_REF}/ref_{t[3:]}.npz",
                                out=str(qn_se), verify="", sizes_from=S.SIZES))


def iv(p):
    d = {}
    for ln in open(p):
        f = ln.split()
        d.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return d


def cover(d, c, L):
    m = np.zeros(L, bool)
    for s, e in d.get(c, []):
        m[s // 25: (e + 24) // 25] = True
    return m


sizes = LP.chrom_sizes(S.SIZES)
A, Bm = iv(f"{B}/peaks/{t}.bed"), iv(pk_se)
inter = na = nb_ = 0
for c in LP.CHROMS:
    L = LP.ngrid(sizes[c]); x, y = cover(A, c, L), cover(Bm, c, L)
    inter += int((x & y).sum()); na += int(x.sum()); nb_ += int(y.sum())
bl = E.load_blacklist_bins(E.asset_dir())
truth = E.load_prediction(f"/scratch/mforooz/onion/eic/truth/qnorm/{t}.bigwig", E.CHROMS, bl)
res = {}
for nm, p in (("qn_ownmask_board", f"{B}/qn/{t}/{t}.npy"), ("qn_truthanalogue_mask", str(qn_se))):
    P, T = E.align(E.load_prediction(p, E.CHROMS, bl), truth, E.CHROMS)
    x = np.concatenate([P[c] for c in E.CHROMS]).astype(np.float64)
    y = np.concatenate([T[c] for c in E.CHROMS]).astype(np.float64)
    res[nm] = dict(mse=float(np.mean((x - y) ** 2)), gwcorr=float(np.corrcoef(x, y)[0, 1]), nmse=float(np.mean((x - y) ** 2) / y.var()))
rep = dict(track=t, peak_bins_board=na, peak_bins_se_truth=nb_, peak_bins_overlap=inter,
           jaccard=inter / max(na + nb_ - inter, 1), scores_vs_qnorm_truth=res)
(o / f"{t}.qnmask.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1))
