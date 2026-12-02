#!/usr/bin/env python3
"""Conversion audit (issue 72, deep pass): one blind track, chr21, many conversion variants vs the 2019 truth.

Variants (all through diag_scale.signal, the board's mean-mode conversion, unless named otherwise):
  scored            the board's raw track (score_raw/raw/<t>/<t>.npy)
  pred_board        mu at the board covariates (must equal `scored`)
  obs_board         observed store counts at the board covariates
  obs_T / pred_T    counts * f, depth * f with f = N_T / depth_reads, N_T = lambda_bg(truth ladder) * G / d
                    (so the conversion's lambda_bg equals the truth's own ladder lambda_bg)
  predk_T           mu * k * f, k = sum(obs) / sum(mu) on chr21 (oracle total)
  pred_T_r05/_r2    ChIP: treatment/control ratio * 0.5 / * 2
  pred_T_noctl      ChIP: lambda = lambda_bg only (no control)
  obs_T_noctl       ChIP: same for the observed counts
  pred_T_exp        expectation mode (NB n from the prediction) at depth N_T
  store_signal      the store's own MACS2 signal.h5 of the same reads (real pileup, full depth)
  frag20m, cap20m   the scored tracks of the two capped boards
Per variant vs truth: pearson, spearman, mse, nmse, means in the truth's top 1 % / background (truth <=
median), share of bins tied at the variant's minimum. Plus a lag scan of obs_T vs truth (raw grid).
-> <out>/<track>.json
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

p = argparse.ArgumentParser()
p.add_argument("--code", required=True)
p.add_argument("--track", required=True)
p.add_argument("--lam-truth", type=float, required=True)
p.add_argument("--out", required=True)
p.add_argument("--chrom", default="chr21")
a = p.parse_args()
sys.path.insert(0, f"{a.code}/tools/eic_entry")
import diag_scale as D  # noqa
import h5py
S, LP, E, SFC = D.S, D.LP, D.E, D.SFC
B = "/scratch/mforooz/eicx_blind"
t, ch = a.track, a.chrom
cov = S.read_cov(f"{B}/score_raw/covariates.tsv", t)
route = cov["route"]
sizes = LP.chrom_sizes(S.SIZES)
n = LP.ngrid(sizes[ch])
bl = E.load_blacklist_bins(E.asset_dir())
blc = bl.get(ch)
truth_raw = E.bin_bigwig(f"{E.ORIGINAL_TRUTH}/{t}.bigwig", [ch])[ch].astype(np.float64)
truth = E.apply_blacklist(truth_raw, blc)
t0 = time.time()


def pad(x):
    y = np.zeros(n); y[: min(len(x), n)] = x[:n]; return y


with h5py.File(cov["observed_counts"], "r") as g, h5py.File(f"{B}/tv_blindavg/counts/{t}.h5", "r") as h:
    obs = pad(g[ch][:].astype(np.float64))
    mu = pad(h["mu"][ch][:].astype(np.float64))
    nb = pad(h["n"][ch][:].astype(np.float64))
    h5chroms = sorted(h["mu"].keys())
ctl = pad(S._control(cov["control"], ch)[0]) if route == "chip" else None
d = float(cov["frag_len"]) if route == "chip" else float(SFC.ATAC_SMOOTH_WIN)
dep = float(cov["depth_reads"])
NT = a.lam_truth * SFC.MACS2_GSIZE_HS / d
f = NT / dep
k = obs.sum() / mu.sum()
eps = 1e-6


def sig(x, c, lam_x=None):
    return D.signal(x + eps, (lam_x if lam_x is not None else x) + eps, route, ctl, c)


def noctl(x, c):
    rl = float(c["read_length"])
    lam = d * float(c["depth_reads"]) / SFC.MACS2_GSIZE_HS
    return SFC._score_pileup(SFC.box_spread(x + eps, d), None, d / (rl + SFC.SPAN_EXTRA), lam, "plug_in", "box_d")


def expect(x, nn, c):
    c2 = {kk: c[kk] for kk in ("depth_reads", "read_length", "frag_len", "control_depth_reads", "control_read_length") if kk in c}
    return SFC.signal_track(x + eps, np.maximum(nn, 1e-6), S.ROUTE_CLASS[route], ctl, c2, mode="expectation",
                            pileup="box_d", dnase_route="macs2_no_control")[0]


cT = dict(cov, depth_reads=dep * f)
V = {}
V["pred_board"] = sig(mu, cov)
V["obs_board"] = sig(obs, cov)
V["obs_T"] = sig(obs * f, cT)
V["pred_T"] = sig(mu * f, cT)
V["predk_T"] = sig(mu * k * f, cT)
if route == "chip":
    for name, s in (("r05", 0.5), ("r2", 2.0)):
        V[f"pred_T_{name}"] = sig(mu * f, dict(cT, control_depth_reads=float(cov["control_depth_reads"]) / s))
    V["pred_T_noctl"] = noctl(mu * f, cT)
    V["obs_T_noctl"] = noctl(obs * f, cT)
try:
    te = time.time()
    V["pred_T_exp"] = expect(mu * f, nb, cT)
    exp_note = f"ok {time.time() - te:.0f}s"
except Exception as ex:  # noqa
    exp_note = f"failed: {ex!r}"
if cov.get("observed_signal"):
    with h5py.File(cov["observed_signal"], "r") as g:
        V["store_signal"] = pad(g[ch][:].astype(np.float64))
raw = {k2: pad(np.asarray(v, np.float64)) for k2, v in V.items()}
for nm, folder in (("scored", "score_raw"), ("frag20m", "score_frag20m"), ("cap20m", "score_depthcap20m")):
    pth = Path(f"{B}/{folder}/raw/{t}/{t}.npy")
    if pth.exists():
        raw[nm] = pad(np.load(pth, allow_pickle=True)[()][ch].astype(np.float64))

top = truth >= np.quantile(truth, 0.99)
bg = truth <= np.median(truth)
vt = truth.var()


def metr(x):
    x = E.apply_blacklist(x, blc)
    L = min(len(x), len(truth)); x, y = x[:L], truth[:L]
    e = x - y
    return dict(pearson=float(np.corrcoef(x, y)[0, 1]), spearman=float(spearmanr(x, y)[0]),
                mse=float(np.mean(e * e)), nmse=float(np.mean(e * e) / vt), mean=float(x.mean()),
                mean_top1=float(x[top[:L]].mean()), mean_bg=float(x[bg[:L]].mean()),
                frac_at_min=float(np.mean(x <= x.min() + 1e-9)),
                pearson_asinh=float(np.corrcoef(np.arcsinh(x), np.arcsinh(y))[0, 1]))


rep = dict(track=t, chrom=ch, route=route, depth_reads=dep, frag_len=d, read_length=float(cov["read_length"]),
           control=cov.get("control"), control_depth_reads=cov.get("control_depth_reads"),
           lam_bg_board=d * dep / SFC.MACS2_GSIZE_HS, lam_bg_truth=a.lam_truth, N_truth=NT, f_truth=f,
           k_obs_over_mu_chr21=float(k), sum_mu=float(mu.sum()), sum_obs=float(obs.sum()),
           h5_chroms=h5chroms, n_bins=int(len(truth)), exp_note=exp_note,
           truth=dict(mean=float(truth.mean()), var=float(vt), mean_top1=float(truth[top].mean()),
                      mean_bg=float(truth[bg].mean()), frac_at_min=float(np.mean(truth <= truth.min() + 1e-9))))
if "scored" in raw:
    rep["pred_board_vs_scored_maxabs"] = float(np.max(np.abs(raw["pred_board"].astype(np.float32) - raw["scored"])))
rep["vs_truth"] = {k2: metr(v) for k2, v in raw.items()}
# lag scan on the raw grid: blacklisted bins dropped after the shift
keep = np.ones(n, bool); keep[blc[blc < n]] = False
lag = {}
for s in range(-4, 5):
    x = np.roll(raw["obs_T"], s)
    m = keep.copy()
    if s > 0: m[:s] = False
    if s < 0: m[s:] = False
    lag[s] = float(np.corrcoef(x[m], truth_raw[:n][m])[0, 1])
rep["lag_pearson_obs_T"] = lag
rep["seconds"] = time.time() - t0
Path(a.out).mkdir(parents=True, exist_ok=True)
Path(f"{a.out}/{t}.json").write_text(json.dumps(rep, indent=1))
print(json.dumps({k2: {m: round(v[m], 4) for m in ("pearson", "nmse", "mean_bg", "mean_top1")}
                  for k2, v in rep["vs_truth"].items()}, indent=0))
