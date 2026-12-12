#!/usr/bin/env python3
"""Blind diagnosis (issue 72): per blind track, observed counts and predicted mu through the mean-mode
conversion at thinning fractions f (counts*f, depth*f), scored against two truths on chr9+chr21.
Also count totals: observed and predicted sums, genome-wide, vs depth_reads.
-> <out>/<track>.json
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

p = argparse.ArgumentParser()
p.add_argument("--code", required=True)
p.add_argument("--cov", required=True)
p.add_argument("--pred", required=True)
p.add_argument("--track", required=True)
p.add_argument("--out", required=True)
p.add_argument("--truths", required=True, help="name=dir,name=dir")
p.add_argument("--chroms", default="chr9,chr21")
p.add_argument("--fracs", default="1,0.5,0.25,0.125,0.0625,0.03125")
a = p.parse_args()
sys.path.insert(0, f"{a.code}/tools/eic_entry")
import diag_scale as D  # noqa
import h5py
S, LP, E = D.S, D.LP, D.E

cov = S.read_cov(a.cov, a.track)
route, chroms = cov["route"], a.chroms.split(",")
sizes = LP.chrom_sizes(S.SIZES)
bl = E.load_blacklist_bins(E.asset_dir())
truths = {}
for kv in a.truths.split(","):
    k, d = kv.split("=")
    f = Path(d) / f"{a.track}.bigwig"
    if f.exists():
        truths[k] = E.load_prediction(str(f), chroms, bl)

def pad(x, n):
    y = np.zeros(n); y[: min(len(x), n)] = x[:n]; return y

obs, mu, ctl = {}, {}, {}
tot = {"obs_all": 0.0, "mu_all": 0.0}
with h5py.File(cov["observed_counts"], "r") as g, h5py.File(f"{a.pred}/counts/{a.track}.h5", "r") as h:
    for ch in g:
        if ch in h["mu"]:
            tot["obs_all"] += float(g[ch][:].astype(np.float64).sum())
            tot["mu_all"] += float(h["mu"][ch][:].astype(np.float64).sum())
    for ch in chroms:
        n = LP.ngrid(sizes[ch])
        obs[ch] = pad(g[ch][:].astype(np.float64), n)
        mu[ch] = pad(h["mu"][ch][:].astype(np.float64), n)
        if route == "chip":
            ctl[ch] = pad(S._control(cov["control"], ch)[0], n)

res = []
for src, X in (("observed", obs), ("pred", mu)):
    for f in [float(v) for v in a.fracs.split(",")]:
        c = dict(cov, depth_reads=float(cov["depth_reads"]) * f)
        tr = {ch: E.apply_blacklist(D.signal(X[ch] * f + 1e-6, X[ch] * f + 1e-6, route, ctl.get(ch), c)
                                    .astype(np.float32), bl.get(ch)) for ch in chroms}
        for tk, T0 in truths.items():
            P, T = E.align(tr, T0, chroms)
            x = np.concatenate([T[ch] for ch in chroms]).astype(np.float64)
            y = np.concatenate([P[ch] for ch in chroms]).astype(np.float64)
            m = np.isfinite(x) & np.isfinite(y)
            x, y = x[m], y[m]
            t = D.terms(x, y)
            idx = np.random.default_rng(0).choice(len(x), min(len(x), 2_000_000), replace=False)
            res.append(dict(src=src, frac=f, truth=tk, nmse=float(np.mean((x - y) ** 2) / np.var(x)),
                            r=t["r"], slope_ratio=t["slope_ratio"], scale=t["scale"],
                            spear=float(spearmanr(x[idx], y[idx])[0]),
                            mean_truth=float(x.mean()), mean_pred=float(y.mean()),
                            p99_truth=float(np.quantile(x, 0.99)), p99_pred=float(np.quantile(y, 0.99))))
rep = dict(track=a.track, route=route, assay_class=cov.get("assay_class"), depth_reads=float(cov["depth_reads"]),
           read_length=float(cov["read_length"]), frag_len=cov.get("frag_len"), totals=tot, by=res)
Path(a.out).mkdir(parents=True, exist_ok=True)
(Path(a.out) / f"{a.track}.json").write_text(json.dumps(rep, indent=1))
print(a.track, "done")
