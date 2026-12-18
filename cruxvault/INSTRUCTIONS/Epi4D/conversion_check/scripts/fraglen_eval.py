"""Score fragment-length rules on the calibration table of fraglen_calib.py against ENCODE's own d.

usage: fraglen_eval.py fraglen_calib.tsv enc_fraglen_by_target.tsv OUT.tsv
Rules: (a) per-target ENCODE median (the current recipe); (b) the MACS2 d of the ChIP-Atlas peak file (the
shortest bed05 peak); (c) (b) when the peak file has at least NMIN peaks and (b) lies in [LO, HI] x (a), else (a);
(d) the geometric mean of (a) and (b) under the same guard. Per rule: the share of experiments within 10%, 15%,
20%, 25% of ENCODE's d, and the median and 90th percentile of |log ratio|, overall and per layout.
"""
import sys
import numpy as np, pandas as pd

src, tgt, out = sys.argv[1:4]
T = pd.read_csv(src, sep="\t")
med = pd.read_csv(tgt, sep="\t", index_col=0)
T = T[T.enc_d.notna() & T.macs_d.notna()].copy()
T["a"] = [med.loc[x, "50%"] if x in med.index and med.loc[x, "count"] >= 20 else np.nan for x in T.assay]
T = T[T.a.notna()]
rows = []


def score(name, est, g):
    r = np.abs(np.log(est / g.enc_d))
    return dict(rule=name, n=len(g), **{f"within_{p}pct": float((np.abs(est / g.enc_d - 1) <= p / 100).mean())
                                        for p in (10, 15, 20, 25)},
                median_abs_log=float(np.median(r)), p90_abs_log=float(np.quantile(r, 0.9)))


for lay, g in [("all", T)] + list(T.groupby("layout")):
    rows.append(dict(layout=lay, **score("a_target_median", g.a, g)))
    rows.append(dict(layout=lay, **score("b_macs_min_width", g.macs_d, g)))
    for nmin in (500, 1000, 2000):
        for lo, hi in ((0.67, 1.5), (0.75, 1.33)):
            ok = (g.n_peaks >= nmin) & (g.macs_d >= lo * g.a) & (g.macs_d <= hi * g.a)
            rows.append(dict(layout=lay, **score(f"c_macs_guard_n{nmin}_{lo}-{hi}", np.where(ok, g.macs_d, g.a), g)))
            rows.append(dict(layout=lay, **score(f"d_geomean_guard_n{nmin}_{lo}-{hi}",
                                                 np.where(ok, np.sqrt(g.macs_d * g.a), g.a), g)))
R = pd.DataFrame(rows)
R.to_csv(out, sep="\t", index=False, float_format="%.3f")
print(R.to_string())
