"""Blend-fix lead: the candidate forms on the left-out training libraries and the validation proxies.
Run from the repo root:  python cruxvault/results/t434/leads/xcell-blendfix/analyze.py <scores subdir> [...]
Reads scores/<subdir>/*.tsv (blendfix.py score). Writes tables/<subdir>_{per_library,summary}.tsv."""
import glob, sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from tools.t406 import recipe as T6

H = "cruxvault/results/t434/leads/xcell-blendfix/"
M8 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
ERR = [m for m in M8 if m not in ("gwcorr", "gwspear")]
FIELD = ["model", "blend_0.625", "blend_0.25", "ridge", "qmap_blend_0.25", "qmap_blend_0.625", "qmap_ridge",
         "top1scale_blend_0.25", "lowonly_blend_0.25", "meanfix_blend_0.25", "qmapridge_blend_0.25",
         "coreridge", "coreridge_blend_0.25", "coreridge_blend_0.625"]


def load(sub):
    S = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(H + f"scores/{sub}/*.tsv"))])
    S["group"] = [T6.mark_group(a, c) for a, c in zip(S.assay, S.assay_class)]
    return S


def per_library(S, fit=None, field=FIELD):
    """One row per (track, form): r, best slope, factor by the recipe's rule on `fit` (default: S itself,
    other cell types), error measures at that factor and at factor 1, and the combined rank in `field`."""
    fit = S if fit is None else fit
    F1 = fit[fit.rho == 1.0]
    R1 = S[S.rho == 1.0].set_index(["track", "form"])
    rows = []
    for (t, f), d in S.groupby(["track", "form"]):
        d = d.sort_values("rho")
        m0 = R1.loc[(t, f)]
        pool = F1[(F1.form == f) & (F1.cell != m0.cell)]
        pool = pool[[m0.group in T6.group_members(a, c) for a, c in zip(pool.assay, pool.assay_class)]]
        rho = float(np.maximum(pool.gwcorr, 0).mean()) if len(pool) else np.nan
        r = dict(track=t, form=f, assay=m0.assay, cell=m0.cell, group=m0.group, run_type=m0.run_type,
                 r=m0.gwcorr, spearman=m0.gwspear, slope=m0.cov_xy / m0.var_x, height=np.sqrt(m0.var_x / m0.var_y),
                 rho=rho, n_fit=len(pool), var_y=m0.var_y)
        for m in ERR:
            q = np.polyfit(d.rho.to_numpy(), d[m].to_numpy(), 2)
            r[m] = float(np.polyval(q, rho)) if rho == rho else np.nan
            r[m + "_rho1"] = float(m0[m])
        r["nmse"] = r["mse"] / m0.var_y
        r["nmse_rho1"] = m0.mse / m0.var_y
        r["gwcorr"], r["gwspear"] = m0.gwcorr, m0.gwspear
        rows.append(r)
    P = pd.DataFrame(rows)
    out = []
    for t, d in P.groupby("track"):
        d = d[d.form.isin(field)]
        for tag, suf in (("rank", ""), ("rank_rho1", "_rho1")):
            tot = np.zeros(len(d))
            for m in M8:
                v = d[m + suf if m in ERR else m].to_numpy()
                tot += np.log(rankdata(-v if m in ("gwcorr", "gwspear") else v) / (len(d) + 1))
            out.append(pd.DataFrame({"track": t, "form": d.form.to_numpy(), tag: rankdata(tot)}))
    O = pd.concat(out).groupby(["track", "form"]).first().reset_index()
    return P.merge(O, on=["track", "form"], how="left")


def summary(P, tracks, ref, label):
    rows = []
    W = {c: P[P.track.isin(tracks)].pivot(index="track", columns="form", values=c) for c in
         ("r", "slope", "height", "nmse", "nmse_rho1", "rank", "rank_rho1")}
    for f in W["r"].columns:
        ok = W["r"][f].notna() & W["r"][ref].notna()
        n = int(ok.sum())
        r = dict(set=label, form=f, vs=ref, n=n)
        for c, w in W.items():
            x = w.loc[ok, f]
            dlt = x - w.loc[ok, ref]
            r[c] = x.mean() if c not in ("slope", "height") else x.median()
            r["d_" + c] = dlt.mean()
            r["se_" + c] = dlt.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
        r["n_r_better"] = int((W["r"].loc[ok, f] > W["r"].loc[ok, ref]).sum())
        r["n_nmse_better"] = int((W["nmse"].loc[ok, f] < W["nmse"].loc[ok, ref]).sum())
        rows.append(r)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 500)
    sub = sys.argv[1]
    S = load(sub)
    fit = load(sys.argv[2]) if len(sys.argv) > 2 else None
    P = per_library(S, fit)
    P.round(5).to_csv(H + f"tables/{sub}_per_library.tsv", sep="\t", index=False)
    has = set(P[P.form == "blend_0.25"].track)
    se = sorted(set(P[(P.run_type == "single-ended")].track) & has)
    pe = sorted(set(P[(P.run_type != "single-ended")].track) & has)
    out = []
    for ref in ("blend_0.25", "model"):
        out.append(summary(P, se, ref, "single-ended"))
        for g in sorted(P.group.unique()):
            out.append(summary(P, sorted(set(se) & set(P[P.group == g].track)), ref, "single-ended: " + g))
    Sm = pd.concat(out)
    Sm.round(4).to_csv(H + f"tables/{sub}_summary.tsv", sep="\t", index=False)
    cols = ["form", "n", "r", "d_r", "se_r", "slope", "height", "nmse", "d_nmse", "se_nmse", "nmse_rho1", "d_nmse_rho1", "se_nmse_rho1", "rank", "d_rank", "se_rank", "rank_rho1", "n_r_better", "n_nmse_better"]
    for ref in ("blend_0.25", "model"):
        print(f"\n== {sub}: single-ended libraries, differences to {ref} ==")
        print(Sm[(Sm.set == "single-ended") & (Sm.vs == ref)][cols].round(3).to_string(index=False))
    print("\n== non-single-ended libraries, per library ==")
    print(P[P.track.isin(pe) | (P.run_type != "single-ended")][["track", "assay", "run_type", "form", "r", "slope", "height", "rho", "nmse", "nmse_rho1", "rank", "rank_rho1"]].round(3).to_string(index=False))
