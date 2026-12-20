"""Per-experiment fragment length for the recipe (METHODS.md section 3, step 7), fitted on fraglen_calib.py output.

Model, per (target, layout) group of the calibration table:
  'fit'    log d = a + b log m, where m is the MACS2 d of the ChIP-Atlas peak file (its shortest bed05 peak),
           used when m > read length + 20 (else MACS2 had no fragment model and the group median is used);
  'median' the group median of ENCODE's d.
  'split'  two modes: the group's ENCODE d is bimodal for paired-end histone marks (about 105-150 and 250-370 bp);
           the mode is chosen by a threshold on m (_split), and d is that mode's median.
The kind with the larger leave-one-out share within 15% of ENCODE's d is kept for the group (ties: the lower
median |log error|); 'fit' only with a slope b in [0.5, 1.5] (a steeper slope fits noise). A group with fewer than 8 rows
uses the target median of enc_fraglen_by_target.tsv (the previous recipe).

usage: fraglen_model.py fit fraglen_calib2.tsv enc_fraglen_by_target.tsv OUT_model.tsv OUT_loo.tsv
       (as a module) predict(model, assay, layout, read_length, macs_d, target_median)
"""
import sys
import numpy as np
import pandas as pd

MIN_N = 8


def _fit(x, y):
    b, a = np.polyfit(x, y, 1)
    return a, b


def _split(m, d):
    """Two-mode rule: the threshold on MACS2 d (200-320 bp) that puts most rows within 15% of their mode median."""
    best = None
    for th in range(200, 322, 2):
        lo, hi = d[m < th], d[m >= th]
        if lo.size < 3 or hi.size < 3:
            continue
        p = np.where(m < th, np.median(lo), np.median(hi))
        e = (np.abs(p / d - 1) <= .15).mean()
        if best is None or e > best[0]:
            best = (e, th, float(np.median(lo)), float(np.median(hi)))
    return best


def fit(calib, by_target):
    T = pd.read_csv(calib, sep="\t")
    T = T[T.enc_d.notna() & T.macs_d.notna()].reset_index(drop=True)
    T["ok"] = T.macs_d > T.read_length + 20
    y = np.log(T.enc_d.to_numpy(float)); x = np.log(T.macs_d.to_numpy(float))
    rows, loo = [], []
    for (a_, l_), g in T.groupby(["assay", "layout"]):
        i = g.index.to_numpy()
        if len(i) < MIN_N:
            continue
        pm, pf, ps = np.zeros(len(i)), np.zeros(len(i)), np.zeros(len(i))
        md, dd = T.macs_d.to_numpy(float), T.enc_d.to_numpy(float)
        for j, k in enumerate(i):
            o = i[i != k]
            pm[j] = np.median(y[o])
            sp = _split(md[o], dd[o])
            ps[j] = np.log(sp[2] if md[k] < sp[1] else sp[3]) if sp else pm[j]
            oo = o[T.ok.to_numpy()[o]]
            if T.ok[k] and len(oo) >= MIN_N:
                aa, bb = _fit(x[oo], y[oo]); pf[j] = aa + bb * x[k]
            else:
                pf[j] = pm[j]
        w15 = lambda p: float((np.abs(np.exp(p - y[i]) - 1) <= .15).mean())  # noqa: E731
        em, ef = np.median(np.abs(pm - y[i])), np.median(np.abs(pf - y[i]))
        ok = i[T.ok.to_numpy()[i]]
        aa, bb = _fit(x[ok], y[ok]) if len(ok) >= MIN_N else (np.nan, np.nan)
        sp = _split(md[i], dd[i])
        cand = {"median": (w15(pm), -em, pm)}
        if np.isfinite(aa) and 0.5 <= bb <= 1.5:
            cand["fit"] = (w15(pf), -ef, pf)
        if sp:
            cand["split"] = (w15(ps), -np.median(np.abs(ps - y[i])), ps)
        kind = max(cand, key=lambda k: cand[k][:2])
        rows.append(dict(assay=a_, layout=l_, n=len(i), n_macs_ok=len(ok), kind=kind, a=aa, b=bb,
                         median=float(np.exp(np.median(y[i]))),
                         split_th=sp[1] if sp else np.nan, split_lo=sp[2] if sp else np.nan,
                         split_hi=sp[3] if sp else np.nan,
                         **{f"loo_within15_{k}": v[0] for k, v in cand.items()}))
        best = cand[kind][2]
        for j, k in enumerate(i):
            loo.append(dict(srx=T.srx[k], assay=a_, layout=l_, enc_d=T.enc_d[k], macs_d=T.macs_d[k],
                            d_loo=float(np.exp(best[j]))))
    M = pd.DataFrame(rows)
    L = pd.DataFrame(loo)
    med = pd.read_csv(by_target, sep="\t", index_col=0)
    L["d_target_median"] = [med.loc[a, "50%"] if a in med.index else np.nan for a in L.assay]
    return M, L


def predict(model, assay, layout, read_length, macs_d, target_median):
    """Recipe fragment length and the rule that gave it."""
    m = model[(model.assay == assay) & (model.layout == layout)]
    if m.empty:
        return float(target_median), "target_median"
    r = m.iloc[0]
    if r.kind == "split" and macs_d is not None and macs_d == macs_d:
        return float(r.split_lo if macs_d < r.split_th else r.split_hi), "split"
    if r.kind == "fit" and macs_d is not None and macs_d == macs_d and macs_d > read_length + 20:
        return float(np.exp(r.a + r.b * np.log(macs_d))), "fit"
    return float(r["median"]), "group_median"


if __name__ == "__main__":
    calib, by_target, out_model, out_loo = sys.argv[2:6]
    M, L = fit(calib, by_target)
    M.to_csv(out_model, sep="\t", index=False, float_format="%.4g")
    L.to_csv(out_loo, sep="\t", index=False, float_format="%.4g")
    e = lambda d: np.abs(d / L.enc_d - 1)  # noqa: E731
    print(M.to_string())
    for lay in ("SE", "PE"):
        m = L.layout == lay
        print(lay, "share within 15%% / 25%%: model (leave-one-out) %.2f / %.2f; target median %.2f / %.2f" % (
            (e(L.d_loo)[m] <= .15).mean(), (e(L.d_loo)[m] <= .25).mean(),
            (e(L.d_target_median)[m] <= .15).mean(), (e(L.d_target_median)[m] <= .25).mean()))
