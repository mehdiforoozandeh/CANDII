"""Error anatomy of scored -log10 p tracks vs the truth (t390 issue 72, deep diagnosis).

python error_anatomy.py --code <code root> --truth-cache <cache with truth/<exp>/<chrom>.npy>
       --pred label=<dir with raw/<exp>/<exp>.npy> [...] --out <dir> EXP [EXP ...]

Per (experiment, board) writes <out>/<label>_<exp>.json and <out>/<label>_<exp>_toperr.tsv:
  (1) share of total squared error (SSE) and of the Pearson covariance sum carried by the top
      0.01/0.1/1 % of bins ranked by truth and by prediction;
  (2) Pearson without the top 0.1 % predicted bins, and without the top 0.1 % truth bins;
  (3) Pearson on log1p values; an isotonic (monotone) map pred -> truth fitted on chr9 and tested
      on chr21 (Pearson, MSE, nMSE), with the affine map and the in-sample chr21 isotonic ceiling;
  (4) quantiles 50/90/99/99.9/max of prediction and truth;
  (5) the 2000 bins with the largest squared error, with raw 25 bp coordinates.
All on the scorer's grid: all23 chromosomes, blacklist bins deleted, prediction truncated to truth.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np

QS = (1e-4, 1e-3, 1e-2)


def pearson(x, y):
    x = x - x.mean(); y = y - y.mean()
    return float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


def top_mask(v, q):
    k = max(1, int(round(q * v.size)))
    idx = np.argpartition(v, v.size - k)[v.size - k:]
    m = np.zeros(v.size, bool); m[idx] = True
    return m


def pav(y, w):
    """Weighted pool-adjacent-violators, non-decreasing fit."""
    vals, wts, lens = [], [], []
    for yi, wi in zip(y, w):
        vals.append(yi); wts.append(wi); lens.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v2, w2, l2 = vals.pop(), wts.pop(), lens.pop()
            v1, w1, l1 = vals.pop(), wts.pop(), lens.pop()
            ww = w1 + w2
            vals.append((v1 * w1 + v2 * w2) / ww); wts.append(ww); lens.append(l1 + l2)
    return np.repeat(vals, lens)


def iso_fit(p, t, nb=4000):
    """Monotone map: pred quantile bins (unique edges), mean truth per bin, PAV. Returns edges, levels."""
    edges = np.unique(np.quantile(p, np.linspace(0, 1, nb + 1)))
    b = np.clip(np.searchsorted(edges, p, side="right") - 1, 0, len(edges) - 1)
    cnt = np.bincount(b, minlength=len(edges)).astype(float)
    s = np.bincount(b, weights=t, minlength=len(edges))
    ok = cnt > 0
    lev = np.zeros(len(edges)); lev[ok] = pav(s[ok] / cnt[ok], cnt[ok])
    # fill empty bins with the previous level
    for i in range(len(lev)):
        if not ok[i]:
            lev[i] = lev[i - 1] if i else lev[ok][0]
    return edges, lev


def iso_apply(edges, lev, p):
    b = np.clip(np.searchsorted(edges, p, side="right") - 1, 0, len(edges) - 1)
    return lev[b]


def fit_eval(ptr, ttr, pte, tte):
    var = float(tte.var())
    out = {"pearson_raw": pearson(pte, tte), "mse_raw": float(((pte - tte) ** 2).mean())}
    A = np.vstack([ptr, np.ones_like(ptr)]).T
    a, b = np.linalg.lstsq(A, ttr, rcond=None)[0]
    fa = a * pte + b
    out.update(affine_coef=[float(a), float(b)], pearson_affine=pearson(fa, tte),
               mse_affine=float(((fa - tte) ** 2).mean()))
    e, l = iso_fit(ptr, ttr)
    fi = iso_apply(e, l, pte)
    out.update(pearson_iso=pearson(fi, tte), mse_iso=float(((fi - tte) ** 2).mean()))
    e2, l2 = iso_fit(pte, tte)
    fo = iso_apply(e2, l2, pte)
    out.update(pearson_iso_insample=pearson(fo, tte), mse_iso_insample=float(((fo - tte) ** 2).mean()))
    for k in list(out):
        if k.startswith("mse_"):
            out["n" + k] = out[k] / var
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code", required=True)
    ap.add_argument("--truth-cache", required=True)
    ap.add_argument("--pred", action="append", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("exps", nargs="+")
    a = ap.parse_args()
    sys.path.insert(0, f"{a.code}/tools/eic_entry")
    import ladder_probe  # noqa: F401  (candi stubs, tools/ on sys.path)
    from onion_eval import eic_score as E
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    bl = E.load_blacklist_bins(E.asset_dir())
    C = E.CHROMS
    for exp in a.exps:
        truth = E.load_truth(a.truth_cache, exp)
        for spec in a.pred:
            label, d = spec.split("=", 1)
            npy = Path(d) / "raw" / exp / f"{exp}.npy"
            if not npy.exists():
                print("missing", npy, flush=True); continue
            P, T = E.align(E.load_prediction(npy, C, bl), truth, C)
            off = np.cumsum([0] + [T[c].size for c in C])
            p = np.concatenate([P[c] for c in C]).astype(np.float64)
            t = np.concatenate([T[c] for c in C]).astype(np.float64)
            n = t.size
            r = {"exp": exp, "board": label, "n_bins": n}
            d2 = (p - t) ** 2
            sse = d2.sum()
            pc, tc = p - p.mean(), t - t.mean()
            cov = pc * tc; covs = cov.sum()
            r["pearson"] = float(covs / np.sqrt((pc * pc).sum() * (tc * tc).sum()))
            r["mse"] = float(sse / n); r["var_truth"] = float(t.var()); r["nmse"] = r["mse"] / r["var_truth"]
            r["mean_pred"], r["mean_truth"] = float(p.mean()), float(t.mean())
            r["sd_pred"], r["sd_truth"] = float(p.std()), float(t.std())
            # MSE = bias^2 + (sd_p - sd_t)^2 + 2 sd_p sd_t (1 - r)
            r["mse_bias2"] = (r["mean_pred"] - r["mean_truth"]) ** 2
            r["mse_sd_mismatch"] = (r["sd_pred"] - r["sd_truth"]) ** 2
            r["mse_decorrelation"] = 2 * r["sd_pred"] * r["sd_truth"] * (1 - r["pearson"])
            r["nmse_best_affine"] = 1 - r["pearson"] ** 2
            # Spearman genome-wide (average ranks)
            rp = E.rank_average(p); rt = E.rank_average(t)
            r["spearman"] = pearson(rp, rt); del rp, rt
            r["pearson_log1p"] = pearson(np.log1p(np.maximum(p, 0)), np.log1p(np.maximum(t, 0)))
            shares = {}
            masks = {}
            for by, v in (("truth", t), ("pred", p)):
                for q in QS:
                    m = top_mask(v, q); masks[(by, q)] = m
                    shares[f"top{q*100:g}pct_by_{by}"] = {
                        "sse_share": float(d2[m].sum() / sse),
                        "cov_share": float(cov[m].sum() / covs),
                        "overpred_sse_share": float(d2[m & (p > t)].sum() / sse),
                        "mean_pred": float(p[m].mean()), "mean_truth": float(t[m].mean())}
            r["shares"] = shares
            # overall direction of error
            r["sse_share_overpred"] = float(d2[p > t].sum() / sse)
            for by in ("pred", "truth"):
                keep = ~masks[(by, 1e-3)]
                r[f"pearson_drop_top0.1pct_{by}"] = pearson(p[keep], t[keep])
                r[f"nmse_drop_top0.1pct_{by}"] = float(((p[keep] - t[keep]) ** 2).mean() / t[keep].var())
            qq = [0.5, 0.9, 0.99, 0.999, 1.0]
            r["quantiles"] = {"q": qq, "pred": np.quantile(p, qq).tolist(), "truth": np.quantile(t, qq).tolist()}
            del pc, tc, cov
            r["chr9_to_chr21"] = fit_eval(P["chr9"].astype(np.float64), T["chr9"].astype(np.float64),
                                          P["chr21"].astype(np.float64), T["chr21"].astype(np.float64))
            # genome-wide isotonic: fit on odd chromosomes (by list order), test on even ones
            tr = np.zeros(n, bool)
            for i, c in enumerate(C):
                if i % 2 == 0:
                    tr[off[i]:off[i + 1]] = True
            r["gw_alt_chrom_split"] = fit_eval(p[tr], t[tr], p[~tr], t[~tr])
            # top squared-error bins with raw coordinates
            k = 2000
            idx = np.argpartition(d2, n - k)[n - k:]
            idx = idx[np.argsort(-d2[idx])]
            with open(out / f"{label}_{exp}_toperr.tsv", "w") as fh:
                fh.write("chrom\tstart\tpred\ttruth\tsq_err\n")
                for j in idx:
                    ci = int(np.searchsorted(off, j, side="right") - 1); c = C[ci]; loc = j - off[ci]
                    ids = bl.get(c)
                    raw = loc
                    if ids is not None and len(ids):
                        # raw index = loc + number of deleted ids <= raw index; iterate to fixed point
                        while True:
                            nr = loc + int(np.searchsorted(ids, raw, side="right"))
                            if nr == raw:
                                break
                            raw = nr
                    fh.write(f"{c}\t{raw*25}\t{p[j]:.4g}\t{t[j]:.4g}\t{d2[j]:.4g}\n")
            (out / f"{label}_{exp}.json").write_text(json.dumps(r, indent=1))
            print(exp, label, "pearson", round(r["pearson"], 4), "spearman", round(r["spearman"], 4), flush=True)
            del p, t, d2


if __name__ == "__main__":
    main()
