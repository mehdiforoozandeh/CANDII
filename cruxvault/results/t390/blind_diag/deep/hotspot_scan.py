"""Pass 1 of the false-high-loci diagnosis (hotspot_loci.md).

python hotspot_scan.py --out DIR TRACK [TRACK ...]
Per blind target, genome-wide (chr1-22, chrX):
  count space: mu (prediction) vs observed store counts; s = sum(mu) / sum(obs);
    candidates = top K bins by excess = mu - s * obs among bins with mu >= q99.9(mu).
  p space (the MOESM2 board's track): scored raw p track vs the cached 2019 truth, both on the
    blacklist-deleted grid; mse and Pearson over all23 (same as the board), SSE share of the top
    error bins, and the top error bins (pred > truth) as raw-grid coordinates.
Writes DIR/<track>.cand.tsv, DIR/<track>.err.tsv, DIR/<track>.json.
"""
import argparse, csv, json, sys, time
import numpy as np, h5py

CHROMS = sorted(["chr" + str(i) for i in range(1, 23)] + ["chrX"])
COV = "/scratch/mforooz/eicx_blind/entry/cov_blind.tsv"
PRED = "/scratch/mforooz/eicx_blind/tv_blindavg/counts"
SCORED = "/scratch/mforooz/eicx_blind/score_raw/raw"
TRUTH = "/scratch/mforooz/eicx/moesm2/score_cache/pe/truth"
CODE = "/scratch/mforooz/eicx_blind/entry/code/tools"
sys.path.insert(0, CODE)
sys.path.insert(0, "/scratch/mforooz/eicx_blind/entry/code/src")
from onion_eval import eic_score as EIC  # noqa: E402

K = 300
KERR = 300


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("tracks", nargs="+")
    a = ap.parse_args()
    cov = {r["track"]: r for r in csv.DictReader(open(COV), delimiter="\t")}
    bl = EIC.load_blacklist_bins(EIC.asset_dir())
    for t in a.tracks:
        t0 = time.time()
        r = cov[t]
        g = h5py.File(r["observed_counts"], "r")
        h = h5py.File(f"{PRED}/{t}.h5", "r")
        mu, ob = {}, {}
        for c in CHROMS:
            m = h["mu"][c][:].astype(np.float32)
            o = g[c][:].astype(np.float32)
            n = min(len(m), len(o))
            mu[c], ob[c] = m[:n], o[:n]
        allm = np.concatenate([mu[c] for c in CHROMS])
        s = float(allm.sum() / sum(ob[c].sum() for c in CHROMS))
        q999 = float(np.quantile(allm, 0.999))
        qm = {q: float(np.quantile(allm, q)) for q in (0.5, 0.99, 0.999, 0.9999)}
        del allm
        rows = []
        for c in CHROMS:
            ex = mu[c] - s * ob[c]
            idx = np.flatnonzero(mu[c] >= q999)
            if idx.size == 0:
                continue
            top = idx[np.argsort(ex[idx])[-K:]]
            for i in top:
                rows.append((float(ex[i]), c, int(i), float(mu[c][i]), float(ob[c][i])))
        rows.sort(reverse=True)
        rows = rows[:K]
        # p space
        pred = EIC.load_prediction(f"{SCORED}/{t}/{t}.npy", CHROMS, bl)
        truth = {c: np.load(f"{TRUTH}/{t}/{c}.npy") for c in CHROMS}
        P, T = EIC.align(pred, truth, CHROMS)
        # raw index of each deleted-grid position, per chrom
        keep = {}
        for c in CHROMS:
            L = P[c].shape[0]
            ids = bl.get(c, np.array([], np.int64))
            raw = np.delete(np.arange(L + len(ids)), ids[ids < L + len(ids)])[:L]
            keep[c] = raw
        p = np.concatenate([P[c] for c in CHROMS]).astype(np.float64)
        y = np.concatenate([T[c] for c in CHROMS]).astype(np.float64)
        chrom_of = np.concatenate([np.full(P[c].shape[0], k, np.int16) for k, c in enumerate(CHROMS)])
        rawi = np.concatenate([keep[c] for c in CHROMS])
        e2 = (p - y) ** 2
        sse = e2.sum()
        mse = sse / len(y)
        r_all = float(np.corrcoef(p, y)[0, 1])
        order = np.argsort(e2)[::-1]
        shares = {}
        for frac in (1e-5, 1e-4, 1e-3, 1e-2):
            k = max(1, int(frac * len(y)))
            sel = order[:k]
            m = np.ones(len(y), bool); m[sel] = False
            shares[str(frac)] = {"n": k, "sse_share": float(e2[sel].sum() / sse),
                                 "frac_pred_gt_truth": float((p[sel] > y[sel]).mean()),
                                 "mse_masked": float(e2[m].mean()),
                                 "r_masked": float(np.corrcoef(p[m], y[m])[0, 1])}
        # count-space candidates: p-space values there
        pos = {c: {} for c in CHROMS}
        for c in CHROMS:
            pos[c] = keep[c]
        pq = {q: float(np.quantile(p, q)) for q in (0.5, 0.99, 0.999)}
        yq = {q: float(np.quantile(y, q)) for q in (0.5, 0.99, 0.999)}
        with open(f"{a.out}/{t}.cand.tsv", "w") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["track", "chrom", "bin", "start_bp", "mu", "obs", "s_obs", "excess",
                        "pred_p", "truth_p", "v1_blacklisted"])
            for ex, c, i, m_, o_ in rows:
                j = np.searchsorted(keep[c], i)
                inbl = not (j < len(keep[c]) and keep[c][j] == i)
                pp = "" if inbl else float(P[c][j]); tt = "" if inbl else float(T[c][j])
                w.writerow([t, c, i, i * 25, round(m_, 2), o_, round(s * o_, 2), round(ex, 2),
                            pp, tt, int(inbl)])
        with open(f"{a.out}/{t}.err.tsv", "w") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["track", "chrom", "bin", "start_bp", "pred_p", "truth_p", "sq_err",
                        "mu", "obs"])
            for k in order[:KERR]:
                c = CHROMS[chrom_of[k]]; i = int(rawi[k])
                mm = float(mu[c][i]) if i < len(mu[c]) else float("nan")
                oo = float(ob[c][i]) if i < len(ob[c]) else float("nan")
                w.writerow([t, c, i, i * 25, float(p[k]), float(y[k]), float(e2[k]), mm, oo])
        out = {"track": t, "s_mu_over_obs": s, "mu_q": qm, "pred_p_q": pq, "truth_p_q": yq,
               "n_bins": int(len(y)), "mse_all23": float(mse), "r_all23": r_all,
               "top_err_shares": shares, "seconds": time.time() - t0}
        json.dump(out, open(f"{a.out}/{t}.json", "w"), indent=1)
        print(t, json.dumps({"mse": mse, "r": r_all, "s": s,
                             "share1e-4": shares["0.0001"]}), flush=True)


if __name__ == "__main__":
    main()
