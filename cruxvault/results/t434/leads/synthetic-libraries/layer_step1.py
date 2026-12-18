#!/usr/bin/env python
"""Synthetic-libraries lead (t434): the measurement layer without training, and the
fitted-against-left-out gap of any run. Forward passes only (imputation condition, the target is
the second half of the library's reads). Nothing is fitted.

Per library, on the same bins:
  own        the unchanged prediction
  id<K>      identity-integrated: the equal-weight mixture of the predictions under the identity
             covariates (six categorical ids of the target) of K other training libraries of the
             same assay, K in 2, 4, 8 (nested subsets of one fixed draw). Skipped with --no-identity
             (a run whose output side does not read the identity).
  s<sigma>   strength-integrated: mean = background x max(1 + k (core - 1), 0.05) with the total
             kept, log k ~ Normal(-sigma^2/2, sigma), 9 Gauss-Hermite nodes
Each setting gets the mean accuracy (all bins) and the distribution measures (120,000 sampled bins).
The oracle strength (fitted on the target; a diagnostic, never a method) is written for `own`.

    python layer_step1.py --calib-code DIR --run R --evalset EV --libs LIBS.tsv [--tables T]
        --task i --n-tasks k --n-regions 64 --out D --threads T [--roles fold,train,val]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

SIGMAS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.75)
KS = (2, 4, 8)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib-code", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--libs", required=True)
    ap.add_argument("--tables", default="")
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--n-regions", type=int, default=64)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--roles", default="")
    ap.add_argument("--no-identity", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.calib_code)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import calib_head as CH
    import shortcut as SC
    import torch
    from minicandi.contract import META_COLUMNS
    fz = CH.Frozen(a.run, a.evalset, a.threads, a.tables or None)
    model, C = fz.model, fz.C
    cat = tuple(i for i, c in enumerate(META_COLUMNS) if c.endswith("_id"))
    libs_all = CH.read_libs(a.libs)
    sub = [l for l in libs_all if l["step1"] == "1"
           and (not a.roles or l["role"] in a.roles.split(","))]
    regs = CH.eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)
             if s + (k + 1) * fz.L <= fz.ds.n_bins.get(c, 0)]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    G = CH.PIT_GRID

    def dist(ys, mus, ns, ws, rs):
        """Mixture of negative binomials (components on axis 0, weights ws) at counts ys."""
        Fy = sum(w * CH.nb_cdf(ys, n_, m_) for w, m_, n_ in zip(ws, mus, ns))
        Fm = sum(w * CH.nb_cdf(ys - 1.0, n_, m_) for w, m_, n_ in zip(ws, mus, ns))
        pick = rs.choice(len(ws), ys.shape[0], p=ws)
        ms, nn = np.choose(pick, mus), np.choose(pick, ns)
        yd = rs.poisson(rs.gamma(shape=nn, scale=ms / nn)).astype(np.float64)
        Sy = sum(w * CH.nb_cdf(yd, n_, m_) for w, m_, n_ in zip(ws, mus, ns))
        Sm = sum(w * CH.nb_cdf(yd - 1.0, n_, m_) for w, m_, n_ in zip(ws, mus, ns))
        den = np.maximum(Fy - Fm, 1e-12)
        cov, cal = (Fy >= 0.05) & (Fm < 0.95), (Sy >= 0.05) & (Sm < 0.95)
        mm = sum(w * m_ for w, m_ in zip(ws, mus))
        hi, lo = mm >= 12.8, mm < 0.05
        return {"n": int(ys.shape[0]), "cov_sum": float(cov.sum()), "cal_sum": float(cal.sum()),
                "pit_sum": [float(np.clip((u - Fm) / den, 0, 1).sum()) for u in G],
                "nll_sum": float(-np.log(np.maximum(Fy - Fm, 1e-300)).sum()),
                "n_hi": int(hi.sum()), "cov_hi_sum": float(cov[hi].sum()),
                "cal_hi_sum": float(cal[hi].sum()),
                "n_lo": int(lo.sum()), "cov_lo_sum": float(cov[lo].sum()),
                "cal_lo_sum": float(cal[lo].sum())}

    def mean_stats(y, m, vy):
        r = {"mse_over_var": float(((y - m) ** 2).mean() / vy),
             "pearson": float(np.corrcoef(y, m)[0, 1]),
             "pearson_log1p": float(np.corrcoef(np.log1p(y), np.log1p(m))[0, 1]),
             "mse_log1p": float(((np.log1p(y) - np.log1p(m)) ** 2).mean()),
             "total_obs_over_pred": float(y.sum() / m.sum())}
        for band, sel in (("low", m < 0.05), ("high", (m >= 12.8) & (m < 25.6))):
            r[f"y_sum_{band}"], r[f"mu_sum_{band}"] = float(y[sel].sum()), float(m[sel].sum())
            r[f"n_{band}"] = int(sel.sum())
        return r

    for task in range(a.task, a.task + a.n_tasks):
        if task >= len(sub) or (out / f"lib_{task}.json").exists():
            continue
        lib = sub[task]
        tgt, assay = lib["target"], lib["assay"]
        t = C.TRACK_INDEX[assay]
        inputs = fz.inputs_of(lib)
        rs = np.random.default_rng([437, sum(map(ord, tgt))])
        donors = []
        if not a.no_identity:
            donors = [l for l in libs_all if l["role"] == "train" and l["assay"] == assay
                      and l["cell"] != lib["cell"] and l["target"] != tgt]
            donors = [donors[i] for i in rs.permutation(len(donors))[: max(KS)]]
        rows = [fz.ds.window(tiles[0][0], tiles[0][1], fz.inputs_of(d), [d["target"]],
                             target_file="pr2")["c_out"][t].clone() for d in donors]
        Y, MU0, N0, CORE = [], [], [], []
        MUJ, NJ = [[] for _ in donors], [[] for _ in donors]
        t0 = time.time()
        for b0 in range(0, len(tiles), a.batch):
            wins = [fz.ds.window(c, s, inputs, [tgt], target_file="pr2")
                    for c, s in tiles[b0:b0 + a.batch]]
            Y.append(np.stack([w["y_counts"][:, t].numpy() for w in wins]).astype(np.float64).reshape(-1))
            for j in range(-1, len(donors)):
                batch = C.collate(wins)
                if j >= 0:
                    co = batch["c_out"].clone()
                    for i in cat:
                        co[:, t, i] = rows[j][i]
                    batch["c_out"] = co
                with torch.no_grad():
                    o = model(batch)
                mu = o["mu"][:, :, t].double().numpy().reshape(-1)
                n = o["n"][:, :, t].double().numpy().reshape(-1)
                if j < 0:
                    MU0.append(mu); N0.append(n)
                    CORE.append(o["core"][:, :, t].double().numpy().reshape(-1))
                else:
                    MUJ[j].append(mu); NJ[j].append(n)
        y, mu0, n0, core = (np.concatenate(x) for x in (Y, MU0, N0, CORE))
        vy = max(float(y.var()), 1e-12)
        res = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
               "group": CH.mark_group(assay), "donors": len(donors), "bins": int(y.shape[0]),
               "inputs": inputs, "settings": {}}
        si = rs.choice(y.shape[0], min(120000, y.shape[0]), replace=False)
        ys = y[si]
        S = res["settings"]
        S["own"] = {**mean_stats(y, mu0, vy), "dist": dist(ys, [mu0[si]], [n0[si]], [1.0], rs)}
        dev, mse = [], []
        for k in SC.KGRID:
            m = SC.strength_mu(mu0, core, k)
            dev.append(float(2 * (np.where(y > 0, y * np.log(np.maximum(y, 1e-12) / m), 0.0)
                                  - (y - m)).mean()))
            mse.append(float(((y - m) ** 2).mean() / vy))
        res.update({"oracle_log_k": float(np.log(SC.KGRID[int(np.argmin(dev))])),
                    "oracle_log_k_by_mse": float(np.log(SC.KGRID[int(np.argmin(mse))])),
                    "mse_over_var_best_k": float(min(mse))})
        if donors:
            muj = np.stack([np.concatenate(x) for x in MUJ])
            nj = np.stack([np.concatenate(x) for x in NJ])
            res["between_identity_log_sd"] = float(np.log(muj).std(0).mean())
            for K in KS:
                if K > len(donors):
                    continue
                w = [1.0 / K] * K
                S[f"id{K}"] = {**mean_stats(y, muj[:K].mean(0), vy),
                               "dist": dist(ys, muj[:K, si], nj[:K, si], w, rs)}
        for s in SIGMAS:
            ks = np.exp(s * SC.GH_X - 0.5 * s * s)
            mk = [SC.strength_mu(mu0, core, k) for k in ks]
            mm = sum(w * m for w, m in zip(SC.GH_W, mk))
            S[f"s{s:g}"] = {**mean_stats(y, mm, vy),
                            "dist": dist(ys, [m[si] for m in mk], [n0[si]] * len(ks),
                                         list(SC.GH_W), rs)}
        (out / f"lib_{task}.json").write_text(json.dumps(res))
        print(f"[layer] {task} {tgt} {assay} {lib['role']} donors {len(donors)} "
              f"{time.time() - t0:.0f} s mse/var own {S['own']['mse_over_var']:.3f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
