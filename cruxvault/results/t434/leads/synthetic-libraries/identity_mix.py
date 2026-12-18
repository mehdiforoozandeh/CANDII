#!/usr/bin/env python
"""Synthetic-libraries lead (t434): a predictive distribution that integrates over the library
identity, on the frozen model (no training).

For each library (imputation condition, as shortcut.py) the frozen model is asked M times, each
time with the categorical covariates of the target (pipeline, pipeline version, lab, platform,
antibody, donor) replaced by those of another TRAINING library of the same assay. The M negative
binomials are mixed with equal weights. The mixture is compared with the unchanged prediction on
the same bins. Nothing is fitted; no validation library gives an identity.

    python identity_mix.py --calib-code DIR --run R --evalset EV --libs LIBS.tsv --task i
                           --n-tasks k --n-regions 24 --m 8 --out D --threads T
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib-code", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--libs", required=True)
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--n-regions", type=int, default=24)
    ap.add_argument("--m", type=int, default=8)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--batch", type=int, default=8)
    a = ap.parse_args()
    sys.path.insert(0, a.calib_code)
    import calib_head as CH
    import torch
    from minicandi.contract import META_COLUMNS
    fz = CH.Frozen(a.run, a.evalset, a.threads)
    model, C = fz.model, fz.C
    cat = tuple(i for i, c in enumerate(META_COLUMNS) if c.endswith("_id"))
    libs_all = CH.read_libs(a.libs)
    sub = [l for l in libs_all if l["step1"] == "1"]
    regs = CH.eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)
             if s + (k + 1) * fz.L <= fz.ds.n_bins.get(c, 0)]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    G = CH.PIT_GRID
    for task in range(a.task, a.task + a.n_tasks):
        if task >= len(sub) or (out / f"idmix_{task}.json").exists():
            continue
        lib = sub[task]
        tgt, assay = lib["target"], lib["assay"]
        t = C.TRACK_INDEX[assay]
        inputs = fz.inputs_of(lib)
        donors = [l for l in libs_all if l["role"] == "train" and l["assay"] == assay
                  and l["cell"] != lib["cell"] and l["target"] != tgt]
        rs = np.random.default_rng([436, task])
        if len(donors) > a.m:
            donors = [donors[i] for i in sorted(rs.choice(len(donors), a.m, replace=False))]
        if len(donors) < 2:
            (out / f"idmix_{task}.json").write_text(json.dumps(
                {"target": tgt, "assay": assay, "role": lib["role"], "donors": len(donors)}))
            continue
        rows = [fz.ds.window(tiles[0][0], tiles[0][1], fz.inputs_of(d), [d["target"]],
                             target_file="pr2")["c_out"][t].clone() for d in donors]
        Y, MU0, N0, MUJ, NJ = [], [], [], [[] for _ in donors], [[] for _ in donors]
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
                else:
                    MUJ[j].append(mu); NJ[j].append(n)
        y, mu0, n0 = np.concatenate(Y), np.concatenate(MU0), np.concatenate(N0)
        muj = np.stack([np.concatenate(x) for x in MUJ])
        nj = np.stack([np.concatenate(x) for x in NJ])
        mum = muj.mean(0)
        vy = max(float(y.var()), 1e-12)
        res = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
               "group": CH.mark_group(assay), "donors": len(donors), "bins": int(y.shape[0]),
               "inputs": inputs,
               "between_identity_log_sd": float(np.log(muj).std(0).mean())}
        for nm, m in (("own", mu0), ("mix", mum)):
            res[f"mse_over_var_{nm}"] = float(((y - m) ** 2).mean() / vy)
            res[f"pearson_{nm}"] = float(np.corrcoef(y, m)[0, 1])
            res[f"pearson_log1p_{nm}"] = float(np.corrcoef(np.log1p(y), np.log1p(m))[0, 1])
            res[f"total_obs_over_pred_{nm}"] = float(y.sum() / m.sum())
            for band, sel in (("low", m < 0.05), ("high", (m >= 12.8) & (m < 25.6))):
                res[f"y_sum_{band}_{nm}"] = float(y[sel].sum())
                res[f"mu_sum_{band}_{nm}"] = float(m[sel].sum())
                res[f"n_{band}_{nm}"] = int(sel.sum())
        si = rs.choice(y.shape[0], min(120000, y.shape[0]), replace=False)
        ys = y[si]
        for nm, mus, ns in (("own", mu0[si][None], n0[si][None]), ("mix", muj[:, si], nj[:, si])):
            Fy = np.mean([CH.nb_cdf(ys, n_, m_) for m_, n_ in zip(mus, ns)], axis=0)
            Fm = np.mean([CH.nb_cdf(ys - 1.0, n_, m_) for m_, n_ in zip(mus, ns)], axis=0)
            pick = rs.integers(0, mus.shape[0], ys.shape[0])
            ms, nn = np.choose(pick, mus), np.choose(pick, ns)
            yd = rs.poisson(rs.gamma(shape=nn, scale=ms / nn)).astype(np.float64)
            Sy = np.mean([CH.nb_cdf(yd, n_, m_) for m_, n_ in zip(mus, ns)], axis=0)
            Sm = np.mean([CH.nb_cdf(yd - 1.0, n_, m_) for m_, n_ in zip(mus, ns)], axis=0)
            den = np.maximum(Fy - Fm, 1e-12)
            cov, cal = (Fy >= 0.05) & (Fm < 0.95), (Sy >= 0.05) & (Sm < 0.95)
            mm = mus.mean(0)
            hi = mm >= 12.8
            res[f"dist_{nm}"] = {
                "n": int(ys.shape[0]), "cov_sum": float(cov.sum()), "cal_sum": float(cal.sum()),
                "pit_sum": [float(np.clip((u - Fm) / den, 0, 1).sum()) for u in G],
                "nll_sum": float(-np.log(np.maximum(Fy - Fm, 1e-300)).sum()),
                "n_hi": int(hi.sum()), "cov_hi_sum": float(cov[hi].sum()),
                "cal_hi_sum": float(cal[hi].sum())}
        (out / f"idmix_{task}.json").write_text(json.dumps(res, indent=1))
        print(f"[idmix] {task} {tgt} {assay} {lib['role']} donors {len(donors)} "
              f"{time.time() - t0:.0f} s mse/var own {res['mse_over_var_own']:.3f} "
              f"mix {res['mse_over_var_mix']:.3f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
