#!/usr/bin/env python
"""Strength-targets lead (t434): fitted against left-out training libraries, and validation
libraries, under one fold model. Forward passes only, imputation condition (the library is
hidden; the target is the second half of its reads), as the calibration lead's step 1 and the
synthetic-libraries lead's shortcut.py (variant v0 only), whose code this script reuses through
`calib_head.py` (branch exp/t434-lead-calibration).

    python gap.py --calib-code DIR --run R --evalset EV --tables FOLD_TABLES --libs LIBS.tsv
                  --task i --n-tasks k --n-regions 64 --out D --threads T

Libraries: every validation target, every left-out (role `fold`) library, the `step1` training
libraries of LIBS.tsv, and further fitted training libraries until each mark group holds at least
as many fitted libraries as the fold leaves out (`select`). Per library it writes
  D/step1_<j>.npz, .json   the accumulators of the calibration lead's step 1 (imputation columns),
                           per stratum of the predicted mean: N, y, mu, 90% coverage and its
                           calibrated value, NLL, PIT sums, and the sums for the correlation
  D/extra_<j>.json         the oracle enrichment strength (the k that minimizes the Poisson
                           deviance of background x max(1 + k (core - 1), 0.05), track total kept;
                           a diagnostic of the strength error, never a method), coverage at 50, 90
                           and 98%, the share above the predicted 99th percentile, the PIT sums
                           per evaluation stratum, and the count CRPS with its oracle-scaled part
                           on a fixed subsample of 100,000 bins
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

KGRID = np.exp(np.linspace(-1.6, 1.6, 65))        # natural log steps of 0.05
CRPS_BINS = 100_000


def strength_mu(mu, core, k):
    bg = mu / np.maximum(core, 1e-9)
    m = bg * np.maximum(1.0 + k * (core - 1.0), 0.05)
    return m * (mu.sum() / max(m.sum(), 1e-12))


def select(libs, mark_group) -> list:
    """The libraries of this check, in a fixed order (see the module docstring)."""
    val = [l for l in libs if l["role"] == "val"]
    fold = [l for l in libs if l["role"] == "fold"]
    train = [l for l in libs if l["role"] == "train"]
    sel = [l for l in train if l["step1"] == "1"]
    need = {}
    for l in fold:
        need[mark_group(l["assay"])] = need.get(mark_group(l["assay"]), 0) + 1
    for g, n in sorted(need.items()):
        have = sum(mark_group(l["assay"]) == g for l in sel)
        rest = sorted((l for l in train if l["step1"] != "1" and mark_group(l["assay"]) == g),
                      key=lambda l: (l["cell"], l["assay"]))
        k = max(0, n - have)
        if k:
            sel += rest[:: max(1, len(rest) // k)][:k]
    return val + fold + sel


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib-code", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--libs", required=True)
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--n-regions", type=int, default=64)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--roles", default="val,fold,train")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.calib_code)
    import calib_head as CH
    sub = [l for l in select(CH.read_libs(a.libs), CH.mark_group) if l["role"] in a.roles.split(",")]
    if a.list:
        for j, l in enumerate(sub):
            print(j, l["target"], l["assay"], l["cell"], l["role"], CH.mark_group(l["assay"]))
        return 0
    import torch
    from onion_eval.layers import load_strata_regions
    fz = CH.Frozen(a.run, a.evalset, a.threads, a.tables)
    model, C = fz.model, fz.C
    regs = CH.eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]   # spread, never a prefix
    per = fz.rb // fz.L
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(per)]
    assert all(s + fz.L <= fz.ds.n_bins.get(c, 0) for c, s in tiles), "a tile leaves its chromosome"
    sm = load_strata_regions(fz.ev["strata_path"], fz.ev["strata"], regs, fz.rb)
    strata = {k: v[:, : per * fz.L].reshape(-1) for k, v in sm.items()}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    S_MU, PIT_GRID = CH.S_MU, CH.PIT_GRID
    keys = ("N", "y", "mu_imp", "cov90_imp", "cov90_cal_imp", "nll_imp", "y2", "mu2_imp",
            "ymu_imp", "l_y", "l_y2", "l_mu_imp", "l_mu2_imp", "l_ymu_imp")
    for j in range(a.task, len(sub), a.n_tasks):
        lib = sub[j]
        tgt, assay = lib["target"], lib["assay"]
        if (out / f"extra_{j}.json").exists():
            continue
        t = C.TRACK_INDEX[assay]
        inputs = fz.inputs_of(lib)
        acc = {k: np.zeros((1, S_MU)) for k in keys}
        pit = np.zeros((1, S_MU, len(PIT_GRID)))
        keep = {k: [] for k in ("y", "mu", "n", "core")}
        rng = np.random.default_rng([434, j])
        t0 = time.time()
        for b0 in range(0, len(tiles), a.batch):
            wins = [fz.ds.window(c, s, inputs, [tgt], target_file="pr2")
                    for c, s in tiles[b0:b0 + a.batch]]
            assert all(int(w["y_kind"][t]) == C.KIND_IMPUTE for w in wins)
            y = np.stack([w["y_counts"][:, t].numpy() for w in wins]).astype(np.float64).reshape(-1)
            with torch.no_grad():
                o = model(C.collate(wins))
            mu = o["mu"][:, :, t].double().numpy().reshape(-1)
            n = o["n"][:, :, t].double().numpy().reshape(-1)
            keep["y"].append(y); keep["mu"].append(mu); keep["n"].append(n)
            keep["core"].append(o["core"][:, :, t].double().numpy().reshape(-1))
            g = np.searchsorted(CH.MU_EDGES, mu, side="right")
            bc = lambda x: np.bincount(g, weights=x, minlength=S_MU)  # noqa
            st = CH.dist_stats_bins(y, mu, n, rng)
            ly, lm = np.log1p(y), np.log1p(mu)
            acc["N"][0] += np.bincount(g, minlength=S_MU)
            for k, x in (("y", y), ("mu_imp", mu), ("cov90_imp", st["cov90"]),
                         ("cov90_cal_imp", st["cov90_cal"]), ("nll_imp", st["nll"]),
                         ("y2", y * y), ("mu2_imp", mu * mu), ("ymu_imp", y * mu), ("l_y", ly),
                         ("l_y2", ly * ly), ("l_mu_imp", lm), ("l_mu2_imp", lm * lm),
                         ("l_ymu_imp", ly * lm)):
                acc[k][0] += bc(x)
            for i in range(len(PIT_GRID)):
                pit[0, :, i] += bc(st["pit"][i])
        meta = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
                "group": CH.mark_group(assay), "windows": len(tiles), "inputs": inputs,
                "seconds": time.time() - t0}
        np.savez(out / f"step1_{j}.npz", **acc, pit_imp=pit)
        (out / f"step1_{j}.json").write_text(json.dumps(meta, indent=1))
        y, mu, n, core = (np.concatenate(keep[k]) for k in ("y", "mu", "n", "core"))
        vy = max(float(y.var()), 1e-12)
        res = {**{k: meta[k] for k in ("target", "assay", "cell", "role", "group")},
               "bins": int(y.shape[0]), "core_p50": float(np.median(core)),
               "core_p99": float(np.quantile(core, 0.99)),
               "mse_over_var": float(((y - mu) ** 2).mean() / vy),
               "pearson": float(np.corrcoef(y, mu)[0, 1]),
               "mse_over_var_oracle_scale": float(((y - mu * y.sum() / mu.sum()) ** 2).mean() / vy),
               "sum_y": float(y.sum()), "sum_mu": float(mu.sum())}
        dev, mse = [], []
        for k in KGRID:
            m = strength_mu(mu, core, k)
            dev.append(float(2 * (np.where(y > 0, y * np.log(np.maximum(y, 1e-12) / m), 0.0)
                                  - (y - m)).mean()))
            mse.append(float(((y - m) ** 2).mean() / vy))
        i = int(np.argmin(dev))
        res.update({"oracle_log_k": float(np.log(KGRID[i])), "dev_k1": dev[len(KGRID) // 2],
                    "dev_oracle_k": dev[i], "mse_over_var_oracle_k": mse[i],
                    "oracle_log_k_at_grid_edge": bool(i in (0, len(KGRID) - 1))})
        w1 = np.ones((y.size, 1))
        ds = CH.dist_stats(y, w1, n[:, None], mu[:, None], np.random.default_rng([434, j]),
                           strata, crps=False)
        sel = np.random.default_rng([434, 99, j]).permutation(y.size)[:CRPS_BINS]
        crps = float(CH.mix_crps(y[sel], w1[sel], n[sel, None], mu[sel, None]).mean())
        c, orc = CH.oracle_crps(y[sel], w1[sel], n[sel, None], mu[sel, None])
        res.update({k: ds[k] for k in ("cov50", "cov50_cal", "cov90", "cov90_cal", "cov98",
                                       "cov98_cal", "above_p99", "above_p99_cal", "nll", "pit")})
        res.update({"crps": crps, "oracle_c": c, "crps_oracle_scaled": orc,
                    "scale_error": crps - orc, "crps_bins": int(sel.size)})
        (out / f"extra_{j}.json").write_text(json.dumps(res))
        print(f"[gap] {j} {tgt} {assay} {lib['role']} {len(tiles)} windows "
              f"{time.time() - t0:.0f} s mse/var {res['mse_over_var']:.3f} "
              f"log k {res['oracle_log_k']:+.2f} crps {crps:.4f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
