#!/usr/bin/env python
"""Synthetic-libraries lead (t434): what tells the frozen model which library it predicts?

Forward passes of the frozen training-only run, imputation condition (the library is hidden, the
target is the second half of its reads, as in the calibration lead's seen-against-unseen check).
The same windows are predicted under several variants of the covariates that the model reads:

  v0_unchanged            the model as trained
  v1_out_ids_unknown      the target's categorical covariates (pipeline, pipeline version, lab,
                          platform, antibody, donor) read as "unknown"
  v2_out_depth_hidden     the target's depth hidden from the covariate encoder (the depth offset
                          of the count mean is kept)
  v3_out_all_neutral      every target covariate neutral in the encoder
  v4_in_out_all_neutral   every covariate of the inputs and of the target neutral in the encoders
  v5_out_swapped          the target's categorical covariates replaced by those of another
                          TRAINING library of the same assay in another cell type

Variants v1 to v4 use the model's own `covariate_drop_fields` path (`model.cov_drop`), which acts
on the encoder copies only. For v0 the script also tests two measurement-layer ideas on the frozen
network: (a) the oracle enrichment strength per library (a diagnostic ceiling, never a method), and
(b) a predictive distribution that integrates over an unknown enrichment strength.

    python shortcut.py --calib-code DIR --run R --evalset EV --libs LIBS.tsv --task i --n-tasks k
                       --n-regions 24 --out D --threads T
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

SIGMAS = (0.25, 0.5, 0.75, 1.0)           # log SD of the enrichment strength (natural log)
KGRID = np.exp(np.linspace(-1.6, 1.6, 33))
GH_X, GH_W = np.polynomial.hermite_e.hermegauss(9)
GH_W = GH_W / GH_W.sum()


def strength_mu(mu, core, k):
    """Mean under enrichment strength k: background + k x (signal above background), with the
    track total kept. core = 1 is a uniform library."""
    bg = mu / np.maximum(core, 1e-9)
    m = bg * np.maximum(1.0 + k * (core - 1.0), 0.05)
    return m * (mu.sum() / max(m.sum(), 1e-12))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib-code", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--libs", required=True)
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--n-regions", type=int, default=24)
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
    assert hasattr(model, "cov_drop") and model.cov_drop == {}, "the run must have no dropped field"
    K = len(META_COLUMNS)
    cat = tuple(i for i, c in enumerate(META_COLUMNS) if c.endswith("_id"))
    allc = tuple(range(K))
    variants = {"v0_unchanged": {}, "v1_out_ids_unknown": {"drop": ((), cat)},
                "v2_out_depth_hidden": {"drop": ((), (0,))},
                "v3_out_all_neutral": {"drop": ((), allc)},
                "v4_in_out_all_neutral": {"drop": (allc, allc)}, "v5_out_swapped": {}}
    libs_all = CH.read_libs(a.libs)
    sub = [l for l in libs_all if l["step1"] == "1"]
    regs = CH.eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)
             if s + (k + 1) * fz.L <= fz.ds.n_bins.get(c, 0)]
    out = Path(a.out)
    S_MU, PIT_GRID = CH.S_MU, CH.PIT_GRID
    keys = ("N", "y", "mu_imp", "cov90_imp", "cov90_cal_imp", "nll_imp", "y2", "mu2_imp",
            "ymu_imp", "l_y", "l_y2", "l_mu_imp", "l_mu2_imp", "l_ymu_imp")
    for task in range(a.task, a.task + a.n_tasks):
        if task >= len(sub):
            break
        lib = sub[task]
        tgt, assay = lib["target"], lib["assay"]
        if all((out / f"{v}_seed0" / f"step1_{task}.json").exists() for v in variants) \
                and (out / "strength" / f"strength_{task}.json").exists():
            continue
        t = C.TRACK_INDEX[assay]
        inputs = fz.inputs_of(lib)
        donors = [l for l in libs_all if l["role"] == "train" and l["assay"] == assay
                  and l["cell"] != lib["cell"] and l["target"] != tgt]
        donor = donors[task % len(donors)] if donors else None
        c_swap = None
        if donor is not None:
            wd = fz.ds.window(tiles[0][0], tiles[0][1], fz.inputs_of(donor), [donor["target"]],
                              target_file="pr2")
            c_swap = wd["c_out"][t].clone()
        acc = {v: {k: np.zeros((1, S_MU)) for k in keys} for v in variants}
        pit = {v: np.zeros((1, S_MU, len(PIT_GRID))) for v in variants}
        keep = {k: [] for k in ("y", "mu", "n", "core")}
        rng = np.random.default_rng([434, task])
        t0 = time.time()
        for b0 in range(0, len(tiles), a.batch):
            wins = [fz.ds.window(c, s, inputs, [tgt], target_file="pr2")
                    for c, s in tiles[b0:b0 + a.batch]]
            y = np.stack([w["y_counts"][:, t].numpy() for w in wins]).astype(np.float64).reshape(-1)
            for v, drop in variants.items():
                if v == "v5_out_swapped" and c_swap is None:
                    continue
                batch = C.collate(wins)
                if v == "v5_out_swapped":
                    co = batch["c_out"].clone()
                    for i in cat:               # identity only; the processing columns stay true
                        co[:, t, i] = c_swap[i]
                    batch["c_out"] = co
                model.cov_drop = drop
                with torch.no_grad():
                    o = model(batch)
                model.cov_drop = {}
                mu = o["mu"][:, :, t].double().numpy().reshape(-1)
                n = o["n"][:, :, t].double().numpy().reshape(-1)
                if v == "v0_unchanged":
                    keep["y"].append(y); keep["mu"].append(mu); keep["n"].append(n)
                    keep["core"].append(o["core"][:, :, t].double().numpy().reshape(-1))
                g = np.searchsorted(CH.MU_EDGES, mu, side="right")
                bc = lambda x: np.bincount(g, weights=x, minlength=S_MU)  # noqa
                A = acc[v]
                st = CH.dist_stats_bins(y, mu, n, rng)
                ly, lm = np.log1p(y), np.log1p(mu)
                A["N"][0] += np.bincount(g, minlength=S_MU)
                for k, x in (("y", y), ("mu_imp", mu), ("cov90_imp", st["cov90"]),
                             ("cov90_cal_imp", st["cov90_cal"]), ("nll_imp", st["nll"]),
                             ("y2", y * y), ("mu2_imp", mu * mu), ("ymu_imp", y * mu), ("l_y", ly),
                             ("l_y2", ly * ly), ("l_mu_imp", lm), ("l_mu2_imp", lm * lm),
                             ("l_ymu_imp", ly * lm)):
                    A[k][0] += bc(x)
                for j in range(len(PIT_GRID)):
                    pit[v][0, :, j] += bc(st["pit"][j])
        meta = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
                "group": CH.mark_group(assay), "windows": len(tiles), "inputs": inputs,
                "donor": donor["target"] if donor else "", "seconds": time.time() - t0}
        for v in variants:
            if v == "v5_out_swapped" and c_swap is None:
                continue
            d = out / f"{v}_seed0"
            d.mkdir(parents=True, exist_ok=True)
            np.savez(d / f"step1_{task}.npz", **acc[v], pit_imp=pit[v])
            (d / f"step1_{task}.json").write_text(json.dumps(meta, indent=1))
        # ---------------------------------------------- measurement-layer checks on v0
        y, mu, n, core = (np.concatenate(keep[k]) for k in ("y", "mu", "n", "core"))
        vy = max(float(y.var()), 1e-12)
        res = {**{k: meta[k] for k in ("target", "assay", "cell", "role", "group")},
               "bins": int(y.shape[0]), "core_p50": float(np.median(core)),
               "core_p99": float(np.quantile(core, 0.99)),
               "mse_over_var": float(((y - mu) ** 2).mean() / vy),
               "mse_over_var_oracle_scale": float(((y - mu * y.sum() / mu.sum()) ** 2).mean() / vy),
               "mse_over_var_oracle_affine": float(1.0 - np.corrcoef(y, mu)[0, 1] ** 2)}
        # (a) oracle strength: the k that minimizes the Poisson deviance, and its squared error
        dev, mse = [], []
        for k in KGRID:
            m = strength_mu(mu, core, k)
            dev.append(float(2 * (np.where(y > 0, y * np.log(np.maximum(y, 1e-12) / m), 0.0)
                                  - (y - m)).mean()))
            mse.append(float(((y - m) ** 2).mean() / vy))
        j = int(np.argmin(dev))
        res.update({"oracle_log_k": float(np.log(KGRID[j])), "dev_k1": dev[len(KGRID) // 2],
                    "dev_oracle_k": dev[j], "mse_over_var_oracle_k": mse[j],
                    "oracle_log_k_by_mse": float(np.log(KGRID[int(np.argmin(mse))])),
                    "mse_over_var_best_k": float(min(mse))})
        # (b) a predictive distribution that integrates over the strength, log k ~ Normal(0, s)
        rs = np.random.default_rng([435, task])
        sub_i = rs.choice(y.shape[0], min(120000, y.shape[0]), replace=False)
        ys, mus, ns, cs = y[sub_i], mu[sub_i], n[sub_i], core[sub_i]
        gs = np.searchsorted(CH.MU_EDGES, mus, side="right")
        marg = {}
        for s in (0.0,) + SIGMAS:
            ks = np.exp(s * GH_X - 0.5 * s * s) if s > 0 else np.array([1.0])
            ws = GH_W if s > 0 else np.array([1.0])
            mk = [strength_mu(mu, core, k)[sub_i] for k in ks]
            Fy = sum(w * CH.nb_cdf(ys, ns, m) for w, m in zip(ws, mk))
            Fm = sum(w * CH.nb_cdf(ys - 1.0, ns, m) for w, m in zip(ws, mk))
            pick = rs.choice(len(ks), ys.shape[0], p=ws)
            msel = np.choose(pick, mk)
            yd = rs.poisson(rs.gamma(shape=ns, scale=msel / ns)).astype(np.float64)
            Sy = sum(w * CH.nb_cdf(yd, ns, m) for w, m in zip(ws, mk))
            Sm = sum(w * CH.nb_cdf(yd - 1.0, ns, m) for w, m in zip(ws, mk))
            den = np.maximum(Fy - Fm, 1e-12)
            pitc = np.array([np.clip((u - Fm) / den, 0, 1) for u in PIT_GRID])
            nll = -np.log(np.maximum(Fy - Fm, 1e-300))
            cov, cal = ((Fy >= 0.05) & (Fm < 0.95)), ((Sy >= 0.05) & (Sm < 0.95))
            hi, lo = gs >= 9, gs == 0
            marg[f"{s:g}"] = {
                "cov90": float(cov.mean()), "cov90_cal": float(cal.mean()),
                "pit_sum": pitc.sum(1).tolist(), "n": int(ys.shape[0]),
                "nll": float(nll.mean()),
                "cov90_hi": float(cov[hi].mean()) if hi.any() else None,
                "cov90_cal_hi": float(cal[hi].mean()) if hi.any() else None,
                "cov90_lo": float(cov[lo].mean()) if lo.any() else None,
                "cov90_cal_lo": float(cal[lo].mean()) if lo.any() else None,
                "n_hi": int(hi.sum()), "n_lo": int(lo.sum()),
                "cov_sum": float(cov.sum()), "cal_sum": float(cal.sum()),
                "cov_hi_sum": float(cov[hi].sum()), "cal_hi_sum": float(cal[hi].sum()),
                "cov_lo_sum": float(cov[lo].sum()), "cal_lo_sum": float(cal[lo].sum()),
                "nll_sum": float(nll.sum())}
        res["marginal"] = marg
        (out / "strength").mkdir(parents=True, exist_ok=True)
        (out / "strength" / f"strength_{task}.json").write_text(json.dumps(res, indent=1))
        print(f"[shortcut] {task} {tgt} {assay} {lib['role']} {len(tiles)} windows "
              f"{time.time() - t0:.0f} s oracle log k {res['oracle_log_k']:+.2f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
