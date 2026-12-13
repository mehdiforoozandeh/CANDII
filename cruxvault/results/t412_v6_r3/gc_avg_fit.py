"""Round-3 measurement (t412 plan v6, builder C24r3): the GC and mappability response of the
fold-free Average against single real tracks, on the pilot chromosomes (chr21, D32).

For every assay with an Average track and at least one fold-free real training track:
  real      per track (in_eic train, pooled, uniform, base row), thinned to the assay's
            round-2 set depth L (as QC v2 does): gc_slope, map_slope, acf_* (realism.track_stats,
            the QC v2 statistics); median, 10th and 90th percentile; map_slope also by run type
  avg       the Average itself (continuous mean rate): gc_slope, map_slope
  pois      a Poisson draw of the Average at the real tracks' median chr21 total at L
  pois_gc   the same, times the version-6 GC curve at its mean terms: exp(g x + q x^2), x = GC
            (225 bp) - 0.42, g = gc_lin.<assay> + lab.gc_lin_mean, q = E[min(N(gc_quad_mean,
            gc_quad_sd), 0)] (the terms `synthgen._gen_view` applies on top of the Average)
  map_exp   map_slope of the Average x (view kept fraction / typical kept fraction), the
            generator's expected rate, for the setups SE 36 bp and PE 100 bp (PE 76 bp for DNase)
  gc_resid  median real gc_slope - Average gc_slope: the part of the real GC response the
            Average does not already carry (priors key gc_resid.<assay>, round 3)

Usage (Solar, Slurm only; see fit_job.sh):
  python gc_avg_fit.py --real <tables> --average <h5> --features <h5> --exclude <txt>
      --priors <json> --depths <json> --out <json> [--chroms chr21] [--workers N]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import zlib
from pathlib import Path

import h5py
import numpy as np

from t412 import realism as RZ
from t412 import realism2 as R2
from t412 import synthgen as G
from t412.covfx import common as CM

STATS = ("gc_slope", "map_slope", "acf_25bp", "acf_100bp", "acf_1kb", "acf_10kb", "acf_100kb",
         "top1_share")
_F: dict = {}


def _q(v, q):
    v = [x for x in v if x is not None and math.isfinite(x)]
    return float(np.quantile(v, q)) if v else float("nan")


def _stats(x):
    s = RZ.track_stats(x, _F)
    return {k: float(s[k]) for k in STATS}


def _real(task):
    mid, path, p = task
    x, _ = R2.load_track(path, _F)
    x = np.maximum(np.where(np.isfinite(x), x, 0.0), 0.0)
    if p < 1.0:
        rng = np.random.default_rng([0, zlib.crc32(mid.encode())])
        x = rng.binomial(np.round(x).astype(np.int64), p).astype(np.float64)
    s = _stats(x)
    s["total"] = float(x[_F["valid"]].sum())
    return mid, s


def _avg(average, assay, F):
    with h5py.File(average, "r") as f:
        if assay not in f:
            return None
        g = f[assay]
        k = max(int(g.attrs.get("n_cells", 1)), 1)
        parts = []
        for c, n in zip(F["chroms"], F["lens"]):
            v = g[c][:n].astype(np.float64) / k if c in g else np.zeros(n)
            parts.append(np.concatenate([v, np.zeros(n - v.shape[0])]))
    x = np.concatenate(parts) * F["valid"]
    return x if x.sum() > 0 else None


def main(argv=None):
    ap = argparse.ArgumentParser()
    for a in ("--real", "--average", "--features", "--exclude", "--priors", "--depths", "--out"):
        ap.add_argument(a, required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    chroms = a.chroms.split(",")
    F = RZ.load_features(a.features, chroms)
    _F.update(F)
    gc = np.concatenate([CM._feat(a.features, c)[1] for c in chroms]).astype(np.float64)
    P, _ = G.load_priors(a.priors)
    depths = json.loads(Path(a.depths).read_text())
    xids = CM._exclude_ids(a.exclude)
    rows = R2.read_rows(a.real, xids)
    by = {r["measurement_id"]: r for r in rows}
    base = [r for r in rows if r.get("in_eic") == "train" and r.get("unit") == "pooled"
            and not R2._knob(r)]
    with h5py.File(a.average, "r") as f:
        have = set(f)
    assays = sorted({r["assay"] for r in base} & have)
    tasks, meta = [], {}
    for r in base:
        if r["assay"] not in assays:
            continue
        L = float(depths.get(r["assay"], depths["_default"]))
        ld = R2.covs(r, by)["log2_depth"]
        p = min(1.0, 2.0 ** (L - ld)) if math.isfinite(ld) else 1.0
        tasks.append((r["measurement_id"], RZ.counts_path(r, Path(a.real)), p))
        meta[r["measurement_id"]] = r
    with mp.get_context("fork").Pool(a.workers) as pool:
        real = dict(pool.map(_real, tasks, chunksize=1))
    mu_q, sd_q = P["lab.gc_quad_mean"], P["lab.gc_quad_sd"]
    z = -mu_q / sd_q
    q_mean = (mu_q * 0.5 * (1 + math.erf(z / math.sqrt(2)))
              - sd_q * math.exp(-z * z / 2) / math.sqrt(2 * math.pi))
    x = gc - 0.42
    valid = F["valid"]
    out = {"schema": "t412.v6_r3.gc_avg_fit.v1", "chroms": chroms, "priors": a.priors,
           "average": a.average, "table": a.real, "n_excluded_experiments": len(xids),
           "gc_quad_expected": q_mean, "lab.gc_lin_mean": P["lab.gc_lin_mean"], "assays": {}}
    rng = np.random.default_rng(12)
    for assay in assays:
        eta = _avg(a.average, assay, F)
        mids = [m for m, r in meta.items() if r["assay"] == assay]
        if eta is None or not mids:
            continue
        R = [real[m] for m in mids]
        rec = {"n_real": len(R), "L": float(depths.get(assay, depths["_default"])),
               "real": {k: {"median": _q([s[k] for s in R], 0.5),
                            "p10": _q([s[k] for s in R], 0.1),
                            "p90": _q([s[k] for s in R], 0.9)} for k in STATS},
               "real_map_by_runtype": {}}
        for rt in sorted({meta[m].get("run_type", "") for m in mids}):
            v = [real[m]["map_slope"] for m in mids if meta[m].get("run_type", "") == rt]
            rec["real_map_by_runtype"][rt] = {"n": len(v), "median": _q(v, 0.5)}
        tot = _q([s["total"] for s in R], 0.5)
        s_avg = RZ.track_stats(eta, F)
        rec["avg"] = {"gc_slope": float(s_avg["gc_slope"]),
                      "map_slope": float(s_avg["map_slope"])}
        lam = eta * (tot / eta[valid].sum())
        rec["pois"] = _stats(rng.poisson(lam).astype(np.float64))
        g = P.get(f"gc_lin.{assay}", 0.0) + P["lab.gc_lin_mean"]
        gcb = np.exp(np.clip(g * x + q_mean * x * x, -8, 8)) * valid
        lg = lam * gcb
        lg *= tot / lg[valid].sum()
        rec["pois_gc"] = _stats(rng.poisson(lg).astype(np.float64))
        rec["applied_gc_lin"] = g
        cls = G.C.assay_class(assay)
        tcls = "narrow_histone" if assay == G.C.CONTROL else cls
        mt = G.map_table(P, tcls, P[f"map.typ_len.{tcls}"], P[f"map.typ_pe.{tcls}"] > 0.5)
        mt = np.maximum(mt, P["average.map_typ_floor"])[F["mapcls"]]
        rec["map_exp"] = {}
        setups = (("single-ended", 36), ("paired-ended", 76 if cls.startswith("access") else 100))
        for rt, rl in setups:
            mpv = G.map_table(P, cls, rl, rt == "paired-ended")[F["mapcls"]]
            rec["map_exp"][f"{rt}_{rl}"] = float(RZ.track_stats(eta / mt * mpv, F)["map_slope"])
        rec["gc_resid"] = rec["real"]["gc_slope"]["median"] - rec["avg"]["gc_slope"]
        out["assays"][assay] = rec
        print(f"{assay}: n {len(R)} real gc {rec['real']['gc_slope']['median']:.2f} avg gc "
              f"{rec['avg']['gc_slope']:.2f} pois_gc gc {rec['pois_gc']['gc_slope']:.2f} "
              f"resid {rec['gc_resid']:.2f}", flush=True)
    Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
