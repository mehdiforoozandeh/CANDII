#!/usr/bin/env python
"""Calibration diagnosis of the stored count distributions (read-only on the stores).

For every imputation target of the regime `leave_one_assay_out` and every prediction store given
(`--store name=dir`, e.g. the three seeds and their ensemble), this reads the stored negative
binomial (n, mu) of each 25 bp bin of the scored regions, the observed counts (counts.h5) and the
two pseudoreplicate halves (pr1.h5, pr2.h5), and accumulates sufficient statistics per stratum of
the predicted mean. Nothing is fitted and nothing is written outside `--out`.

    python diag_bins.py run    --evalset EV --fits FITS --store seed0=DIR ... --out OUT [--workers 8]
    python diag_bins.py tables --out OUT        -> OUT/tables/*.tsv (small; these go to the vault)

Strata (two groupings of the same bins):
  mu   the predicted mean count of the bin, fixed edges MU_EDGES
  enr  the predicted mean over the target's own mean predicted count (a depth-free enrichment),
       fixed edges ENR_EDGES

Statistics per (target, store, stratum), all sums over bins (so they pool exactly):
  N, y, mu, exc = mu^2/n (the predicted variance above Poisson), se = (y - mu)^2, logn, logn2,
  n_lo / n_hi (bins at the head's clamps 1e-3 / 1e4), nll (NB negative log-likelihood)
  zero_obs, zero_exp           observed zeros and the NB's P(0)
  covL_obs, covL_sim           L in 50, 90, 98: the bin's count is inside the central L% interval
                               of its NB (y >= q_lo and y <= q_hi, i.e. F(y) >= lo and F(y-1) < hi);
                               `_sim` is the same indicator on one draw from the predicted NB, the
                               value a calibrated model gets (discrete intervals over-cover)
  hi99_obs/sim, hi999_obs/sim  count above the 99th / 99.9th predicted percentile (F(y-1) >= q)
  lo05_obs/sim                 count below the 5th predicted percentile (F(y) < 0.05)
  fbar[27]                     the non-randomized PIT curve (sums of clip((u - F(y-1)) / (F(y) -
                               F(y-1)), 0, 1)) on GRID = the scorer's 21 points and 6 tail points
  hist_obs/sim[13]             histogram of the count (0..11, 12+), observed and one NB draw
  *_r                          the same after one multiplicative rescale of mu per target,
                               c = sum(y) / sum(mu) (the oracle scale of the mean; n kept)
  pv_h, rv_h, N_h              predicted NB variance at the first half's depth and the half-pair
                               value (a - b)^2 / 2, as metrics.variance_ratio matches the depths
  mvar, mexc                   (ensemble only) variance of the member means and mean member excess
  fb_nfac[13, S_mu, 21]        PIT sums on every 8th bin with n multiplied by 2^k, k in NFAC
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

FIT_REGIME = "leave_one_assay_out"
P_EPS = 1e-9
SCORER_GRID = np.linspace(0.0, 1.0, 21)
GRID = np.unique(np.concatenate([SCORER_GRID, [0.005, 0.01, 0.025, 0.975, 0.99, 0.995]]))
IS_SCORER = np.isin(np.round(GRID, 6), np.round(SCORER_GRID, 6))
MU_EDGES = np.array([0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6])
ENR_EDGES = np.array([0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
S_MU, S_ENR = len(MU_EDGES) + 1, len(ENR_EDGES) + 1
S = S_MU + S_ENR
NFAC = np.arange(-3.0, 3.01, 0.5)
HIST = 13
SUB = 8
SCALARS = ["N", "y", "mu", "exc", "se", "logn", "logn2", "n_lo", "n_hi", "nll", "zero_obs",
           "zero_exp", "cov50_obs", "cov50_sim", "cov90_obs", "cov90_sim", "cov98_obs",
           "cov98_sim", "hi99_obs", "hi99_sim", "hi999_obs", "hi999_sim", "lo05_obs", "lo05_sim",
           "se_r", "exc_r", "mu_r", "nll_r", "cov90_obs_r", "pv_h", "rv_h", "N_h", "mvar", "mexc"]
G = {}


def key_file(key: str) -> str:
    return hashlib.sha1(key.encode("utf-8")).hexdigest() + ".npz"


def nb_p(n, mu):
    return np.clip(n / (n + mu), P_EPS, 1.0 - P_EPS)


def nb_cdf(k, n, p):
    from scipy.special import betainc
    return np.where(k >= 0, betainc(n, np.maximum(k, 0.0) + 1.0, p), 0.0)


def nb_nll(y, n, p):
    from scipy.special import gammaln
    return -(gammaln(y + n) - gammaln(n) - gammaln(y + 1.0) + n * np.log(p) + y * np.log1p(-p))


def read_h5(path, regions, rb):
    import h5py
    out = np.zeros((len(regions), rb), np.float64)
    with h5py.File(path, "r") as f:
        for i, (c, s) in enumerate(regions):
            ds = f[c]
            e = min(s + rb, ds.shape[0])
            if e > s:
                out[i, : e - s] = ds[s:e]
        dep = float(f.attrs.get("depth_reads", 0) or 0)
    return out.reshape(-1), dep


def groups(mu):
    g_mu = np.searchsorted(MU_EDGES, mu, side="right")
    g_en = np.searchsorted(ENR_EDGES, mu / mu.mean(), side="right")
    return g_mu, g_en


def bc2(g_mu, g_en, w):
    return np.concatenate([np.bincount(g_mu, weights=w, minlength=S_MU),
                           np.bincount(g_en, weights=w, minlength=S_ENR)])


def pit_sums(Flo, Fhi, g_mu, g_en):
    den = np.maximum(Fhi - Flo, 1e-12)
    out = np.zeros((S, len(GRID)))
    for j, u in enumerate(GRID):
        out[:, j] = bc2(g_mu, g_en, np.clip((u - Flo) / den, 0.0, 1.0))
    return out


def one_store(y, n, mu, a, b, share, rng):
    """Statistics of one store on one target. a, b: the depth-matched halves (or None)."""
    sc = {k: np.zeros(S) for k in SCALARS}
    g_mu, g_en = groups(mu)
    f = lambda w: bc2(g_mu, g_en, np.asarray(w, np.float64))  # noqa: E731
    p = nb_p(n, mu)
    Fy, Fm = nb_cdf(y, n, p), nb_cdf(y - 1.0, n, p)
    ys = rng.poisson(rng.gamma(shape=n, scale=mu / n)).astype(np.float64)
    Sy, Sm = nb_cdf(ys, n, p), nb_cdf(ys - 1.0, n, p)
    ln = np.log(n)
    sc["N"] = f(np.ones_like(y)); sc["y"] = f(y); sc["mu"] = f(mu); sc["exc"] = f(mu * mu / n)
    sc["se"] = f((y - mu) ** 2); sc["logn"] = f(ln); sc["logn2"] = f(ln * ln)
    sc["n_lo"] = f(n <= 1.01e-3); sc["n_hi"] = f(n >= 0.99e4); sc["nll"] = f(nb_nll(y, n, p))
    sc["zero_obs"] = f(y == 0); sc["zero_exp"] = f(np.exp(n * np.log(p)))
    for L in (50, 90, 98):
        lo = (1.0 - L / 100.0) / 2.0
        sc[f"cov{L}_obs"] = f((Fy >= lo) & (Fm < 1.0 - lo))
        sc[f"cov{L}_sim"] = f((Sy >= lo) & (Sm < 1.0 - lo))
    sc["hi99_obs"] = f(Fm >= 0.99); sc["hi99_sim"] = f(Sm >= 0.99)
    sc["hi999_obs"] = f(Fm >= 0.999); sc["hi999_sim"] = f(Sm >= 0.999)
    sc["lo05_obs"] = f(Fy < 0.05); sc["lo05_sim"] = f(Sy < 0.05)
    fbar = pit_sums(Fm, Fy, g_mu, g_en)
    hist_obs = np.zeros((S, HIST)); hist_sim = np.zeros((S, HIST))
    yc, sc_ = np.minimum(y, HIST - 1).astype(np.int64), np.minimum(ys, HIST - 1).astype(np.int64)
    for h in range(HIST):
        hist_obs[:, h] = f(yc == h); hist_sim[:, h] = f(sc_ == h)
    # one multiplicative rescale of the mean per target (the oracle scale), n kept
    c = float(y.sum() / mu.sum())
    mur = c * mu
    pr = nb_p(n, mur)
    Ry, Rm = nb_cdf(y, n, pr), nb_cdf(y - 1.0, n, pr)
    sc["se_r"] = f((y - mur) ** 2); sc["exc_r"] = f(mur * mur / n); sc["mu_r"] = f(mur)
    sc["nll_r"] = f(nb_nll(y, n, pr)); sc["cov90_obs_r"] = f((Ry >= 0.05) & (Rm < 0.95))
    fbar_r = pit_sums(Rm, Ry, g_mu, g_en)
    if a is not None:
        muh = share * mu
        sc["pv_h"] = f(muh + muh * muh / n); sc["rv_h"] = f(0.5 * (a - b) ** 2)
        sc["N_h"] = sc["N"].copy()
    # n multiplied by 2^k on every SUB-th bin, strata of mu only
    idx = np.arange(0, y.size, SUB)
    ysb, nsb, musb, gsb = y[idx], n[idx], mu[idx], g_mu[idx]
    fb_nfac = np.zeros((len(NFAC), S_MU, len(SCORER_GRID)))
    for i, k in enumerate(NFAC):
        n2 = nsb * 2.0 ** k
        p2 = nb_p(n2, musb)
        lo, hi = nb_cdf(ysb - 1.0, n2, p2), nb_cdf(ysb, n2, p2)
        den = np.maximum(hi - lo, 1e-12)
        for j, u in enumerate(SCORER_GRID):
            fb_nfac[i, :, j] = np.bincount(gsb, weights=np.clip((u - lo) / den, 0.0, 1.0),
                                           minlength=S_MU)
    n_sub = np.bincount(gsb, minlength=S_MU).astype(np.float64)
    return sc, fbar, fbar_r, hist_obs, hist_sim, fb_nfac, n_sub, c, (g_mu, g_en)


def _init(g: dict) -> None:
    G.update(g)


def work(ti: int) -> dict:
    t0 = time.time()
    tgt = G["targets"][ti]
    row = G["rows"][tgt]
    regions, rb = G["regions"], G["rb"]
    cpath = Path(row["counts_path"][3:])
    y, _ = read_h5(cpath, regions, rb)
    halves = None
    p1, p2 = cpath.with_name("pr1.h5"), cpath.with_name("pr2.h5")
    if str(row.get("has_pseudoreps", "")).strip() in ("1", "true", "True") and p1.is_file() \
            and p2.is_file():
        a, d1 = read_h5(p1, regions, rb)
        b, d2 = read_h5(p2, regions, rb)
        if not (d1 > 0 and d2 > 0):
            d1 = d2 = 0.5
        f1, f2 = d1 / (d1 + d2), d2 / (d1 + d2)
        halves = (a, b, f1, f2)
    arrs = {}
    for name, d in G["stores"]:
        with np.load(Path(d) / key_file(f"item/{tgt}/{FIT_REGIME}")) as z:
            arrs[name] = (z["n"].astype(np.float64).reshape(-1), z["mu"].astype(np.float64).reshape(-1))
        if arrs[name][0].size != y.size:
            raise SystemExit(f"{tgt} {name}: {arrs[name][0].size} bins in the store, {y.size} read")
    ok = np.isfinite(y)
    for n, mu in arrs.values():
        ok &= np.isfinite(n) & np.isfinite(mu) & (n > 0) & (mu > 0)
    out = {"target": tgt, "n_bins": int(y.size), "n_ok": int(ok.sum()), "stores": {}}
    y = y[ok]
    rngh = np.random.default_rng(0)
    share = None
    if halves is not None:
        a, b, f1, f2 = halves
        a, b = a[ok], b[ok]
        r = f1 / f2                      # metrics.variance_ratio: depth(a) / depth(b)
        share = f1
        if r < 1.0:
            b = rngh.binomial(b.astype(np.int64), r).astype(np.float64)
        elif r > 1.0:
            a = rngh.binomial(a.astype(np.int64), 1.0 / r).astype(np.float64)
            share = f1 / r
        out["half_shares"] = [f1, f2]
        out["half_totals"] = [float(a.sum()), float(b.sum())]
    seeds = [k for k, _ in G["stores"] if k.startswith("seed")]
    for vi, (name, _) in enumerate(G["stores"]):
        n, mu = arrs[name][0][ok], arrs[name][1][ok]
        rng = np.random.default_rng([434, ti, vi])
        sc, fbar, fbar_r, ho, hs, fbn, nsub, c, (g_mu, g_en) = one_store(
            y, n, mu, a if halves else None, b if halves else None, share, rng)
        extra = {}
        if name.startswith("ens") and len(seeds) > 1:
            mk = np.stack([arrs[s][1][ok] for s in seeds])
            nk = np.stack([arrs[s][0][ok] for s in seeds])
            sc["mvar"] = bc2(g_mu, g_en, mk.var(0))
            sc["mexc"] = bc2(g_mu, g_en, (mk * mk / nk).mean(0))
            m = mk.mean(0)
            ex = (mk * mk / nk).mean(0) + mk.var(0)
            extra["ens_max_rel_mu"] = float(np.max(np.abs(m - mu) / np.maximum(mu, 1e-12)))
            extra["ens_max_rel_n"] = float(np.max(np.abs(m * m / ex - n) / n))
            del mk, nk
        out["stores"][name] = {"sc": np.stack([sc[k] for k in SCALARS]), "fbar": fbar,
                               "fbar_r": fbar_r, "hist_obs": ho, "hist_sim": hs, "fb_nfac": fbn,
                               "n_sub": nsub, "c": c, "mean_mu": float(mu.mean()), **extra}
    out["seconds"] = time.time() - t0
    print(f"[diag] {ti} {tgt} {out['n_ok']} bins {out['seconds']:.0f} s", flush=True)
    return out


def cmd_run(a) -> int:
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ev = json.loads(Path(a.evalset).read_text())
    fits = json.loads(Path(a.fits).read_text())
    regions = [(str(c), int(s)) for c, s in ev["regions"]]
    stores = [tuple(s.split("=", 1)) for s in a.store]
    head = json.loads((Path(stores[0][1]) / "STORE.json").read_text())
    rb = int(head["region_bins"])
    with open(Path(ev["tables_dir"]) / "measurements.tsv", encoding="utf-8") as fh:
        allrows = list(csv.DictReader(fh, delimiter="\t"))
    rows = {r["measurement_id"]: r for r in allrows}
    targets = sorted(t for t in fits["targets"]
                     if all((Path(d) / key_file(f"item/{t}/{FIT_REGIME}")).is_file()
                            for _, d in stores))
    missing = sorted(set(fits["targets"]) - set(targets))
    for t in targets:
        if not rows[t]["counts_path"].startswith("h5:"):
            raise SystemExit(f"{t}: not an h5 counts path")
    if a.limit:
        targets = targets[: a.limit]
    G.update(targets=targets, rows=rows, regions=regions, rb=rb, stores=stores)
    print(f"[diag] {len(targets)} targets, {len(regions)} regions x {rb} bins, stores "
          f"{[s for s, _ in stores]}, not in every store: {missing}", flush=True)
    with Pool(a.workers, initializer=_init, initargs=(dict(G),)) as pool:
        res = pool.map(work, range(len(targets)), chunksize=1)
    names = [s for s, _ in stores]
    T, V = len(targets), len(names)
    pack = {k: np.zeros((T, V) + res[0]["stores"][names[0]][k].shape)
            for k in ("sc", "fbar", "fbar_r", "hist_obs", "hist_sim", "fb_nfac", "n_sub")}
    meta = {"targets": [], "stores": names, "store_dirs": dict(stores), "scalars": SCALARS,
            "grid": GRID.tolist(), "mu_edges": MU_EDGES.tolist(), "enr_edges": ENR_EDGES.tolist(),
            "nfac": NFAC.tolist(), "regions": len(regions), "region_bins": rb,
            "evalset_sha256": head.get("evalset_sha256"), "missing": missing,
            "fits": str(a.fits)}
    keep = ("assay", "assay_class", "cell", "in_eic", "depth_reads", "depth_fragments", "run_type",
            "read_length", "dedup", "frag_len", "lab", "nsc", "rsc", "nrf", "pbc1", "frip")
    for ti, r in enumerate(res):
        for vi, nm in enumerate(names):
            for k in pack:
                pack[k][ti, vi] = r["stores"][nm][k]
        m = {"target": r["target"], "n_bins": r["n_bins"], "n_ok": r["n_ok"],
             "half_shares": r.get("half_shares"), "half_totals": r.get("half_totals"),
             "fit": fits["targets"][r["target"]],
             **{k: rows[r["target"]].get(k, "") for k in keep},
             "per_store": {nm: {k: v for k, v in r["stores"][nm].items()
                                if isinstance(v, float)} for nm in names}}
        meta["targets"].append(m)
    # the measurement table's base views, for the train-versus-validation depth comparison
    meta["base_rows"] = [{k: r.get(k, "") for k in ("measurement_id",) + keep[:9]}
                         for r in allrows if r["measurement_id"].endswith(".pooled.uniform.base")]
    np.savez_compressed(out / "stats.npz", **pack)
    (out / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    print("[diag] wrote stats.npz and meta.json", flush=True)
    return cmd_tables(a)


# ------------------------------------------------------------------------------------- tables

def pit_dev(fb, N):
    """Mean |F_bar(u) - u| on the scorer's 21-point grid, from PIT sums over the 27-point GRID."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return float(np.mean(np.abs(fb[IS_SCORER] / N - GRID[IS_SCORER]))) if N > 0 else float("nan")


def fmt(x):
    if isinstance(x, str):
        return x
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    return f"{x:.6g}"


def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(v) for v in r) + "\n")
    print(f"[tables] {path} {len(rows)} rows", flush=True)


def stratum_names():
    def lab(edges, pre):
        e = [0.0] + list(edges) + [float("inf")]
        return [f"{pre}[{e[i]:g},{e[i + 1]:g})" for i in range(len(e) - 1)]
    return lab(MU_EDGES, "mu") + lab(ENR_EDGES, "enr")


def derived(s, fb, fbr):
    """Row of derived quantities from summed scalars s (dict), PIT sums fb and fbr."""
    N = s["N"]
    if N <= 0:
        return None
    d = lambda a_, b_: (a_ / b_) if b_ > 0 else float("nan")  # noqa: E731
    pv = s["mu"] + s["exc"]
    pvr = s["mu_r"] + s["exc_r"]
    return [N, s["y"] / N, s["mu"] / N, d(s["y"], s["mu"]), pv / N, s["se"] / N, d(pv, s["se"]),
            d(s["exc"], pv), float(np.exp(s["logn"] / N)),
            float(np.sqrt(max(s["logn2"] / N - (s["logn"] / N) ** 2, 0.0))),
            s["n_lo"] / N, s["n_hi"] / N, s["nll"] / N, s["zero_obs"] / N, s["zero_exp"] / N,
            s["cov50_obs"] / N, s["cov50_sim"] / N, s["cov90_obs"] / N, s["cov90_sim"] / N,
            s["cov98_obs"] / N, s["cov98_sim"] / N, s["hi99_obs"] / N, s["hi99_sim"] / N,
            s["hi999_obs"] / N, s["hi999_sim"] / N, s["lo05_obs"] / N, s["lo05_sim"] / N,
            pit_dev(fb, N), pit_dev(fbr, N), d(pvr, s["se_r"]), s["nll_r"] / N,
            s["cov90_obs_r"] / N, d(s["pv_h"], s["rv_h"]),
            d(2.0 * s["rv_h"], s["se"]) if s["N_h"] > 0 else float("nan"),
            d(s["mvar"], s["mvar"] + s["mexc"]) if s["mvar"] > 0 else float("nan")]


DER = ["N", "mean_y", "mean_mu", "y_over_mu", "pred_var", "obs_sq_err", "pred_var_over_sq_err",
       "excess_share_of_pred_var", "n_geo_mean", "sd_log_n", "share_n_at_min", "share_n_at_max",
       "nll", "zero_obs", "zero_exp", "cov50_obs", "cov50_calibrated", "cov90_obs",
       "cov90_calibrated", "cov98_obs", "cov98_calibrated", "above_p99_obs", "above_p99_calibrated",
       "above_p999_obs", "above_p999_calibrated", "below_p05_obs", "below_p05_calibrated",
       "pit_dev", "pit_dev_mean_rescaled", "pred_var_over_sq_err_mean_rescaled",
       "nll_mean_rescaled", "cov90_obs_mean_rescaled", "pred_over_half_pair_var",
       "sampling_share_of_sq_err", "member_mean_var_share_of_excess"]


def cmd_tables(a) -> int:
    out = Path(a.out)
    tdir = out / "tables"
    tdir.mkdir(exist_ok=True)
    z = np.load(out / "stats.npz")
    meta = json.loads((out / "meta.json").read_text())
    sc, fbar, fbar_r = z["sc"], z["fbar"], z["fbar_r"]
    names, T = meta["stores"], len(meta["targets"])
    si = {k: i for i, k in enumerate(SCALARS)}
    sn = stratum_names()
    assays = [m["assay"] for m in meta["targets"]]
    classes = [m["assay_class"] for m in meta["targets"]]
    depth = np.array([float(m["depth_reads"] or m["depth_fragments"] or "nan")
                      for m in meta["targets"]])
    # depth tertile within assay is undefined for single-target assays: tertiles over all targets
    q = np.nanquantile(depth, [1 / 3, 2 / 3])
    dter = [f"depth_tertile_{int(np.searchsorted(q, d, side='right')) + 1}" for d in depth]
    sets = {"ALL_BINS": list(range(T))}
    for lab_, vals in (("assay", assays), ("class", classes), ("depth", dter),
                       ("run_type", [m["run_type"] for m in meta["targets"]]),
                       ("cell", [m["cell"] for m in meta["targets"]])):
        for v in sorted(set(vals)):
            sets[f"{lab_}:{v}"] = [i for i in range(T) if vals[i] == v]

    def summed(idx, vi, k):
        s = {nm: float(sc[idx, vi, si[nm], k].sum()) for nm in SCALARS}
        return s, fbar[idx, vi, k].sum(0), fbar_r[idx, vi, k].sum(0)

    def summed_all(idx, vi, ks):
        s = {nm: float(sc[idx, vi, si[nm]][:, ks].sum()) for nm in SCALARS}
        return s, fbar[idx, vi][:, ks].sum((0, 1)), fbar_r[idx, vi][:, ks].sum((0, 1))

    rows, curves = [], []
    mu_ks = list(range(S_MU))
    for vi, nm in enumerate(names):
        for g, idx in sets.items():
            s, fb, fbr = summed_all(idx, vi, mu_ks)
            d = derived(s, fb, fbr)
            rows.append([nm, g, len(idx), "all"] + d)
            curves.append([nm, g, "all", "as_predicted", s["N"]] + list(fb / s["N"]))
            curves.append([nm, g, "all", "mean_rescaled", s["N"]] + list(fbr / s["N"]))
            if g.startswith("cell:"):
                continue
            for k in range(S):
                s, fb, fbr = summed(idx, vi, k)
                d = derived(s, fb, fbr)
                if d is None:
                    continue
                rows.append([nm, g, len(idx), sn[k]] + d)
                if g == "ALL_BINS" or g.startswith("class:"):
                    curves.append([nm, g, sn[k], "as_predicted", s["N"]] + list(fb / s["N"]))
                    curves.append([nm, g, sn[k], "mean_rescaled", s["N"]] + list(fbr / s["N"]))
    write_tsv(tdir / "by_stratum.tsv", ["store", "group", "n_targets", "stratum"] + DER, rows)
    write_tsv(tdir / "pit_curves.tsv", ["store", "group", "stratum", "mean", "N"]
              + [f"Fbar({u:g})" for u in GRID], curves)

    # per target
    rows = []
    nf = np.array(meta["nfac"])
    fbn, nsub = z["fb_nfac"], z["n_sub"]

    def best_factor(fb, N):
        dev = np.array([np.mean(np.abs(fb[i] / N - SCORER_GRID)) for i in range(len(nf))])
        j = int(np.argmin(dev))
        return float(nf[j]), float(dev[j]), float(dev[list(nf).index(0.0)])

    for ti, m in enumerate(meta["targets"]):
        for vi, nm in enumerate(names):
            s, fb, fbr = summed_all([ti], vi, mu_ks)
            d = derived(s, fb, fbr)
            bf = best_factor(fbn[ti, vi].sum(1), nsub[ti, vi].sum())
            rows.append([m["target"], m["assay"], m["assay_class"], m["cell"], m["in_eic"],
                         m["run_type"], m["read_length"], m["dedup"], depth[ti], dter[ti],
                         str(m["fit"].get("active_dedup")), nm, m["per_store"][nm]["c"],
                         m["per_store"][nm]["mean_mu"]] + d + list(bf))
    write_tsv(tdir / "per_target.tsv",
              ["target", "assay", "assay_class", "cell", "role", "run_type", "read_length", "dedup",
               "depth_reads", "depth_tertile", "single_end_dedup_render", "store",
               "oracle_mean_scale", "mean_mu"] + DER
              + ["best_log2_n_factor", "pit_dev_at_best_factor", "pit_dev_at_factor_1_subsample"],
              rows)

    # n-factor scan by group and stratum of mu
    rows = []
    for vi, nm in enumerate(names):
        for g, idx in sets.items():
            if g.startswith("cell:") or g.startswith("assay:"):
                continue
            for k in list(range(S_MU)) + ["all"]:
                fb = fbn[idx, vi].sum(0) if k == "all" else fbn[idx, vi][:, :, k:k + 1].sum(0)
                N = nsub[idx, vi].sum() if k == "all" else nsub[idx, vi][:, k].sum()
                if N <= 0:
                    continue
                fb = fb.sum(1)
                dev = [float(np.mean(np.abs(fb[i] / N - SCORER_GRID))) for i in range(len(nf))]
                rows.append([nm, g, "all" if k == "all" else sn[k], N,
                             float(nf[int(np.argmin(dev))])] + dev)
    write_tsv(tdir / "n_factor_scan.tsv", ["store", "group", "stratum", "N_subsample",
                                           "best_log2_n_factor"]
              + [f"pit_dev@n*2^{k:g}" for k in nf], rows)

    # count histograms, observed against one draw of the predicted NB
    rows = []
    ho, hs = z["hist_obs"], z["hist_sim"]
    for vi, nm in enumerate(names):
        for g, idx in sets.items():
            if not (g == "ALL_BINS" or g.startswith("class:")):
                continue
            for k in range(S_MU):
                o, e = ho[idx, vi, k].sum(0), hs[idx, vi, k].sum(0)
                if o.sum() <= 0:
                    continue
                rows.append([nm, g, sn[k], "observed", o.sum()] + list(o / o.sum()))
                rows.append([nm, g, sn[k], "calibrated", e.sum()] + list(e / e.sum()))
    write_tsv(tdir / "count_histograms.tsv", ["store", "group", "stratum", "kind", "N"]
              + [f"P({h})" for h in range(HIST - 1)] + [f"P({HIST - 1}+)"], rows)

    # the forbidden post-hoc fit, read as evidence: the fitted ratio distribution per stratum
    fits = json.loads(Path(meta["fits"]).read_text())
    rows, seen = [], set()
    for assay, fr in sorted(fits["mixture"].items()):
        src = fr.get("source", assay)
        if src in seen:
            continue
        seen.add(src)
        grid = np.asarray(fr["grid"], np.float64)
        Gm = np.asarray(fr["G"], np.float64)
        e = fr["edges"]
        for k in range(Gm.shape[0]):
            w = Gm[k] / Gm[k].sum()
            er = float(w @ grid)
            sd = float(np.sqrt(max(w @ (grid * grid) - er * er, 0.0)))
            rows.append([src, fr.get("n_libraries"), k, float(e[k]) if np.isfinite(e[k]) else None,
                         float(e[k + 1]) if np.isfinite(e[k + 1]) else None, er, sd,
                         sd / er if er > 0 else float("nan"), float(w[grid == 0].sum()),
                         float(w[grid < 0.5].sum()), float(w[grid > 2.0].sum())])
    write_tsv(tdir / "posthoc_fit_ratio.tsv",
              ["fit", "n_libraries", "stratum", "edge_lo", "edge_hi", "mean_ratio", "sd_ratio",
               "cv_ratio", "mass_at_0", "mass_below_0.5", "mass_above_2"], rows)

    rows = [[r["measurement_id"], r["assay"], r["assay_class"], r["cell"], r["in_eic"],
             r["depth_reads"] or r["depth_fragments"], r["run_type"], r["read_length"], r["dedup"]]
            for r in meta["base_rows"]]
    write_tsv(tdir / "base_view_depths.tsv", ["measurement_id", "assay", "assay_class", "cell",
                                              "role", "depth", "run_type", "read_length", "dedup"],
              rows)
    chk = [[m["target"], nm, m["per_store"][nm].get("ens_max_rel_mu"),
            m["per_store"][nm].get("ens_max_rel_n"), m["n_bins"], m["n_ok"],
            (m["half_totals"] or [None, None])[0], (m["half_totals"] or [None, None])[1]]
           for m in meta["targets"] for nm in names if nm.startswith("ens")]
    write_tsv(tdir / "ensemble_check.tsv", ["target", "store", "max_rel_diff_mu_vs_recomputed",
                                            "max_rel_diff_n_vs_recomputed", "n_bins", "n_finite",
                                            "half_a_total", "half_b_total"], chk)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--evalset", required=True)
    r.add_argument("--fits", required=True)
    r.add_argument("--store", action="append", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--workers", type=int, default=8)
    r.add_argument("--limit", type=int, default=0)
    t = sub.add_parser("tables")
    t.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_tables(a)


if __name__ == "__main__":
    sys.exit(main())
