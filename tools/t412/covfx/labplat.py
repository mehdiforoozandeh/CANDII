"""Lab and platform transform (t412 covariate transforms, chunk C6).

Mechanism (sources in cruxvault/results/t412_covfx/labplat/REPORT.md): library preparation
(PCR amplification) and the sequencer give each lab and platform its own GC-content curve, a
smooth multiplicative bias of the fragment rate as a function of the fragment's GC fraction
(Benjamini & Speed 2012; Aird et al. 2011; Teng & Irizarry 2017). Lab protocols also differ in
enrichment strength (signal-to-noise).

Transform, on the expected rate (STAGE "rate"), from setup `f` to setup `t`:

    S(i)   = max(b(i) + k (x(i) - b(i)), 0.02 m),     k = snr_t / snr_f   (only if use_snr = 1)
    out(i) = S(i) * exp(c1 z(i) + c2 z(i)^2),          z = gc225(i) - 0.42
    c1 = (lab_t.gc_lin + plat_t.gc_lin) - (lab_f.gc_lin + plat_f.gc_lin),  c2 = lab_t.gc_quad - lab_f.gc_quad

`b` is the control Average scaled to the mean `m` of x. A row with no lab (the Average) has
zero effects. A lab or platform with no fitted value takes the wildcard key (`lab.*.<p>`,
which `random_params` fills), else 0. Pure numpy.
"""
import math

import numpy as np

NAME = "labplat"
COVARIATES = ("lab", "platform")
STAGE = "rate"
GC0 = 0.42
FLOOR = 0.02
MIN_N = 5            # fit experiments a lab or platform needs for a fixed effect
N_GCBIN = 20         # GC quantile bins of the per-experiment curve fit
LOGK_GRID = np.linspace(-1.0, 1.0, 21)
GRID_STRIDE = 5      # every 5th valid bin in the log_snr grid search
PARAM_RANGES = {
    "lab.*.gc_lin": (-6.0, 6.0),
    "lab.*.gc_quad": (-20.0, 5.0),
    "lab.*.log_snr": (-1.0, 1.0),
    "platform.*.gc_lin": (-3.0, 3.0),
}

# Fitted on Solar, Slurm job 513137 (validate_labplat.py): 214 training histone experiments, chr1.
# GC terms are relative to the assay Average (a mixture of labs), not absolute curves.
_FITTED: dict = {
    "use_snr": 0.0,
    "lab.Bradley Bernstein, Broad.gc_lin": -1.663,
    "lab.Bradley Bernstein, Broad.gc_lin_se": 0.3167,
    "lab.Bradley Bernstein, Broad.gc_quad": 0.0997,
    "lab.Bradley Bernstein, Broad.gc_quad_se": 1.2539,
    "lab.Bradley Bernstein, Broad.n": 62.0,
    "lab.John Stamatoyannopoulos, UW.gc_lin": 2.0632,
    "lab.John Stamatoyannopoulos, UW.gc_lin_se": 0.6549,
    "lab.John Stamatoyannopoulos, UW.gc_quad": -2.4232,
    "lab.John Stamatoyannopoulos, UW.gc_quad_se": 2.9333,
    "lab.John Stamatoyannopoulos, UW.n": 17.0,
    "lab.Bing Ren, UCSD.gc_lin": 3.0857,
    "lab.Bing Ren, UCSD.gc_lin_se": 0.5125,
    "lab.Bing Ren, UCSD.gc_quad": -11.8443,
    "lab.Bing Ren, UCSD.gc_quad_se": 2.3635,
    "lab.Bing Ren, UCSD.n": 112.0,
    "lab.Joseph Costello, UCSF.gc_lin": -1.291,
    "lab.Joseph Costello, UCSF.gc_lin_se": 0.3572,
    "lab.Joseph Costello, UCSF.gc_quad": -0.9198,
    "lab.Joseph Costello, UCSF.gc_quad_se": 1.7541,
    "lab.Joseph Costello, UCSF.n": 23.0,
    "platform.OBI:0000703.gc_lin": -2.6223,
    "platform.OBI:0000703.gc_lin_se": 0.7393,
    "platform.OBI:0000703.n": 36.0,
    "platform.OBI:0002000.gc_lin": 1.1673,
    "platform.OBI:0002000.gc_lin_se": 0.7652,
    "platform.OBI:0002000.n": 28.0,
    "platform.NTR:0004974.gc_lin": 1.0149,
    "platform.NTR:0004974.gc_lin_se": 0.597,
    "platform.NTR:0004974.n": 13.0,
    "platform.OBI:0002002.gc_lin": -1.3653,
    "platform.OBI:0002002.gc_lin_se": 0.4803,
    "platform.OBI:0002002.n": 27.0,
    "platform.OBI:0002001.gc_lin": 0.9084,
    "platform.OBI:0002001.gc_lin_se": 0.5214,
    "platform.OBI:0002001.n": 94.0,
}


def default_params() -> dict:
    return dict(_FITTED)


def random_params(rng) -> dict:
    p = {k: float(rng.uniform(lo, hi)) for k, (lo, hi) in PARAM_RANGES.items()}
    p["use_snr"] = 1.0
    return p


def _get(params, kind, label, p):
    for key in (f"{kind}.{label}.{p}", f"{kind}.*.{p}"):
        if key in params:
            return float(params[key])
    return 0.0


def _effects(cov, params):
    lab, plat = (cov.get("lab") or ""), (cov.get("platform") or "")
    c1 = (_get(params, "lab", lab, "gc_lin") if lab else 0.0) + \
         (_get(params, "platform", plat, "gc_lin") if plat else 0.0)
    c2 = _get(params, "lab", lab, "gc_quad") if lab else 0.0
    lk = _get(params, "lab", lab, "log_snr") if lab else 0.0
    return c1, c2, lk


def _enrich(x, bg, valid, logk):
    """S = max(b + k (x - b), FLOOR m), b = bg scaled to the mean m of x over valid bins."""
    if logk == 0.0 or bg is None:
        return x
    m = float(x[valid].mean()) if valid.any() else float(x.mean())
    b = np.asarray(bg, np.float64) * m
    return np.maximum(b + math.exp(logk) * (x - b), FLOOR * m)


def _gcmult(gc, c1, c2):
    z = np.nan_to_num(np.asarray(gc, np.float64), nan=GC0) - GC0
    return np.exp(np.clip(c1 * z + c2 * z * z, -8.0, 8.0))


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    params = default_params() if params is None else params
    if ((cov_from.get("lab") or "") == (cov_to.get("lab") or "")
            and (cov_from.get("platform") or "") == (cov_to.get("platform") or "")):
        return x
    f1, f2, fk = _effects(cov_from, params)
    t1, t2, tk = _effects(cov_to, params)
    c1, c2, lk = t1 - f1, t2 - f2, (tk - fk) * float(params.get("use_snr", 0.0))
    valid = np.asarray(ctx["valid"], bool)
    y = _enrich(np.asarray(x, np.float64), ctx.get("bg"), valid, lk)
    y = y * _gcmult(ctx["gc"], c1, c2)
    if rng is None:
        return y.astype(np.float32)
    return rng.poisson(np.maximum(y, 0.0)).astype(np.int64)


# ----------------------------------------------------------------------------- fit

def _cpm(v):
    s = v.sum()
    return v * (1e6 / s) if s > 0 else np.zeros_like(v)


def experiment_fit(xs, os_, ctxs, use_snr=True):
    """(gc_lin, gc_quad, log_snr) of one experiment: the track `os_` against the reference `xs`
    (lists over chromosomes). log_snr minimizes the RMSE over 12 signal strata (by the
    reference) of the mean log CPM ratio; the GC terms are a weighted quadratic least-squares
    fit of the log ratio of GC-bin mean CPM, after the enrichment step."""
    valid = np.concatenate([np.asarray(c["valid"], bool) for c in ctxs])
    gc = np.concatenate([np.asarray(c["gc"], np.float64) for c in ctxs])[valid]
    x = np.concatenate([np.asarray(a, np.float64) for a in xs])
    o = np.concatenate([np.asarray(a, np.float64) for a in os_])
    bgs = [c.get("bg") for c in ctxs]
    bg = None if any(b is None for b in bgs) else np.concatenate(bgs).astype(np.float64)
    oc = _cpm(o[valid])
    gc = np.nan_to_num(gc, nan=GC0)
    cuts = np.quantile(gc, np.arange(1, N_GCBIN) / N_GCBIN)
    gcls = np.searchsorted(cuts, gc, side="right")
    cnt = np.bincount(gcls, minlength=N_GCBIN).astype(float)
    zb = np.bincount(gcls, weights=gc, minlength=N_GCBIN) / np.maximum(cnt, 1) - GC0
    mo = np.bincount(gcls, weights=oc, minlength=N_GCBIN) / np.maximum(cnt, 1)

    def gc_fit(xc, gcls=gcls, cnt=cnt, mo=mo):
        mp = np.bincount(gcls, weights=xc, minlength=N_GCBIN) / np.maximum(cnt, 1)
        ok = (cnt > 0) & (mp > 0) & (mo > 0)
        if ok.sum() < 3:
            return 0.0, 0.0
        y = np.log(mo[ok] / mp[ok])
        A = np.stack([np.ones(ok.sum()), zb[ok], zb[ok] ** 2], 1)
        w = np.sqrt(cnt[ok])
        coef = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
        return float(coef[1]), float(coef[2])

    logk = 0.0
    if use_snr and bg is not None:
        sub = np.arange(0, int(valid.sum()), GRID_STRIDE)   # bin subsample for the grid
        xv, bv, gs, os_c = x[valid][sub], bg[valid][sub], gc[sub], _cpm(o[valid][sub])
        g_s = gcls[sub]
        cnt_s = np.bincount(g_s, minlength=N_GCBIN).astype(float)
        mo_s = np.bincount(g_s, weights=os_c, minlength=N_GCBIN) / np.maximum(cnt_s, 1)
        xc0 = _cpm(xv)
        order = np.argsort(xc0, kind="stable")
        q = np.empty(order.size)
        q[order] = np.arange(order.size) / max(order.size, 1)
        scls = np.minimum((q * 10).astype(np.int64), 9)
        scls[q >= 0.99] = 10
        scls[q >= 0.999] = 11
        scnt = np.bincount(scls, minlength=12).astype(float)
        best = None
        for lk in LOGK_GRID:
            s = _enrich(xv, bv, np.ones(xv.size, bool), float(lk))
            c1, c2 = gc_fit(_cpm(s), g_s, cnt_s, mo_s)
            pc = _cpm(s * _gcmult(gs, c1, c2))
            lr = np.log((pc + 0.1) / (os_c + 0.1))
            mean = np.bincount(scls, weights=lr, minlength=12) / np.maximum(scnt, 1)
            r = float(np.sqrt(np.mean(mean[scnt > 0] ** 2)))
            if best is None or r < best[0]:
                best = (r, float(lk))
        logk = best[1]
    s = _enrich(x, bg, valid, logk)[valid] if logk else x[valid]
    c1, c2 = gc_fit(_cpm(s))
    return c1, c2, logk


def _robust(vals):
    v = np.asarray(vals, float)
    se = 1.2533 * float(v.std(ddof=1)) / math.sqrt(v.size) if v.size > 1 else float("nan")
    return float(np.median(v)), se


def aggregate(per_exp, use_snr=True, min_n=MIN_N, n_iter=10) -> dict:
    """Lab and platform fixed effects from per-experiment fits.

    per_exp: list of dicts with lab, platform, gc_lin, gc_quad, log_snr. Lab effects for every
    lab with >= min_n experiments (gc_lin, gc_quad, log_snr); platform gc_lin for every platform
    label with >= min_n experiments, by backfitting gc_lin = lab + platform with medians, the
    platform effects centred to an experiment-weighted mean 0."""
    labs, plats = {}, {}
    for i, e in enumerate(per_exp):
        labs.setdefault(e["lab"], []).append(i)
        plats.setdefault(e["platform"], []).append(i)
    labs = {k: v for k, v in labs.items() if k and len(v) >= min_n}
    plats = {k: v for k, v in plats.items() if k and len(v) >= min_n}
    c1 = np.array([e["gc_lin"] for e in per_exp], float)
    lab_eff = {k: 0.0 for k in labs}
    plat_eff = {k: 0.0 for k in plats}

    def lab_of(i):
        return lab_eff.get(per_exp[i]["lab"], 0.0)

    def plat_of(i):
        return plat_eff.get(per_exp[i]["platform"], 0.0)

    for _ in range(n_iter):
        for k, idx in labs.items():
            lab_eff[k] = float(np.median([c1[i] - plat_of(i) for i in idx]))
        for k, idx in plats.items():
            plat_eff[k] = float(np.median([c1[i] - lab_of(i) for i in idx]))
        if plats:
            w = np.array([len(plats[k]) for k in plats], float)
            mu = float(np.dot(w, [plat_eff[k] for k in plats]) / w.sum())
            for k in plats:
                plat_eff[k] -= mu
    out = {"use_snr": 1.0 if use_snr else 0.0}
    for k, idx in labs.items():
        out[f"lab.{k}.gc_lin"] = lab_eff[k]
        out[f"lab.{k}.gc_lin_se"] = _robust([c1[i] - plat_of(i) for i in idx])[1]
        for p in ("gc_quad", "log_snr"):
            if p == "log_snr" and not use_snr:
                continue
            v, se = _robust([per_exp[i][p] for i in idx])
            out[f"lab.{k}.{p}"], out[f"lab.{k}.{p}_se"] = v, se
        out[f"lab.{k}.n"] = float(len(idx))
    for k, idx in plats.items():
        out[f"platform.{k}.gc_lin"] = plat_eff[k]
        out[f"platform.{k}.gc_lin_se"] = _robust([c1[i] - lab_of(i) for i in idx])[1]
        out[f"platform.{k}.n"] = float(len(idx))
    return out


def fit_per_experiment(pairs, load, ctx_of, chroms, use_snr=True) -> list:
    """One experiment_fit per experiment of `pairs` (pairs of one experiment are averaged)."""
    by = {}
    for p in pairs:
        by.setdefault(p[1]["experiment"], []).append(p)
    out = []
    for e in sorted(by):
        fits = []
        for row_from, row_to in by[e]:
            ctxs = [ctx_of(row_to, c) for c in chroms]
            xs = [load(row_from, c) for c in chroms]
            os_ = [load(row_to, c) for c in chroms]
            fits.append(experiment_fit(xs, os_, ctxs, use_snr=use_snr))
        f = np.mean(np.array(fits), 0)
        r = by[e][0][1]
        out.append({"experiment": e, "lab": r.get("lab", ""), "platform": r.get("platform", ""),
                    "assay": r.get("assay", ""), "gc_lin": float(f[0]),
                    "gc_quad": float(f[1]), "log_snr": float(f[2])})
    return out


def fit(pairs, load, ctx_of, chroms, use_snr=None) -> dict:
    use_snr = bool(_FITTED.get("use_snr", 0.0)) if use_snr is None else bool(use_snr)
    return aggregate(fit_per_experiment(pairs, load, ctx_of, chroms, use_snr), use_snr)


def to_priors(params) -> dict:
    """synthgen keys of view_effects: lab.<lab>.{gc_lin,gc_quad,snr} and platform.<id>.gc_lin,
    each with `_se` (snr and snr_se on the log scale, as view_effects reads them). nb_size_mult
    is not fitted here, so it stays a per-view nuisance draw."""
    out = {}
    for k, v in params.items():
        if "*" in k or not (k.startswith("lab.") or k.startswith("platform.")):
            continue
        head, p = k.rsplit(".", 1)
        if p in ("gc_lin", "gc_lin_se", "gc_quad", "gc_quad_se"):
            out[k] = float(v)
        elif p == "log_snr" and float(params.get("use_snr", 0.0)):
            out[f"{head}.snr"] = float(math.exp(float(v)))
        elif p == "log_snr_se" and float(params.get("use_snr", 0.0)):
            out[f"{head}.snr_se"] = float(v)
    return out
