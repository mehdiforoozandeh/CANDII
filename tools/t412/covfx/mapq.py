"""MAPQ filter threshold transform (`mapq_threshold`), plus the label-only covariates `pipeline`
and `pipeline_version` (t412 covfx chunk C3; report: cruxvault/results/t412_covfx/mapq/REPORT.md).

Mechanism. The ENCODE filters drop reads with MAPQ below a threshold (ChIP and ATAC 30, DNase
10). A multi-mapping read (several equally good hits) gets MAPQ 0 and is placed at one of its
hits at random (BWA aln, Bowtie2); a read with one best hit and close second hits gets a low but
non-zero MAPQ and sits at its true locus. Removing the filter (threshold 0) therefore adds, per
map stratum s (`ctx["mapcls"]`), two kinds of reads:

    x0(i) = b_s * x(i) + c_s * xbar          (expected value, threshold q -> 0)

- `b_s >= 1`: reads at their true locus with a low MAPQ; proportional to the local coverage.
- `c_s >= 0`: randomly placed multi-mappers, spread over the copies of a repeat; proportional to
  the track's mean coverage `xbar` (mean of x over valid bins of the chromosome), not to the
  local coverage.

Parameters are per assay class (class `all` is the pooled fallback):
- `<cls>.b.<s>`, `<cls>.c.<s>`: the least-squares fit of E[x0 | x]. The drawn path (`rng` given)
  and `to_priors` use them as they are.
- `<cls>.k.<s>`: a scale of the added reads used only by the expected-value path (`rng=None`):
  `b -> 1 + k (b - 1)`, `c -> k c`. It cancels the bias of log(expected value) against the log
  of a noisy count, which the pinned metric sees; a drawn count has that noise already, so the
  drawn path must not use k.
- `<cls>.r.<s>`: the mean of x / xbar in stratum s at fit time; used only by `to_priors` to
  convert (b, c) to the generator's kept fraction `map.base_log.<cls>.<s>`.
Any threshold above 0 is treated as the class's pipeline filter: the data hold only 0 vs the
pipeline value. `pipeline` and `pipeline_version` are labels: no pair isolates them, and the
transform leaves the track unchanged for them.
"""
import numpy as np

NAME = "mapq"
COVARIATES = ("mapq_threshold", "pipeline", "pipeline_version")
STAGE = {"mapq_threshold": "units", "pipeline": "label", "pipeline_version": "label"}

N_MAP = 9
CLASSES = ("narrow_histone", "broad_histone", "control", "accessibility_dnase",
           "accessibility_atac", "all")
B_MAX = (1.2, 1.3, 1.6, 3.0, 5.0, 9.0, 12.0, 15.0, 16.0)      # about 2x the largest train fit
C_MAX = (0.05, 0.1, 0.75, 1.5, 2.0, 2.5, 3.0, 4.0, 14.0)      # (b_s - 1 and c_s), any class

PARAM_RANGES: dict = {}
for _c in CLASSES:
    for _s in range(N_MAP):
        PARAM_RANGES[f"{_c}.b.{_s}"] = (1.0, B_MAX[_s])
        PARAM_RANGES[f"{_c}.c.{_s}"] = (0.0, C_MAX[_s])
        PARAM_RANGES[f"{_c}.r.{_s}"] = (0.0, 2.0)
        PARAM_RANGES[f"{_c}.k.{_s}"] = (0.0625, 2.25)     # product of 2 passes of CAL_GRID

# Fitted on the 60 in_eic = train experiments that `common.score` selects (seed 0, stratified by
# class), chr1, outside the fold. b, c: least squares (Solar job 513097); k: calibration
# (Solar job 513105; b, c there were the k-scaled values). Rechecked by job in REPORT.md.
_FITTED: dict = {
    "accessibility_atac.b.0": 1.033411,
    "accessibility_atac.b.1": 1.081272,
    "accessibility_atac.b.2": 1.207243,
    "accessibility_atac.b.3": 1.532244,
    "accessibility_atac.b.4": 2.604006,
    "accessibility_atac.b.5": 4.882699,
    "accessibility_atac.b.6": 5.947482,
    "accessibility_atac.b.7": 6.85301,
    "accessibility_atac.b.8": 8.029282,
    "accessibility_atac.c.0": 0.0,
    "accessibility_atac.c.1": 0.01939,
    "accessibility_atac.c.2": 0.288875,
    "accessibility_atac.c.3": 0.660225,
    "accessibility_atac.c.4": 0.742698,
    "accessibility_atac.c.5": 0.919048,
    "accessibility_atac.c.6": 1.244506,
    "accessibility_atac.c.7": 1.891465,
    "accessibility_atac.c.8": 5.269763,
    "accessibility_atac.k.0": 0.7425,
    "accessibility_atac.k.1": 0.9775,
    "accessibility_atac.k.2": 0.8075,
    "accessibility_atac.k.3": 0.8075,
    "accessibility_atac.k.4": 0.8075,
    "accessibility_atac.k.5": 0.8,
    "accessibility_atac.k.6": 0.76,
    "accessibility_atac.k.7": 0.7125,
    "accessibility_atac.k.8": 0.5225,
    "accessibility_atac.r.0": 1.358839,
    "accessibility_atac.r.1": 0.712807,
    "accessibility_atac.r.2": 0.787362,
    "accessibility_atac.r.3": 0.491393,
    "accessibility_atac.r.4": 0.21102,
    "accessibility_atac.r.5": 0.050668,
    "accessibility_atac.r.6": 0.022489,
    "accessibility_atac.r.7": 0.012581,
    "accessibility_atac.r.8": 0.011033,
    "accessibility_dnase.b.0": 1.000446,
    "accessibility_dnase.b.1": 1.02493,
    "accessibility_dnase.b.2": 1.210451,
    "accessibility_dnase.b.3": 1.930892,
    "accessibility_dnase.b.4": 3.330166,
    "accessibility_dnase.b.5": 5.689613,
    "accessibility_dnase.b.6": 6.567517,
    "accessibility_dnase.b.7": 6.268843,
    "accessibility_dnase.b.8": 4.192166,
    "accessibility_dnase.c.0": 0.001684,
    "accessibility_dnase.c.1": 0.022107,
    "accessibility_dnase.c.2": 0.29894,
    "accessibility_dnase.c.3": 0.638307,
    "accessibility_dnase.c.4": 0.710212,
    "accessibility_dnase.c.5": 0.83615,
    "accessibility_dnase.c.6": 1.067676,
    "accessibility_dnase.c.7": 1.582178,
    "accessibility_dnase.c.8": 6.680155,
    "accessibility_dnase.k.0": 0.375,
    "accessibility_dnase.k.1": 0.585,
    "accessibility_dnase.k.2": 0.855,
    "accessibility_dnase.k.3": 0.855,
    "accessibility_dnase.k.4": 0.85,
    "accessibility_dnase.k.5": 0.8,
    "accessibility_dnase.k.6": 0.76,
    "accessibility_dnase.k.7": 0.7125,
    "accessibility_dnase.k.8": 0.55,
    "accessibility_dnase.r.0": 1.43316,
    "accessibility_dnase.r.1": 0.75571,
    "accessibility_dnase.r.2": 0.59559,
    "accessibility_dnase.r.3": 0.249849,
    "accessibility_dnase.r.4": 0.104151,
    "accessibility_dnase.r.5": 0.021629,
    "accessibility_dnase.r.6": 0.007082,
    "accessibility_dnase.r.7": 0.003919,
    "accessibility_dnase.r.8": 0.003668,
    "all.b.0": 1.033411,
    "all.b.1": 1.081272,
    "all.b.2": 1.207243,
    "all.b.3": 1.532244,
    "all.b.4": 2.604006,
    "all.b.5": 4.882699,
    "all.b.6": 5.947482,
    "all.b.7": 6.85301,
    "all.b.8": 8.029282,
    "all.c.0": 0.0,
    "all.c.1": 0.01939,
    "all.c.2": 0.288875,
    "all.c.3": 0.660225,
    "all.c.4": 0.742698,
    "all.c.5": 0.919048,
    "all.c.6": 1.244506,
    "all.c.7": 1.891465,
    "all.c.8": 5.269763,
    "all.k.0": 0.7425,
    "all.k.1": 0.9775,
    "all.k.2": 0.8075,
    "all.k.3": 0.8075,
    "all.k.4": 0.8075,
    "all.k.5": 0.8,
    "all.k.6": 0.76,
    "all.k.7": 0.7125,
    "all.k.8": 0.5225,
    "all.r.0": 1.358839,
    "all.r.1": 0.712807,
    "all.r.2": 0.787362,
    "all.r.3": 0.491393,
    "all.r.4": 0.21102,
    "all.r.5": 0.050668,
    "all.r.6": 0.022489,
    "all.r.7": 0.012581,
    "all.r.8": 0.011033,
    "broad_histone.b.0": 1.032184,
    "broad_histone.b.1": 1.089752,
    "broad_histone.b.2": 1.169782,
    "broad_histone.b.3": 1.310644,
    "broad_histone.b.4": 1.777705,
    "broad_histone.b.5": 3.14071,
    "broad_histone.b.6": 4.073773,
    "broad_histone.b.7": 5.689526,
    "broad_histone.b.8": 7.644199,
    "broad_histone.c.0": 0.014276,
    "broad_histone.c.1": 0.020061,
    "broad_histone.c.2": 0.250372,
    "broad_histone.c.3": 0.674305,
    "broad_histone.c.4": 0.935522,
    "broad_histone.c.5": 1.160127,
    "broad_histone.c.6": 1.471556,
    "broad_histone.c.7": 2.102027,
    "broad_histone.c.8": 4.087626,
    "broad_histone.k.0": 0.55,
    "broad_histone.k.1": 0.84,
    "broad_histone.k.2": 0.8075,
    "broad_histone.k.3": 0.8075,
    "broad_histone.k.4": 0.8,
    "broad_histone.k.5": 0.76,
    "broad_histone.k.6": 0.75,
    "broad_histone.k.7": 0.7,
    "broad_histone.k.8": 0.55,
    "broad_histone.r.0": 1.251004,
    "broad_histone.r.1": 0.802898,
    "broad_histone.r.2": 0.935105,
    "broad_histone.r.3": 0.635248,
    "broad_histone.r.4": 0.267064,
    "broad_histone.r.5": 0.057034,
    "broad_histone.r.6": 0.025418,
    "broad_histone.r.7": 0.013391,
    "broad_histone.r.8": 0.008349,
    "control.b.0": 1.00827,
    "control.b.1": 1.023546,
    "control.b.2": 1.0,
    "control.b.3": 1.0,
    "control.b.4": 1.0,
    "control.b.5": 1.0,
    "control.b.6": 1.0,
    "control.b.7": 1.066692,
    "control.b.8": 1.0,
    "control.c.0": 0.01612,
    "control.c.1": 0.047998,
    "control.c.2": 0.36284,
    "control.c.3": 0.686931,
    "control.c.4": 0.950521,
    "control.c.5": 1.159051,
    "control.c.6": 1.346958,
    "control.c.7": 1.61113,
    "control.c.8": 2.359372,
    "control.k.0": 0.5625,
    "control.k.1": 0.84,
    "control.k.2": 0.765,
    "control.k.3": 0.8075,
    "control.k.4": 0.8075,
    "control.k.5": 0.85,
    "control.k.6": 0.85,
    "control.k.7": 0.85,
    "control.k.8": 0.8,
    "control.r.0": 1.250703,
    "control.r.1": 0.882008,
    "control.r.2": 0.840521,
    "control.r.3": 0.560747,
    "control.r.4": 0.274291,
    "control.r.5": 0.075479,
    "control.r.6": 0.032226,
    "control.r.7": 0.014402,
    "control.r.8": 0.007617,
    "narrow_histone.b.0": 1.036698,
    "narrow_histone.b.1": 1.088002,
    "narrow_histone.b.2": 1.245678,
    "narrow_histone.b.3": 1.775599,
    "narrow_histone.b.4": 3.242694,
    "narrow_histone.b.5": 5.845739,
    "narrow_histone.b.6": 7.028233,
    "narrow_histone.b.7": 7.459328,
    "narrow_histone.b.8": 8.145568,
    "narrow_histone.c.0": 0.0,
    "narrow_histone.c.1": 0.023141,
    "narrow_histone.c.2": 0.336849,
    "narrow_histone.c.3": 0.711757,
    "narrow_histone.c.4": 0.716646,
    "narrow_histone.c.5": 0.815143,
    "narrow_histone.c.6": 1.153236,
    "narrow_histone.c.7": 1.918574,
    "narrow_histone.c.8": 6.731027,
    "narrow_histone.k.0": 0.36,
    "narrow_histone.k.1": 0.84,
    "narrow_histone.k.2": 0.765,
    "narrow_histone.k.3": 0.8075,
    "narrow_histone.k.4": 0.8,
    "narrow_histone.k.5": 0.75,
    "narrow_histone.k.6": 0.75,
    "narrow_histone.k.7": 0.7,
    "narrow_histone.k.8": 0.5,
    "narrow_histone.r.0": 1.44908,
    "narrow_histone.r.1": 0.59846,
    "narrow_histone.r.2": 0.705614,
    "narrow_histone.r.3": 0.413897,
    "narrow_histone.r.4": 0.171338,
    "narrow_histone.r.5": 0.043022,
    "narrow_histone.r.6": 0.019775,
    "narrow_histone.r.7": 0.012709,
    "narrow_histone.r.8": 0.014775,
}


def default_params() -> dict:
    p = {k: (0.0 if ".c." in k else 1.0) for k in PARAM_RANGES}
    p.update(_FITTED)
    return p


def random_params(rng) -> dict:
    """Uniform draws of b, c and r inside PARAM_RANGES. k stays 1: it is a bias correction of
    the expected-value path, not part of the mechanism (as in the scored run, Solar 513125)."""
    return {k: (1.0 if ".k." in k else float(rng.uniform(lo, hi)))
            for k, (lo, hi) in PARAM_RANGES.items()}


def _thr(cov) -> float:
    try:
        return float(str(cov.get("mapq_threshold", "")).strip())
    except ValueError:
        return float("nan")


def _cls(cov, params) -> str:
    c = cov.get("assay_class", "")
    return c if f"{c}.b.0" in params else "all"


def _coef(params, cls, expected=False) -> tuple:
    """(b, c) per stratum: least squares; with `expected`, scaled by k (expected-value path)."""
    b = np.array([params[f"{cls}.b.{s}"] for s in range(N_MAP)], np.float64)
    c = np.array([params[f"{cls}.c.{s}"] for s in range(N_MAP)], np.float64)
    if expected:
        k = np.array([params.get(f"{cls}.k.{s}", 1.0) for s in range(N_MAP)], np.float64)
        b, c = 1.0 + k * (b - 1.0), k * c
    return b, c


def apply(x, cov_from, cov_to, ctx, rng=None, params=None):
    """Coverage at `cov_to`'s MAPQ threshold from coverage `x` at `cov_from`'s. Only the
    filtered (> 0) vs unfiltered (0) contrast changes the track; pipeline labels do not."""
    params = default_params() if params is None else params
    q0, q1 = _thr(cov_from), _thr(cov_to)
    if not (np.isfinite(q0) and np.isfinite(q1)) or (q0 == 0) == (q1 == 0):
        return x
    valid = ctx["valid"]
    if not valid.any():
        return x
    xf = np.asarray(x, np.float64)
    xbar = float(xf[valid].mean())
    b, c = _coef(params, _cls(cov_from, params), expected=rng is None)
    s = np.clip(ctx["mapcls"].astype(np.int64), 0, N_MAP - 1)
    to_unfiltered = q1 == 0
    if to_unfiltered:                           # filtered -> unfiltered: add reads
        mean = b[s] * xf + c[s] * xbar
    else:                                       # unfiltered -> filtered: remove reads
        mean = np.maximum(xf - c[s] * xbar, 0.0) / b[s]
    mean = np.where(valid, mean, xf)
    if rng is None:
        return mean.astype(np.float32)
    xi = np.maximum(np.rint(xf).astype(np.int64), 0)
    if to_unfiltered:
        add = rng.poisson(np.maximum(mean - xf, 0.0))
        return xi + np.where(valid, add, 0)
    keep = np.where(xf > 0, np.clip(mean / np.maximum(xf, 1e-12), 0.0, 1.0), 0.0)
    return np.where(valid, rng.binomial(xi, keep), xi)


def _solve(st) -> tuple:
    """Least squares y = b u + c with b >= 1, c >= 0, from sums (n, Su, Sy, Suu, Suy)."""
    n, su, sy, suu, suy = (float(v) for v in st)
    if n <= 0:
        return 1.0, 0.0
    vu = suu - su * su / n
    if vu > 0:
        b = (suy - su * sy / n) / vu
        c = (sy - b * su) / n
    else:
        b, c = 1.0, (sy - su) / n
    if c < 0:
        c = 0.0
        b = suy / suu if suu > 0 else 1.0
    if b < 1:
        b = 1.0
        c = max((sy - su) / n, 0.0)
    return float(b), float(c)


def _oriented(pairs) -> list:
    """(filtered row, unfiltered row) for each pair with one threshold 0 and one above 0."""
    out = []
    for row_a, row_b in pairs:
        qa, qb = _thr(row_a), _thr(row_b)
        if qa == 0 and qb > 0:
            out.append((row_b, row_a))
        elif qa > 0 and qb == 0:
            out.append((row_a, row_b))
    return out


def _tracks(pairs, load, ctx_of, chroms):
    """Yield (class, x, o, stratum) over valid bins, per pair and chromosome, with xbar > 0."""
    for row_a, row_b in pairs:
        cls = row_a.get("assay_class", "")
        for chrom in chroms:
            ctx = ctx_of(row_b, chrom)
            v = ctx["valid"]
            x = np.asarray(load(row_a, chrom), np.float64)[v]
            o = np.asarray(load(row_b, chrom), np.float64)[v]
            if x.size and x.mean() > 0 and o.sum() > 0:
                yield cls, x, o, ctx["mapcls"][v].astype(np.int64)


CAL_GRID = np.linspace(0.25, 1.5, 26)          # multipliers of the added reads tried per pass
CAL_PASSES = 2


def fit(pairs, load, ctx_of, chroms) -> dict:
    """Two steps, per class and map stratum, pooled over the given pairs and chromosomes.
    (1) Least squares of o / xbar on x / xbar (o: the unfiltered view, x: the filtered parent),
    clipped to b >= 1, c >= 0; stored as b, c (drawn path, priors). (2) Calibration of the
    expected-value path only: a scale k_s of the added reads (stored as k), chosen from
    `CAL_GRID` so that the mean per-bin
    log((pred_cpm + 0.1) / (obs_cpm + 0.1)) of the stratum is closest to 0 (the CPM total is held
    at the previous pass's value; `CAL_PASSES` passes). Step 2 removes the bias that the log of a
    noisy count has against its mean; under a draw that bias is real, so k is not used there."""
    pairs = _oriented(pairs)
    keys = lambda cls: {cls, "all"} & set(CLASSES)
    stats = {c: np.zeros((N_MAP, 5)) for c in CLASSES}
    for cls, x, o, s in _tracks(pairs, load, ctx_of, chroms):
        xbar = x.mean()
        u, y = x / xbar, o / xbar
        add = np.stack([np.bincount(s, w, N_MAP)[:N_MAP]
                        for w in (np.ones_like(u), u, y, u * u, u * y)], 1)
        for k in keys(cls):
            stats[k] += add
    p = default_params()
    fitted = [k for k in CLASSES if stats[k][:, 0].sum() > 0]
    for k in fitted:
        for s in range(N_MAP):
            b, c = _solve(stats[k][s])
            n = stats[k][s][0]
            p[f"{k}.b.{s}"], p[f"{k}.c.{s}"] = b, c
            p[f"{k}.r.{s}"] = float(stats[k][s][1] / n) if n > 0 else 1.0
    kk = {k: np.ones(N_MAP) for k in fitted}
    for _ in range(CAL_PASSES):
        acc = {k: np.zeros((N_MAP, CAL_GRID.size)) for k in fitted}
        cnt = {k: np.zeros(N_MAP) for k in fitted}
        for cls, x, o, s in _tracks(pairs, load, ctx_of, chroms):
            xbar = x.mean()
            ocl = np.log(o * (1e6 / o.sum()) + 0.1)
            n_s = np.bincount(s, minlength=N_MAP)[:N_MAP]
            for k in keys(cls):
                b, c = _coef(p, k)
                added = kk[k][s] * ((b[s] - 1.0) * x + c[s] * xbar)
                tot = (x + added).sum()
                for j, g in enumerate(CAL_GRID):
                    lr = np.log((x + g * added) * (1e6 / tot) + 0.1) - ocl
                    acc[k][:, j] += np.bincount(s, lr, N_MAP)[:N_MAP]
                cnt[k] += n_s
        for k in fitted:
            for s in range(N_MAP):
                if cnt[k][s] == 0:
                    continue
                kk[k][s] *= float(CAL_GRID[int(np.argmin(np.abs(acc[k][s] / cnt[k][s])))])
    for k in fitted:
        for s in range(N_MAP):
            p[f"{k}.k.{s}"] = float(kk[k][s])
    for k in CLASSES:                           # classes without pairs take the pooled values
        if k not in fitted and "all" in fitted:
            for s in range(N_MAP):
                for f in "bcrk":
                    p[f"{k}.{f}.{s}"] = p[f"all.{f}.{s}"]
    return p


def to_priors(params) -> dict:
    """`map.base_log.<cls>.<s>`: log kept fraction at the pipeline threshold relative to stratum
    0 (0 there, as `priors_map.py` sets it), i.e. -log(b_s + c_s / r_s) + log(b_0 + c_0 / r_0);
    and the split of the MAPQ-0 excess into a local part `map.q0_local.<cls>.<s>` (b_s - 1)
    and a uniform part `map.q0_uniform.<cls>.<s>` (c_s, in units of the track mean)."""
    out = {}
    for k in CLASSES:
        if k == "all":
            continue
        lk = []
        for s in range(N_MAP):
            b, c = float(params[f"{k}.b.{s}"]), float(params[f"{k}.c.{s}"])
            r = max(float(params[f"{k}.r.{s}"]), 1e-6)
            lk.append(-float(np.log(b + c / r)))
            out[f"map.q0_local.{k}.{s}"] = b - 1.0
            out[f"map.q0_uniform.{k}.{s}"] = c
        for s in range(N_MAP):
            out[f"map.base_log.{k}.{s}"] = lk[s] - lk[0] if s else 0.0
    return out
