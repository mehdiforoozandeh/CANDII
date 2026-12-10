"""Read-length transform (covariate `read_length`) of the t412 average-transform generator.

Mechanism (cruxvault/results/t412_covfx/readlen/REPORT.md): a read of length L aligns uniquely
only where its L-mer is unique in the genome. The uniquely mappable fraction of a bin grows
with L, fastest in repeat-rich bins, and the ENCODE MAPQ filter drops the reads that do not
align uniquely. Under paired-end alignment the mate rescues most of them, so L matters little.

Formula, per map stratum s (ctx["mapcls"], 0 = the most mappable half) and run type r of the
target row (paired-ended or not):

    log(rate_to / rate_from) = beta_r[s] * (h(L_to) - h(L_from)),   h = H_FORMS[H_FORM]

The beta are absolute log multipliers per unit of h (stratum 0 included), fitted as the
least-squares slope through the origin of the per-stratum log ratio of count sums (view over
parent) on the fit pairs.
"""
import math

import numpy as np

NAME = "readlen"
COVARIATES = ("read_length",)
STAGE = "rate"

N_MAP = 9
L_REF = 36.0
H_FORMS = {
    "inv": lambda L: 1.0 / L,
    "log": lambda L: math.log(L),
    "exp20": lambda L: math.exp(-(L - L_REF) / 20.0),
    "exp40": lambda L: math.exp(-(L - L_REF) / 40.0),
}
H_FORM = "inv"            # frozen before held-out scoring; chosen on the fit pairs (REPORT.md)
ESTIMATOR = "sum"         # per-stratum log ratio of count sums
RUN_TYPES = ("se", "pe")

# Plausible range of each beta for h = 1/L: a 76 -> 36 bp single-end crop spans
# h difference 1/36 - 1/76 = 0.0146; the measured tail loss is up to about -1.0 (COVSTUDY.md A),
# i.e. beta about -70. The range allows twice that, and a gain of the same size.
BETA_RANGE = (-150.0, 50.0)
PARAM_RANGES = {f"{r}_beta.{s}": BETA_RANGE for r in RUN_TYPES for s in range(N_MAP)}

# Fitted on all 31 in_eic = train crop pairs (20 experiments; chr1; Solar job 513099,
# validate_readlen.py --defaults). SD: bootstrap over experiments. See REPORT.md.
_DEFAULT = {
    "se_beta.0": -0.327, "se_beta.1": -2.503, "se_beta.2": -16.575, "se_beta.3": -38.133, "se_beta.4": -54.294,
    "se_beta.5": -68.193, "se_beta.6": -64.679, "se_beta.7": -54.793, "se_beta.8": -48.692,
    "se_beta_sd.0": 0.061, "se_beta_sd.1": 0.108, "se_beta_sd.2": 0.65, "se_beta_sd.3": 1.525, "se_beta_sd.4": 1.725,
    "se_beta_sd.5": 2.9, "se_beta_sd.6": 3.537, "se_beta_sd.7": 4.827, "se_beta_sd.8": 5.338,
    "pe_beta.0": -0.196, "pe_beta.1": 0.542, "pe_beta.2": 0.484, "pe_beta.3": -0.717, "pe_beta.4": 0.718,
    "pe_beta.5": 2.196, "pe_beta.6": 1.328, "pe_beta.7": 0.887, "pe_beta.8": 1.703,
    "pe_beta_sd.0": 0.168, "pe_beta_sd.1": 0.163, "pe_beta_sd.2": 0.162, "pe_beta_sd.3": 0.188, "pe_beta_sd.4": 0.276,
    "pe_beta_sd.5": 0.115, "pe_beta_sd.6": 0.158, "pe_beta_sd.7": 0.131, "pe_beta_sd.8": 0.208,
}


def default_params() -> dict:
    return dict(_DEFAULT)


def run_type(row) -> str:
    """"pe" for a paired-ended row, else "se" (single-ended, mixed or blank)."""
    return "pe" if str(row.get("run_type", "")).strip() == "paired-ended" else "se"


def read_len(row):
    """Read length of a row as a float, or None when blank or not a number."""
    try:
        v = float(row.get("read_length", ""))
    except (TypeError, ValueError):
        return None
    return v if v > 0 and math.isfinite(v) else None


def log_mult(params, rt, l_from, l_to, form=None) -> np.ndarray:
    """Per-stratum log multiplier [N_MAP] for moving read length l_from -> l_to at run type rt."""
    h = H_FORMS[form or H_FORM]
    b = np.array([params[f"{rt}_beta.{s}"] for s in range(N_MAP)], np.float64)
    return b * (h(l_to) - h(l_from))


def _stratum_logratio(xf, xt, valid, mapcls, estimator) -> np.ndarray:
    """Per-stratum log ratio of view (xt) over parent (xf), on valid bins."""
    cls = mapcls[valid].astype(np.int64)
    f = np.asarray(xf, np.float64)[valid]
    t = np.asarray(xt, np.float64)[valid]
    if estimator == "sum":
        sf = np.bincount(cls, weights=f, minlength=N_MAP)[:N_MAP]
        st = np.bincount(cls, weights=t, minlength=N_MAP)[:N_MAP]
        return np.log((st + 1.0) / (sf + 1.0))
    if estimator == "binlr":                     # mean per-bin log CPM ratio + total offset
        tf, tt = f.sum(), t.sum()
        lr = np.log((t * 1e6 / tt + 0.1) / (f * 1e6 / tf + 0.1))
        cnt = np.bincount(cls, minlength=N_MAP)[:N_MAP]
        m = np.bincount(cls, weights=lr, minlength=N_MAP)[:N_MAP] / np.maximum(cnt, 1)
        return m + math.log((tt + 1.0) / (tf + 1.0))
    raise ValueError(f"estimator={estimator!r}")


def pair_logratios(pairs, load, ctx_of, chroms, estimator=None) -> list:
    """[(experiment, rt, l_from, l_to, y[N_MAP])], y over `chroms` concatenated.
    Pairs with a blank read length are skipped."""
    est = estimator or ESTIMATOR
    out = []
    for rf, rt_row in pairs:
        lf, lt = read_len(rf), read_len(rt_row)
        if lf is None or lt is None:
            continue
        xs, ts, vs, cs = [], [], [], []
        for c in chroms:
            ctx = ctx_of(rt_row, c)
            xs.append(load(rf, c)); ts.append(load(rt_row, c))
            vs.append(ctx["valid"]); cs.append(ctx["mapcls"])
        y = _stratum_logratio(np.concatenate(xs), np.concatenate(ts), np.concatenate(vs),
                              np.concatenate(cs), est)
        out.append((rt_row["experiment"], run_type(rt_row), lf, lt, y))
    return out


def fit_from_logratios(recs, form=None, n_boot=200, seed=0) -> dict:
    """Least-squares slope through the origin, per run type and stratum, of y on
    dh = h(L_to) - h(L_from). SD: bootstrap over experiments. A run type with no pair keeps
    default_params()."""
    h = H_FORMS[form or H_FORM]
    p = default_params()
    rng = np.random.default_rng(seed)
    for rt in RUN_TYPES:
        sel = [r for r in recs if r[1] == rt]
        if not sel:
            continue
        dh = np.array([h(r[3]) - h(r[2]) for r in sel])
        Y = np.array([r[4] for r in sel])                    # [n, N_MAP]
        den = float((dh * dh).sum())
        if den <= 0:
            continue
        beta = (dh[:, None] * Y).sum(0) / den
        exps = sorted({r[0] for r in sel})
        idx_of = {e: [i for i, r in enumerate(sel) if r[0] == e] for e in exps}
        boots = []
        for _ in range(n_boot):
            pick = rng.integers(0, len(exps), len(exps))
            ii = [i for k in pick for i in idx_of[exps[k]]]
            d = float((dh[ii] ** 2).sum())
            if d > 0:
                boots.append((dh[ii, None] * Y[ii]).sum(0) / d)
        sd = np.std(boots, 0) if len(boots) > 1 else np.zeros(N_MAP)
        for s in range(N_MAP):
            p[f"{rt}_beta.{s}"] = float(beta[s])
            p[f"{rt}_beta_sd.{s}"] = float(sd[s])
    return p


def fit(pairs, load, ctx_of, chroms) -> dict:
    return fit_from_logratios(pair_logratios(pairs, load, ctx_of, chroms))


def random_params(rng) -> dict:
    p = default_params()
    for k, (lo, hi) in PARAM_RANGES.items():
        p[k] = float(rng.uniform(lo, hi))
    return p


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    """Coverage at cov_to's read length. Run type from cov_to (a crop keeps the parent's run
    type; a run-type change is the runtype transform's job). A blank read length, or equal
    lengths, returns x. The integer draw (`rng` given) treats x as counts (counts.h5 scale:
    thinning of rounded counts); for Average-scale x (mean 1) use `rng=None` and draw after
    scaling to depth."""
    lf, lt = read_len(cov_from), read_len(cov_to)
    if lf is None or lt is None or lf == lt:
        return x
    p = default_params() if params is None else params
    g = log_mult(p, run_type(cov_to), lf, lt)
    m = np.exp(g)[np.asarray(ctx["mapcls"], np.int64)]
    xf = np.asarray(x, np.float64)
    if rng is None:
        return (xf * m).astype(np.float32)
    n = np.rint(np.maximum(xf, 0)).astype(np.int64)
    keep = rng.binomial(n, np.minimum(m, 1.0))               # read loss: thinning
    extra = rng.poisson(xf * np.maximum(m - 1.0, 0.0))        # read gain: added reads
    return (keep + extra).astype(np.int64)


def to_priors(params) -> dict:
    """synthgen priors keys map.{se,pe}_beta[_sd].<s> (h = 1/L in synthgen.map_logmult)."""
    out = {}
    for rt in RUN_TYPES:
        for s in range(N_MAP):
            out[f"map.{rt}_beta.{s}"] = float(params[f"{rt}_beta.{s}"])
            out[f"map.{rt}_beta_sd.{s}"] = float(params[f"{rt}_beta_sd.{s}"])
    return out
