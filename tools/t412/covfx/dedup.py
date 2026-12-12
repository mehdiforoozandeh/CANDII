"""PCR-duplicate removal (`dedup_on`) as a transform of a coverage track (t412 covfx, chunk C2).

Mechanism (cruxvault/results/t412_covfx/dedup/REPORT.md): Picard MarkDuplicates and samtools
markdup keep one read per 5' position and strand (single-end) or per pair of fragment ends
(paired-end). A bin then holds at most `P` distinct read positions per strand, so strong peaks
saturate; PCR copies add reads in proportion to the local rate (times `(rate)^signal_exp`).

Model (the inverse in expectation of `synthgen.ViewSim` nodedup arm + `_dedup`), per bin:
  n = x / (2 e)                      reads per strand and bin (e = extension in bins; the
                                     coverage of one bin sums the 5' ends of e bins per strand)
  u = n / (1 + r w)                  distinct molecules; w = (x / xbar)^signal_exp, scaled so
                                     the x-weighted mean of w is 1
  k = Pe (1 - exp(-u / Pe))          distinct positions kept; Pe = P (single-end) or
                                     P * pe_mult (paired-end)
  y = 2 e k                          deduplicated coverage
`r` is solved so sum(y) = g sum(x) over valid bins, with g = depth_reads(dedup on) /
depth_reads(dedup off) when both rows carry it, else 1 - dup.<class>.rate.
"""
import math

import numpy as np

NAME = "dedup"
COVARIATES = ("dedup_on",)
STAGE = "units"
CLASSES = ("accessibility_dnase", "accessibility_atac", "broad_histone", "narrow_histone",
           "control")
RES = 25
DEFAULT_EXT = 150.0

PARAM_RANGES = {"P": (1.0, 100.0), "pe_mult": (1.0, 1000.0)}
for _c in CLASSES:
    PARAM_RANGES[f"rate.{_c}"] = (0.0, 0.6)
    PARAM_RANGES[f"exp.{_c}"] = (0.0, 2.0)

# fitted by `fit` on 60 in_eic = train nodedup pairs, chr1 (Solar job 513104; REPORT.md).
# pe_mult rests on the paired-end train pairs only (no held-out paired-end pair).
_FITTED = {"P": 40.0, "pe_mult": 4.0,
           "rate.accessibility_dnase": 0.1604, "exp.accessibility_dnase": 1.0,
           "rate.accessibility_atac": 0.1308, "exp.accessibility_atac": 0.0,
           "rate.broad_histone": 0.0407, "exp.broad_histone": 0.25,
           "rate.narrow_histone": 0.1236, "exp.narrow_histone": 0.25,
           "rate.control": 0.0303, "exp.control": 1.0}


def default_params() -> dict:
    return dict(_FITTED)


def random_params(rng) -> dict:
    return {k: float(rng.uniform(lo, hi)) for k, (lo, hi) in PARAM_RANGES.items()}


def to_priors(params) -> dict:
    """synthgen priors. `rate.<class>` here is the duplicate share d = 1 - g of the nodedup
    reads; synthgen's `dup.<class>.rate` is r in nodedup = u + Poisson(r u w), so d / (1 - d)
    is emitted (r = (1 - g) / g)."""
    p = {"dedup.positions_per_bin": float(params["P"]),
         "dedup.pe_position_mult": float(params["pe_mult"])}
    for c in CLASSES:
        d = min(max(float(params[f"rate.{c}"]), 0.0), 0.99)
        p[f"dup.{c}.rate"] = d / (1.0 - d)
        p[f"dup.{c}.signal_exp"] = float(params[f"exp.{c}"])
    return p


# ----------------------------------------------------------------------------- helpers

def is_on(cov) -> bool:
    """dedup_on of a row: the `dedup_on` or `dedup` column ("1"/"0"); default on."""
    v = str(cov.get("dedup_on", cov.get("dedup", "1"))).strip().lower()
    return v not in ("0", "false", "off", "no")


def _paired(cov) -> bool:
    return str(cov.get("run_type", "")).startswith("paired")


def _ext_bins(cov) -> float:
    try:
        e = float(cov.get("ext_extsize", float("nan")))
    except (TypeError, ValueError):
        e = float("nan")
    if not math.isfinite(e) or e <= 0:
        e = DEFAULT_EXT
    return max(e / RES, 1.0)


def _reads(cov) -> float:
    try:
        return float(cov.get("depth_reads", "") or "nan")
    except (TypeError, ValueError):
        return float("nan")


def kept_target(cov_off, cov_on, params) -> float:
    """g: the global kept fraction of reads, dedup on over dedup off."""
    a, b = _reads(cov_off), _reads(cov_on)
    if math.isfinite(a) and math.isfinite(b) and a > 0 and 0 < b <= a:
        return b / a
    cls = cov_off.get("assay_class") or cov_on.get("assay_class") or ""
    return 1.0 - float(params.get(f"rate.{cls}", params.get("rate.narrow_histone", 0.1)))


def _weights(u, cnt, expo) -> np.ndarray:
    """w = (u / mean)^expo, scaled so the u-weighted mean of w is 1 (synthgen ViewSim.dup_w)."""
    if expo <= 0:
        return np.ones_like(u)
    m = float((u * cnt).sum() / max(cnt.sum(), 1e-12))
    w = np.power(np.maximum(u / max(m, 1e-12), 1e-6), expo)
    norm = float((w * u * cnt).sum() / max((u * cnt).sum(), 1e-12))
    return w / max(norm, 1e-12)


def _sat(x, w, r, e, Pe) -> np.ndarray:
    u = x / (2.0 * e) / (1.0 + r * w)
    return 2.0 * e * Pe * -np.expm1(-u / Pe)


def solve_r(u, cnt, w, e, Pe, g) -> float:
    """r >= 0 with sum(cnt * y) = g * sum(cnt * u); 0 when the cap alone keeps less than g."""
    tot = float((u * cnt).sum())
    if tot <= 0:
        return 0.0

    def f(r):
        return float((_sat(u, w, r, e, Pe) * cnt).sum()) / tot - g
    if f(0.0) <= 0:
        return 0.0
    lo, hi = 0.0, 1.0
    while f(hi) > 0 and hi < 1e6:
        hi *= 4.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def curve(u, cnt, e, Pe, expo, g) -> np.ndarray:
    """Deduplicated expected coverage of the coverage values `u` (with multiplicities `cnt`)."""
    w = _weights(u, cnt, expo)
    r = solve_r(u, cnt, w, e, Pe, g)
    return _sat(u, w, r, e, Pe)


def _setup(cov_off, cov_on, params):
    cls = cov_off.get("assay_class") or cov_on.get("assay_class") or ""
    e = _ext_bins(cov_off)
    Pe = float(params["P"]) * (float(params["pe_mult"]) if _paired(cov_off) else 1.0)
    expo = float(params.get(f"exp.{cls}", 0.0))
    return e, Pe, expo, kept_target(cov_off, cov_on, params)


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    params = default_params() if params is None else params
    on_from, on_to = is_on(cov_from), is_on(cov_to)
    if on_from == on_to:
        return x
    x = np.asarray(x)
    valid = ctx.get("valid") if ctx else None
    if valid is None or valid.shape[0] != x.shape[0]:
        valid = np.ones(x.shape[0], bool)
    xf = np.maximum(x.astype(np.float64), 0.0)
    if not on_from:                                       # off -> on: remove duplicates
        e, Pe, expo, g = _setup(cov_from, cov_to, params)
        u, inv = np.unique(xf, return_inverse=True)
        cnt = np.bincount(inv[valid], minlength=u.shape[0]).astype(np.float64)
        y = curve(u, cnt, e, Pe, expo, g)[inv]
        if rng is None:
            return y.astype(np.float32)
        n = np.rint(xf).astype(np.int64)
        p = np.clip(np.where(xf > 0, y / np.maximum(xf, 1e-12), 0.0), 0.0, 1.0)
        return rng.binomial(n, p)
    # on -> off: add duplicates (approximate inverse of the saturation and of the thinning)
    e, Pe, expo, g = _setup(cov_to, cov_from, params)
    cap = 2.0 * e * Pe
    yf = np.minimum(xf, cap * (1.0 - 1e-3))
    u = -Pe * np.log1p(-yf / cap) * 2.0 * e                # coverage of distinct molecules
    tot_u = float(u[valid].sum())
    target = float(xf[valid].sum()) / max(g, 1e-6)
    uu, inv = np.unique(u, return_inverse=True)
    cnt = np.bincount(inv[valid], minlength=uu.shape[0]).astype(np.float64)
    w = _weights(uu, cnt, expo)[inv]
    r = max(target / max(tot_u, 1e-12) - 1.0, 0.0)         # w has u-weighted mean 1
    out = u * (1.0 + r * w)
    if rng is None:
        return out.astype(np.float32)
    base = np.rint(xf).astype(np.int64)
    return base + rng.poisson(np.maximum(out - xf, 0.0))


# ----------------------------------------------------------------------------- fit

N_SIGNAL = 12


def _signal_strata(c) -> np.ndarray:
    """common._signal_strata, repeated here so the module stays importable without h5py."""
    n = c.shape[0]
    order = np.argsort(c, kind="stable")
    q = np.empty(n, np.float64)
    q[order] = np.arange(n) / max(n, 1)
    cls = np.minimum((q * 10).astype(np.int64), 9)
    cls[q >= 0.99] = 10
    cls[q >= 0.999] = 11
    return cls


def lr_signal_fast(u, cnt_ks, y, b_s, n_s) -> float:
    """common.m_lr_signal from per-value multiplicities: cnt_ks[k, s] bins with value u_k in
    signal stratum s; b_s = mean log(obs_cpm + 0.1) per stratum; y = transform of u."""
    tot = float((cnt_ks.sum(1) * y).sum())
    if tot <= 0:
        return float("nan")
    ly = np.log(y * (1e6 / tot) + 0.1)
    a = (cnt_ks * ly[:, None]).sum(0) / np.maximum(n_s, 1)
    ok = n_s > 0
    return float(np.sqrt(np.mean((a - b_s)[ok] ** 2)))


def prep(x, o):
    """Per-value summary of one pair (valid bins only) for `lr_signal_fast`."""
    x = np.asarray(x, np.float64)
    o = np.asarray(o, np.float64)
    if x.sum() <= 0 or o.sum() <= 0:
        return None
    s = _signal_strata(x)                       # ranks of CPM = ranks of x
    oc = o * (1e6 / o.sum())
    n_s = np.bincount(s, minlength=N_SIGNAL).astype(np.float64)
    b_s = np.bincount(s, weights=np.log(oc + 0.1), minlength=N_SIGNAL) / np.maximum(n_s, 1)
    u, inv = np.unique(x, return_inverse=True)
    cnt_ks = np.zeros((u.shape[0], N_SIGNAL))
    np.add.at(cnt_ks, (inv, s), 1.0)
    return u, cnt_ks, b_s, n_s


P_GRID = (2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 25.0, 40.0, 64.0, 100.0, 1e4)
EXP_GRID = (0.0, 0.25, 0.5, 1.0)
PE_GRID = (1.0, 4.0, 16.0, 100.0, 1000.0)


def fit(pairs, load, ctx_of, chroms) -> dict:
    """Parameters from `pairs` (row_from = dedup off, row_to = dedup on) only:
    rate.<class> = median duplicate share (1 - g) of the class (depth_reads); P (shared) and
    exp.<class> by grid search (two coordinate sweeps) minimizing the mean m_lr_signal of the
    single-end pairs on `chroms`; pe_mult the same over paired-end pairs. A class or run type
    with no pair keeps its default."""
    prm = default_params()
    rates: dict = {}
    for a, b in pairs:
        ra, rb = _reads(a), _reads(b)
        if math.isfinite(ra) and math.isfinite(rb) and 0 < rb <= ra:
            rates.setdefault(a.get("assay_class", ""), []).append(1.0 - rb / ra)
    for c, v in rates.items():
        if c in CLASSES:
            prm[f"rate.{c}"] = float(np.median(v))
    data = []
    for a, b in pairs:
        if is_on(a) or not is_on(b):
            continue
        for ch in chroms:
            v = ctx_of(b, ch)["valid"]
            d = prep(np.asarray(load(a, ch))[v], np.asarray(load(b, ch))[v])
            if d is not None:
                e, _, _, g = _setup(a, b, prm)
                data.append((a.get("assay_class", ""), _paired(a), e, g, d))
    se = [t for t in data if not t[1]]
    pe = [t for t in data if t[1]]

    def loss(items, Pe_of, expo_of):
        vals = [lr_signal_fast(d[0], d[1], curve(d[0], d[1].sum(1), e, Pe_of(c), expo_of(c), g),
                               d[2], d[3]) for c, _, e, g, d in items]
        return float(np.nanmean(vals)) if vals else float("nan")

    if se:
        cls_se = sorted({t[0] for t in se})
        ex = {c: 0.0 for c in cls_se}
        best_P = prm["P"]
        for _ in range(2):
            sc = {P: loss(se, lambda c, P=P: P, lambda c: ex[c]) for P in P_GRID}
            best_P = min(sc, key=lambda k: (sc[k], k))
            for c in cls_se:
                items = [t for t in se if t[0] == c]
                sq = {q: loss(items, lambda c_: best_P, lambda c_, q=q: q) for q in EXP_GRID}
                ex[c] = min(sq, key=lambda k: (sq[k], k))
        prm["P"] = float(best_P)
        for c in cls_se:
            if c in CLASSES:
                prm[f"exp.{c}"] = float(ex[c])
    if pe:
        sc = {m: loss(pe, lambda c, m=m: prm["P"] * m, lambda c: prm.get(f"exp.{c}", 0.0))
              for m in PE_GRID}
        prm["pe_mult"] = float(min(sc, key=lambda k: (sc[k], k)))
    return prm
