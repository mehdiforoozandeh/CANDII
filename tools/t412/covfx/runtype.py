"""Run type (single-end vs paired-end) and the pileup extension (fragment length) of a track.

Mechanism (sources in cruxvault/results/t412_covfx/runtype/REPORT.md):
- Counts are the MACS2 pileup of tagAlign lines: each line's 5' end is moved by `shift` and
  extended by `extsize` 5'->3'. ChIP: shift 0, extsize = the cross-correlation fragment length
  (`ext_extsize`, = `frag_len`). DNase-seq / ATAC-seq: shift -75, extsize 150.
- Paired-end tagAlign holds both mates as lines; the `se` view re-aligns read 1 alone. So in
  expectation the single-end coverage has the paired-end shape at about half the lines, with
  two departures per map stratum: (1) no mate rescue, so low-mappability bins lose reads
  (strongest for short reads); (2) the single-end filter keeps reads whose mate did not map.
  Both are a per-stratum log multiplier `sepe.<family>.<s>` (stratum 0 = 0) plus a global log
  count ratio `sepe.<family>.log_lines`.
- ChIP extension e -> e': coverage ~ fragment density convolved with a box of width e, so the
  change is a box-variance step of alpha (e'^2 - e^2) / 12: a Gaussian blur when e' > e, a
  first-order (Van Cittert) sharpening with gain g when e' < e; counts scale by e' / e.
- ChIP single-end <-> paired-end (same e): two lines per fragment instead of one (x2); no map
  term (not testable outside the fold).
"""
import math

import numpy as np
from scipy.ndimage import gaussian_filter1d

NAME = "runtype"
COVARIATES = ("run_type", "frag_len", "ext_extsize")
STAGE = "kernel"

RES = 25
N_MAP = 9
PSEUDO = 0.1
FAMS = ("dnase", "atac")
ACC_EXT = 150.0                  # DNase-seq / ATAC-seq: shift -75, extsize 150
_FAM_OF = {"accessibility_dnase": "dnase", "accessibility_atac": "atac",
           "narrow_histone": "chip", "broad_histone": "chip", "control": "chip"}
_FAM_OF_ASSAY = {"DNase-seq": "dnase", "ATAC-seq": "atac"}
#: fit grids of the extension step
GRID_SCALE = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0)
GRID_GAIN = (0.0, 0.25, 0.5, 0.75, 1.0)
#: diagnostics of the last fit (grid means of the extension step); not parameters
LAST_FIT: dict = {}

# Fitted by validate_runtype.py, Solar job 513116 (code 68aba551): sepe.* on the 7 in_eic =
# train accessibility se pairs (chr1); ext.kernel_scale / sharpen_gain on the 54 train ChIP
# replicate pairs with |frag_len difference| >= 30 bp (chr1); ext.* / xcor.* measured on the
# in_eic = train pooled base ChIP rows (258) and train replicate pairs (123, same antibody).
# xcor.err_pe_bp = xcor.err_se_bp (no paired-end pair; the pipeline runs xcor on read 1 only).
# frag.sd_bp is not measured (version-4 value).
_DEFAULTS = {
    "ext.between_lab_logsd": 0.2021,
    "ext.broad_histone.median_bp": 178.0,
    "ext.control.median_bp": 176.5,
    "ext.kernel_scale": 2.0,
    "ext.lab_tail_frac": 0.0,
    "ext.narrow_histone.median_bp": 145.0,
    "ext.sharpen_gain": 0.0,
    "ext.tail_hi_bp": 435.0,
    "ext.tail_lo_bp": 300.0,
    "ext.track_tail_frac": 0.0078,
    "ext.within_lab_logsd": 0.1724,
    "frag.sd_bp": 50.0,
    "sepe.atac.1": -0.0012,
    "sepe.atac.2": -0.1423,
    "sepe.atac.3": -0.3867,
    "sepe.atac.4": -0.2434,
    "sepe.atac.5": -0.0724,
    "sepe.atac.6": -0.0522,
    "sepe.atac.7": -0.0507,
    "sepe.atac.8": -0.0699,
    "sepe.atac.log_lines": -0.7677,
    "sepe.dnase.1": -0.0001,
    "sepe.dnase.2": -0.1168,
    "sepe.dnase.3": -0.2559,
    "sepe.dnase.4": -0.1674,
    "sepe.dnase.5": -0.0326,
    "sepe.dnase.6": -0.009,
    "sepe.dnase.7": -0.0016,
    "sepe.dnase.8": -0.0315,
    "sepe.dnase.log_lines": -0.7002,
    "sepe_sd.atac.1": 0.0045,
    "sepe_sd.atac.2": 0.0119,
    "sepe_sd.atac.3": 0.0349,
    "sepe_sd.atac.4": 0.0438,
    "sepe_sd.atac.5": 0.0374,
    "sepe_sd.atac.6": 0.0305,
    "sepe_sd.atac.7": 0.0308,
    "sepe_sd.atac.8": 0.0418,
    "sepe_sd.dnase.1": 0.0098,
    "sepe_sd.dnase.2": 0.0489,
    "sepe_sd.dnase.3": 0.0758,
    "sepe_sd.dnase.4": 0.0699,
    "sepe_sd.dnase.5": 0.0885,
    "sepe_sd.dnase.6": 0.0917,
    "sepe_sd.dnase.7": 0.0904,
    "sepe_sd.dnase.8": 0.0799,
    "xcor.err_pe_bp": 15.7253,
    "xcor.err_se_bp": 15.7253,
}

# per-stratum terms: +-0.4, about the largest fitted |sepe| (0.39), so the random arm draws
# profiles of the fitted size (retry 1: the earlier (-2, 0.5) made the random arm a strawman)
PARAM_RANGES = {f"sepe.{f}.{s}": (-0.4, 0.4) for f in FAMS for s in range(1, N_MAP)}
PARAM_RANGES.update({f"sepe.{f}.log_lines": (-1.5, 0.0) for f in FAMS})
PARAM_RANGES.update({"ext.kernel_scale": (0.0, 2.0), "ext.sharpen_gain": (0.0, 1.0)})


def default_params() -> dict:
    return dict(_DEFAULTS)


def random_params(rng) -> dict:
    """Defaults with every PARAM_RANGES key drawn uniformly in its range."""
    p = default_params()
    for k in sorted(PARAM_RANGES):
        lo, hi = PARAM_RANGES[k]
        p[k] = float(rng.uniform(lo, hi))
    return p


# ----------------------------------------------------------------------------- covariates

def family(row) -> str:
    """"dnase" | "atac" | "chip" from assay_class (or the assay name)."""
    f = _FAM_OF.get(row.get("assay_class", ""))
    return f if f else _FAM_OF_ASSAY.get(row.get("assay", ""), "chip")


def is_paired(row) -> bool:
    """Paired-end unless the run type is single-ended ("mixed" counts as paired-end)."""
    return str(row.get("run_type", "")).strip() != "single-ended"


def _f(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def extension(row, params=None) -> float:
    """Pileup extension in bp: ext_extsize, else frag_len, else 150 (DNase/ATAC) or the class
    median of the measured priors."""
    if family(row) != "chip":
        return ACC_EXT
    for k in ("ext_extsize", "frag_len"):
        v = _f(row.get(k))
        if math.isfinite(v) and v > 0:
            return v
    p = default_params() if params is None else params
    return float(p.get(f"ext.{row.get('assay_class', '')}.median_bp", 170.0))


# ----------------------------------------------------------------------------- transform

def _sepe_log(p, fam, mapcls) -> np.ndarray:
    d = np.zeros(N_MAP, np.float64)
    for s in range(1, N_MAP):
        d[s] = p[f"sepe.{fam}.{s}"]
    return p[f"sepe.{fam}.log_lines"] + d[np.asarray(mapcls, np.int64)]


def ext_step(y, e_from, e_to, scale, gain) -> np.ndarray:
    """Coverage at extension e_to from coverage at e_from (bp): counts x e_to / e_from, then a
    Gaussian blur of variance scale (e_to^2 - e_from^2) / 12 bp^2 when e_to > e_from, or a
    sharpening y + gain (y - blur(y)) with the opposite variance, floored at 0."""
    y = np.asarray(y, np.float64) * (e_to / e_from)
    var = scale * (e_to ** 2 - e_from ** 2) / 12.0 / RES ** 2       # bins^2
    if abs(var) < 1e-9:
        return y
    b = gaussian_filter1d(y, math.sqrt(abs(var)), mode="constant", truncate=4.0)
    if var > 0:
        return b
    return np.maximum(y + gain * (y - b), 0.0)


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    p = default_params() if params is None else {**default_params(), **params}
    fam = family(cov_to)
    pf, pt = is_paired(cov_from), is_paired(cov_to)
    ef, et = extension(cov_from, p), extension(cov_to, p)
    rt_change = pf != pt
    ext_change = fam == "chip" and abs(et - ef) >= 1.0
    if not rt_change and not ext_change:
        return x
    y = np.asarray(x, np.float64)
    if rt_change:
        if fam in FAMS:
            sign = 1.0 if pf else -1.0                  # PE -> SE: +; SE -> PE: inverse
            y = y * np.exp(sign * _sepe_log(p, fam, ctx["mapcls"]))
        else:                                           # ChIP: 2 lines per PE fragment
            y = y * (2.0 if pt else 0.5)
    if ext_change:
        y = ext_step(y, ef, et, p["ext.kernel_scale"], p["ext.sharpen_gain"])
    if rng is None:
        return y.astype(np.float32)
    # draw: units (lines) per bin ~ Poisson(coverage / w), re-covered by a w-bin box, where
    # w = the line's extension in bins; the box keeps the pileup's bin-to-bin correlation
    w = max(1, int(round((et if fam == "chip" else ACC_EXT) / RES)))
    u = rng.poisson(np.maximum(y, 0.0) / w)
    n = u.shape[0]
    c = np.concatenate([[0], np.cumsum(u)])
    i = np.arange(n)
    lo = -(w // 2)
    a = np.clip(i - (lo + w - 1), 0, n)
    b = np.clip(i - lo + 1, 0, n)
    return (c[b] - c[a]).astype(np.int64)


# ----------------------------------------------------------------------------- fit

def _cpm(x, valid):
    v = np.asarray(x, np.float64)[valid]
    s = v.sum()
    return v * (1e6 / s) if s > 0 else np.zeros_like(v)


def _strata_means(pred, obs, valid, cls) -> np.ndarray:
    lr = np.log((_cpm(pred, valid) + PSEUDO) / (_cpm(obs, valid) + PSEUDO))
    c = cls[valid].astype(np.int64)
    cnt = np.bincount(c, minlength=N_MAP)[:N_MAP]
    sm = np.bincount(c, weights=lr, minlength=N_MAP)[:N_MAP]
    return np.where(cnt > 0, sm / np.maximum(cnt, 1), 0.0)


def fit_sepe_pair(xs, os_, ctxs, n_iter=5) -> tuple:
    """Per-stratum log multiplier d (d[0] = 0) that zeroes the per-stratum mean log CPM ratio of
    x exp(d) against obs (fixed point, chromosomes together), and the log count ratio."""
    d = np.zeros(N_MAP)
    x = np.concatenate(xs).astype(np.float64)
    o = np.concatenate(os_).astype(np.float64)
    v = np.concatenate([c["valid"] for c in ctxs])
    cls = np.concatenate([c["mapcls"] for c in ctxs]).astype(np.int64)
    for _ in range(n_iter):
        d = d - _strata_means(x * np.exp(d[cls]), o, v, cls)
        d = d - d[0]
    lines = math.log(max(o[v].sum(), 1.0) / max(x[v].sum(), 1.0))
    return d, lines


def _r25(pred, obs, valid) -> float:
    a = np.log1p(_cpm(pred, valid))
    b = np.log1p(_cpm(obs, valid))
    a = a - a.mean()
    b = b - b.mean()
    den = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum()) / den if den > 0 else float("nan")


def fit(pairs, load, ctx_of, chroms) -> dict:
    """Parameters from the given pairs only. Pairs whose run type differs (accessibility) fit
    the sepe terms of their family (mean over pairs; SD / sqrt(n) to sepe_sd). ChIP pairs of one
    run type whose extensions differ fit ext.kernel_scale (pairs oriented to the longer
    extension) and then ext.sharpen_gain (oriented to the shorter one), both orientations of
    each pair, by grid search on the mean 1 - Pearson(log1p CPM). A part with no pair keeps
    the defaults."""
    p = default_params()
    by_fam: dict = {f: [] for f in FAMS}
    ext_pairs = []
    for a, b in pairs:
        fam = family(b)
        if is_paired(a) != is_paired(b):
            if fam in FAMS:
                by_fam[fam].append((a, b) if is_paired(a) else (b, a))
        elif fam == "chip" and abs(extension(a, p) - extension(b, p)) >= 1.0:
            ext_pairs.append((a, b))
    for fam, ps in by_fam.items():
        if not ps:
            continue
        ds, ls = [], []
        for a, b in ps:                                  # a = paired-end, b = single-end
            d, lines = fit_sepe_pair([load(a, c) for c in chroms], [load(b, c) for c in chroms],
                                     [ctx_of(b, c) for c in chroms])
            ds.append(d)
            ls.append(lines)
        D = np.array(ds)
        for s in range(1, N_MAP):
            p[f"sepe.{fam}.{s}"] = float(D[:, s].mean())
            p[f"sepe_sd.{fam}.{s}"] = (float(D[:, s].std(ddof=1) / math.sqrt(len(ds)))
                                       if len(ds) > 1 else 0.0)
        p[f"sepe.{fam}.log_lines"] = float(np.mean(ls))
    if ext_pairs:
        up = {s: [] for s in GRID_SCALE}
        down = {s: {g: [] for g in GRID_GAIN} for s in GRID_SCALE}
        for a, b in ext_pairs:
            ea, eb = extension(a, p), extension(b, p)
            for c in chroms:
                ya, yb = load(a, c), load(b, c)
                v = ctx_of(b, c)["valid"]
                for (x, ex), (o, eo) in (((ya, ea), (yb, eb)), ((yb, eb), (ya, ea))):
                    if eo > ex:
                        for s in GRID_SCALE:
                            up[s].append(1 - _r25(ext_step(x, ex, eo, s, 0.0), o, v))
                    else:
                        y0 = np.asarray(x, np.float64) * (eo / ex)
                        for s in GRID_SCALE:
                            sd = math.sqrt(s * (ex ** 2 - eo ** 2) / 12.0) / RES
                            b = (gaussian_filter1d(y0, sd, mode="constant", truncate=4.0)
                                 if sd > 0 else y0)
                            for g in GRID_GAIN:     # = ext_step(x, ex, eo, s, g)
                                down[s][g].append(1 - _r25(np.maximum(y0 + g * (y0 - b), 0.0),
                                                           o, v))
        best_s = min(GRID_SCALE, key=lambda s: (np.mean(up[s]), s))
        p["ext.kernel_scale"] = float(best_s)
        p["ext.sharpen_gain"] = (float(min(GRID_GAIN, key=lambda g: (np.mean(down[best_s][g]), g)))
                                 if best_s > 0 else 0.0)
        LAST_FIT["ext_up"] = {s: float(np.mean(v)) for s, v in up.items()}
        LAST_FIT["ext_down"] = {s: {g: float(np.mean(v)) for g, v in d.items()}
                                for s, d in down.items()}
    return p


# ----------------------------------------------------------------------------- priors

def to_priors(params) -> dict:
    """Flat synthgen priors keys. map.sepe.<fam>.<s> is the paired-end minus single-end log
    step relative to stratum 0 (synthgen.map_logmult), i.e. minus the sepe term here."""
    p = {**default_params(), **(params or {})}
    out = {}
    for fam in FAMS:
        for s in range(N_MAP):
            out[f"map.sepe.{fam}.{s}"] = float(-p[f"sepe.{fam}.{s}"]) if s else 0.0
            out[f"map.sepe_sd.{fam}.{s}"] = float(p[f"sepe_sd.{fam}.{s}"]) if s else 0.0
        out[f"runtype.sepe.{fam}.log_lines"] = float(p[f"sepe.{fam}.log_lines"])
    out["ext.empirical"] = 1.0
    for k in ("ext.narrow_histone.median_bp", "ext.broad_histone.median_bp",
              "ext.control.median_bp", "ext.between_lab_logsd", "ext.within_lab_logsd",
              "ext.lab_tail_frac", "ext.track_tail_frac", "ext.tail_lo_bp", "ext.tail_hi_bp",
              "xcor.err_se_bp", "xcor.err_pe_bp", "frag.sd_bp"):
        out[k] = float(p[k])
    out["runtype.ext.kernel_scale"] = float(p["ext.kernel_scale"])
    out["runtype.ext.sharpen_gain"] = float(p["ext.sharpen_gain"])
    return out
