"""Measured bounds of the lab and platform nuisance draws of the generator (t412, chunk C17, D18).

The generator (`synthgen.view_effects`) draws, per view, a lab effect and a platform effect:
`lab.snr` (log multiplier of the enrichment), `lab.gc_lin` and `platform.gc_lin` (slope of the
log rate in the GC fraction), `lab.frag_shift_bp` (shift of the fragment length, bp) and
`platform.nb_size_mult` (log multiplier of the NB size). Version 4 took their SDs from a study
that was not fold-free (`covstudy.py`, `priors.json`) or from hand-set defaults. This module
measures them again on EIC data only.

Rows. Fold-free (`pefold_exclude.txt`, 15 experiments), uniform-layer, `in_eic = train`,
pooled base rows (`unit = pooled`, no `arm_knob`) with a counts file.

Per-track statistics (`measure`, on Solar), over the valid bins of `--chroms`:
  log_top1   log of the share of the total count in the top 1 % of bins (signal-to-noise,
             the statistic version 4 used for `lab.snr_sd`); chipseq-control rows are left out
             (the generator gives a control no enrichment)
  gc_slope   slope of log(mean relative coverage) against x = box_mean(gc225, 7) - 0.42, the
             generator's GC covariate, over x bins of 0.025 that hold >= 1000 bins, for GC
             from 0.30 to 0.65
  ext_bp     the `ext_extsize` attribute of counts.h5 (the xcor fragment length), ChIP classes
             only (accessibility uses a fixed 150 bp), clipped to [80, 500] bp (the generator's
             core-length range; values outside are xcor failures)
  log_phi    log of the local NB dispersion: median over 20 strata of the 41-bin moving mean of
             (var - mean) / mean^2 (strata with mean > 1); the NB size is 1 / phi, so the
             platform effect on `nb_size_mult` is minus the platform effect on log_phi

Model (`fit`, pure numpy). For each statistic y, a linear mixed model
    y = assay fixed effects + covariates (log2 depth, read length / 10, paired-end)
        + lab random effect [+ platform random effect]
fitted by REML-EM (Henderson's mixed-model equations). A pooled row with k platforms has
weight 1/k on each. The group effects returned are the BLUPs, i.e. the group effects shrunk
toward 0 by their sampling error. Per parameter: `sd` = SD (ddof 1) of the shrunken effects of
the groups with >= MIN_TRACKS informative tracks (rows of assays that hold >= 2
groups; `informative_tracks`), `lo` / `hi` = their 5th and 95th percentiles, `center` =
their mean. A parameter with fewer than MIN_GROUPS such groups is not measured: `n_groups` = 0,
`sd` = the version-4 SD, and `lo` / `hi` = -/+ 1.645 x that SD (the normal 5 % / 95 % points).
Noise floor: the same fit after the group labels are permuted among the rows of each assay
(`detail.<param>.sd_null_*`).

Scale. "log" parameters (`lab.snr`, `platform.nb_size_mult`) are in natural-log units in the
JSON; the generator draws the multiplier exp(N(0, sd)), so `to_priors` writes their bounds as
multipliers (exp(lo), exp(hi)) and `bound` clips the multiplier. "add" parameters are additive.

Usage:
  python nuisance.py measure --table T/measurements.tsv --features F.h5 --exclude X --out DIR
  python nuisance.py fit --tracks DIR/tracks.tsv --out fits/nuisance_bounds.json --report NUISANCE.md
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

SCHEMA = "t412.nuisance.v1"
TABLE = "eic_v1_3_2_c3"
CHROMS = ("chr1", "chr8", "chr21")
N_EXCLUDED = 15
MIN_TRACKS = 3       # tracks a group needs to enter sd / lo / hi
MIN_GROUPS = 3       # groups a parameter needs to count as measured
N_PERM = 200         # permutations of the noise floor
Z95 = 1.6448536269514722
CONTROL = "chipseq-control"
GC0 = 0.42
GC_W = 7
COVARS = ("log2_depth", "read_length_per10", "paired_end")

#: param -> (statistic, random blocks of the model, block that carries the param, scale, sign,
#:           generator SD key)
PARAMS: dict = {
    "lab.snr": ("log_top1", ("lab",), "lab", "log", 1.0, "lab.snr_sd"),
    "lab.gc_lin": ("gc_slope", ("lab", "platform"), "lab", "add", 1.0, "lab.gc_lin_sd"),
    "lab.frag_shift_bp": ("ext_bp", ("lab",), "lab", "add", 1.0, "lab.frag_sd_bp"),
    "platform.gc_lin": ("gc_slope", ("lab", "platform"), "platform", "add", 1.0,
                        "platform.gc_lin_sd"),
    "platform.nb_size_mult": ("log_phi", ("lab", "platform"), "platform", "log", -1.0,
                              "platform.nb_size_mult_sd"),
}
SD_KEY = {p: v[5] for p, v in PARAMS.items()}
#: the version-4 set (`v4_small`) used this priors file over the synthgen defaults
V4_PRIORS = "priors_calibrated_v3_anchored.json"


# ----------------------------------------------------------------------------- generator API

def bound(value: float, param: str, P: dict) -> float:
    """Clip `value` to [P["nuisance.<param>.lo"], P["nuisance.<param>.hi"]]. A missing or empty
    key leaves that side open; with neither key the value is returned unchanged. For "log"
    parameters the keys hold multipliers (see `to_priors`), so `value` is the multiplier."""
    lo = P.get(f"nuisance.{param}.lo", "")
    hi = P.get(f"nuisance.{param}.hi", "")
    v = float(value)
    if lo not in ("", None):
        v = max(v, float(lo))
    if hi not in ("", None):
        v = min(v, float(hi))
    return v


def to_priors(fit: dict) -> dict:
    """Flat priors keys of a `nuisance_bounds.json` dict: `nuisance.<param>.lo` / `.hi` (on the
    generator's scale: multipliers for "log" params) and the measured SD under the existing key
    (`lab.snr_sd`, `lab.gc_lin_sd`, `lab.frag_sd_bp`, `platform.gc_lin_sd`,
    `platform.nb_size_mult_sd`; log units for "log" params, as the generator draws them)."""
    out = {}
    for p, e in fit["params"].items():
        lo, hi = float(e["lo"]), float(e["hi"])
        if e["scale"] == "log":
            lo, hi = math.exp(lo), math.exp(hi)
        out[f"nuisance.{p}.lo"] = float(lo)
        out[f"nuisance.{p}.hi"] = float(hi)
        out[SD_KEY[p]] = float(e["sd"])
    return out


def v4_sds(tools_dir=None) -> dict:
    """Version-4 SD of each param: the synthgen default, overridden by the version-4 priors
    file when it sets the key."""
    tools_dir = Path(tools_dir) if tools_dir else Path(__file__).resolve().parent
    if str(tools_dir.parent) not in sys.path:
        sys.path.insert(0, str(tools_dir.parent))
    from t412 import synthgen  # noqa: E402  (reused, read only)
    P, _ = synthgen.load_priors(tools_dir / V4_PRIORS)
    return {p: float(P[k]) for p, k in SD_KEY.items()}


# ----------------------------------------------------------------------------- mixed model

def _onehot(labels):
    """(n x G) design of group labels; a label may be a list (weight 1/len each). Returns
    (Z, names, n_tracks per group = summed weight)."""
    names = sorted({g for lab in labels for g in (lab if isinstance(lab, (list, tuple)) else [lab])
                    if g})
    idx = {g: i for i, g in enumerate(names)}
    Z = np.zeros((len(labels), len(names)))
    for i, lab in enumerate(labels):
        gs = [g for g in (lab if isinstance(lab, (list, tuple)) else [lab]) if g]
        for g in gs:
            Z[i, idx[g]] += 1.0 / len(gs)
    return Z, names, Z.sum(0)


def mixed_fit(y, F, Zs, n_iter=500, tol=1e-10):
    """REML-EM fit of y = F b + sum_k Z_k u_k + e, u_k ~ N(0, tau_k^2 I), e ~ N(0, sigma^2 I).
    Returns (b, [u_k], [tau2_k], sigma2). Henderson's equations; F may be rank deficient."""
    y = np.asarray(y, float)
    n = y.size
    W = np.hstack([F] + list(Zs))
    pf = F.shape[1]
    sizes = [Z.shape[1] for Z in Zs]
    WtW, Wty = W.T @ W, W.T @ y
    rF = np.linalg.matrix_rank(F) if pf else 0
    b0 = np.linalg.lstsq(F, y, rcond=None)[0] if pf else np.zeros(0)
    r0 = y - (F @ b0 if pf else 0.0)
    s2 = max(float(r0 @ r0) / max(n - rF, 1), 1e-12)
    tau2 = [0.5 * s2] * len(Zs)
    sol = np.zeros(W.shape[1])
    for _ in range(n_iter):
        lam = np.concatenate([np.zeros(pf)] + [np.full(q, s2 / max(t, 1e-12))
                                              for q, t in zip(sizes, tau2)])
        C = np.linalg.pinv(WtW + np.diag(lam))
        sol = C @ Wty
        s2_new = max(float(y @ y - sol @ Wty) / max(n - rF, 1), 1e-12)
        new = []
        o = pf
        for q in sizes:
            u = sol[o:o + q]
            new.append(max(float(u @ u + s2 * np.trace(C[o:o + q, o:o + q])) / max(q, 1), 1e-12))
            o += q
        done = abs(s2_new - s2) <= tol * s2 and all(
            abs(a - b) <= tol * max(b, 1e-12) for a, b in zip(new, tau2))
        s2, tau2 = s2_new, new
        if done:
            break
    us, o = [], pf
    for q in sizes:
        us.append(sol[o:o + q])
        o += q
    return sol[:pf], us, tau2, s2


def summarize(effects, n_tracks, scale, sign=1.0, min_tracks=MIN_TRACKS,
              min_groups=MIN_GROUPS, v4_sd=float("nan")) -> dict:
    """Pinned params entry from the shrunken effects of one block."""
    e = sign * np.asarray(effects, float)
    nt = np.asarray(n_tracks, float)
    keep = nt >= min_tracks
    ek = e[keep]
    if ek.size < min_groups:
        sd = float(v4_sd)
        return {"scale": scale, "center": 0.0, "sd": sd, "lo": -Z95 * sd, "hi": Z95 * sd,
                "n_groups": 0, "n_tracks": int(round(float(nt.sum())))}
    return {"scale": scale, "center": float(ek.mean()), "sd": float(ek.std(ddof=1)),
            "lo": float(np.percentile(ek, 5)), "hi": float(np.percentile(ek, 95)),
            "n_groups": int(ek.size), "n_tracks": int(round(float(nt[keep].sum())))}


def _num(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def design(rows, stat):
    """(y, F, {block: (Z, names, n_tracks)}, rows used) of the rows with a finite `stat`."""
    rr = [r for r in rows if np.isfinite(_num(r.get(stat)))]
    y = np.array([_num(r[stat]) for r in rr])
    assays = sorted({r["assay"] for r in rr})
    A = np.array([[1.0 if r["assay"] == a else 0.0 for a in assays] for r in rr]).reshape(
        len(rr), len(assays))
    X = np.array([[_num(r[c]) for c in COVARS] for r in rr]).reshape(len(rr), len(COVARS))
    if len(rr):
        X = X - X.mean(0)
    keep = [j for j in range(X.shape[1]) if len(rr) and np.ptp(X[:, j]) > 0]
    F = np.hstack([A, X[:, keep]])
    blocks = {"lab": _onehot([r["lab"] for r in rr]),
              "platform": _onehot([[p for p in r["platform"].split(",") if p] for r in rr])}
    return y, F, blocks, rr


def informative_tracks(rows, Z) -> np.ndarray:
    """Tracks per group, counting only rows of assays that hold >= 2 groups of the block. A group
    seen only in single-group assays (e.g. the one lab of ATAC-seq) has no estimable effect: the
    assay fixed effect absorbs it, so its BLUP is 0 by construction and must not enter the SD."""
    by: dict = {}
    for i, r in enumerate(rows):
        by.setdefault(r["assay"], []).append(i)
    keep = np.zeros(len(rows), bool)
    for ix in by.values():
        if int((Z[ix].sum(0) > 0).sum()) >= 2:
            keep[ix] = True
    return Z[keep].sum(0)


def _permute_within(rows, rng):
    """Row order permuted among the rows of each assay (keeps the assay mix of every group)."""
    perm = np.arange(len(rows))
    by: dict = {}
    for i, r in enumerate(rows):
        by.setdefault(r["assay"], []).append(i)
    for ix in by.values():
        perm[ix] = rng.permutation(ix)
    return perm


def fit_param(rows, param, v4_sd=float("nan"), n_perm=N_PERM, seed=0) -> tuple:
    """(params entry, detail) of one parameter."""
    stat, blk_names, carrier, scale, sign, _ = PARAMS[param]
    y, F, blocks, rr = design(rows, stat)
    if y.size < 5:
        return (summarize([], [], scale, sign, v4_sd=v4_sd),
                {"statistic": stat, "n_rows": int(y.size), "groups": {}})
    Zs = [blocks[b][0] for b in blk_names]
    _, us, tau2, s2 = mixed_fit(y, F, Zs)
    k = blk_names.index(carrier)
    Zc, names, _ = blocks[carrier]
    nt = informative_tracks(rr, Zc)
    ent = summarize(us[k], nt, scale, sign, v4_sd=v4_sd)
    rng = np.random.default_rng(seed)
    null = []
    if ent["n_groups"] > 0:
        for _ in range(n_perm):
            pm = _permute_within(rr, rng)
            _, un, _, _ = mixed_fit(y, F, [Zb[pm] for Zb in Zs], n_iter=200, tol=1e-8)
            null.append(summarize(un[k], nt, scale, sign)["sd"])
    null = np.array(null)
    det = {"statistic": stat, "blocks": list(blk_names), "n_rows": int(y.size),
           "tau_reml": float(math.sqrt(tau2[k])), "sigma_resid": float(math.sqrt(s2)),
           "groups": {g: {"effect": float(sign * u), "n_tracks": float(n)}
                      for g, u, n in zip(names, us[k], nt)},
           "sd_null_median": float(np.median(null)) if null.size else None,
           "sd_null_q95": float(np.quantile(null, 0.95)) if null.size else None,
           "above_noise_floor": bool(null.size and ent["sd"] > np.quantile(null, 0.95))}
    return ent, det


# ----------------------------------------------------------------------------- per-track stats

def _movavg(x, valid, w):
    k = np.ones(w)
    num = np.convolve(np.where(valid, x, 0.0), k, "same")
    den = np.convolve(valid.astype(float), k, "same")
    return num / np.maximum(den, 1)


def track_stats(arrs, valid, gcx, ext=float("nan"), with_top1=True) -> dict:
    """Statistics of one track. arrs, valid, gcx: per-chrom dicts of coverage, valid mask and
    the generator GC covariate x."""
    from t412.covfx.common import _top1_share  # noqa: E402  (reused, read only)
    ch = list(arrs)
    allc = np.concatenate([np.asarray(arrs[c], float)[valid[c]] for c in ch])
    x = np.concatenate([np.asarray(gcx[c])[valid[c]] for c in ch])
    m = float(allc.mean()) if allc.size else 0.0
    s = {"log_top1": float("nan"), "gc_slope": float("nan"), "ext_bp": float("nan"),
         "log_phi": float("nan"), "mean_cov": m}
    if m <= 0:
        return s
    if with_top1:
        s["log_top1"] = math.log(max(_top1_share(allc), 1e-12))
    rel = allc / m
    edges = np.arange(0.30, 0.6501, 0.025) - GC0
    gi = np.searchsorted(edges, x, side="right") - 1
    mids, logs = [], []
    for i in range(len(edges) - 1):
        sel = gi == i
        if sel.sum() >= 1000:
            mv = rel[sel].mean()
            if mv > 0:
                mids.append((edges[i] + edges[i + 1]) / 2)
                logs.append(math.log(mv))
    if len(mids) >= 4:
        s["gc_slope"] = float(np.polyfit(mids, logs, 1)[0])
    if np.isfinite(ext):
        s["ext_bp"] = float(np.clip(ext, 80.0, 500.0))
    loc = np.concatenate([_movavg(np.asarray(arrs[c], float), valid[c], 41)[valid[c]] for c in ch])
    qs = np.quantile(loc, np.linspace(0, 1, 21))
    li = np.searchsorted(qs[1:-1], loc)
    phis = []
    for k in range(20):
        sel = li == k
        if sel.sum() < 1000:
            continue
        mk, vk = allc[sel].mean(), allc[sel].var()
        if mk > 1:
            phis.append((vk - mk) / mk ** 2)
    if phis and np.median(phis) > 0:
        s["log_phi"] = float(math.log(np.median(phis)))
    return s


def select_rows(table, exclude):
    """Fold-free uniform-layer train pooled base rows (dicts of the table)."""
    from t412.covfx.common import _exclude_ids, _strip  # noqa: E402
    xids = _exclude_ids(exclude)
    if len(xids) != N_EXCLUDED:
        raise ValueError(f"{exclude}: {len(xids)} fold experiments, expected {N_EXCLUDED}")
    with open(table, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for r in rows:
        if any((r.get(k) or "").split(".", 1)[0] in xids for k in (
                "experiment", "measurement_id", "parent_measurement_id", "reads_subset_of")):
            continue
        if (r.get("in_eic") != "train" or r.get("layer") != "uniform" or r.get("arm_knob")
                or r.get("unit") != "pooled" or not r.get("counts_path")):
            continue
        r["path"] = _strip(r["counts_path"])
        out.append(r)
    return out


def _measure_one(task):
    import h5py
    from t412.covfx import common as C
    from t412.synthgen import box_mean
    r, chroms, features = task
    arrs, valid, gcx = {}, {}, {}
    with h5py.File(r["path"], "r") as f:
        ext = float(f.attrs["ext_extsize"]) if "ext_extsize" in f.attrs else float("nan")
        for c in chroms:
            v, gc, _ = C._feat(str(features), c)
            a = f[c][:].astype(np.float64)
            n = min(a.size, v.size)
            arrs[c], valid[c] = a[:n], v[:n]
            gcx[c] = (box_mean(gc, GC_W) - GC0)[:n]
    if r["assay_class"].startswith("accessibility"):
        ext = float("nan")
    s = track_stats(arrs, valid, gcx, ext, with_top1=r["assay"] != CONTROL)
    out = {k: r[k] for k in ("measurement_id", "experiment", "assay", "assay_class", "cell",
                             "lab", "platform", "run_type", "read_length", "depth_reads")}
    out["log2_depth"] = math.log2(max(float(r["depth_reads"]), 1.0)) - 24
    out["read_length_per10"] = (float(r["read_length"]) - 36) / 10
    out["paired_end"] = 1.0 if r["run_type"] == "paired-ended" else 0.0
    out.update(s)
    return out


TRACK_COLS = ("measurement_id", "experiment", "assay", "assay_class", "cell", "lab", "platform",
              "run_type", "read_length", "depth_reads", "log2_depth", "read_length_per10",
              "paired_end", "mean_cov", "log_top1", "gc_slope", "ext_bp", "log_phi")


def _fmt(v):
    if isinstance(v, float):
        return "nan" if not np.isfinite(v) else f"{v:.6g}"
    return str(v)


def cmd_measure(a) -> int:
    from multiprocessing import Pool
    rows = select_rows(a.table, a.exclude)
    chroms = tuple(a.chroms.split(","))
    print(f"{len(rows)} rows, chroms {chroms}", flush=True)
    tasks = [(r, chroms, a.features) for r in rows]
    res = []
    with Pool(a.workers) as pool:
        for i, o in enumerate(pool.imap(_measure_one, tasks, chunksize=2)):
            res.append(o)
            if (i + 1) % 20 == 0:
                print(f"measured {i + 1}/{len(tasks)}", flush=True)
    os.makedirs(a.out, exist_ok=True)
    with open(Path(a.out) / "tracks.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(TRACK_COLS) + "\n")
        for o in res:
            fh.write("\t".join(_fmt(o[c]) for c in TRACK_COLS) + "\n")
    print(f"wrote {Path(a.out) / 'tracks.tsv'}", flush=True)
    return 0


# ----------------------------------------------------------------------------- fit and report

def read_tracks(path) -> list:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fit_all(rows, v4: dict, header: dict, n_perm=N_PERM) -> dict:
    params, detail = {}, {}
    for i, p in enumerate(PARAMS):
        params[p], detail[p] = fit_param(rows, p, v4.get(p, float("nan")), n_perm, seed=i)
        detail[p]["v4_sd"] = v4.get(p)
    out = dict(header)
    out["n_tracks_total"] = len(rows)
    out["params"] = params
    out["detail"] = detail
    return out


def _f(v):
    return "n/a" if v is None else f"{v:.3g}"


def report(fit: dict) -> str:
    L = ["# Nuisance bounds (t412, chunk C17)", "",
         f"Measured on {fit['n_tracks_total']} fold-free uniform-layer `in_eic = train` pooled "
         f"base rows of `{fit['table']}` ({fit['n_excluded_experiments']} fold experiments "
         f"excluded), chromosomes {', '.join(fit['chroms'])}. Slurm jobs: "
         f"{', '.join(str(j) for j in fit['slurm_job_ids'])}. Code: `tools/t412/nuisance.py` at "
         f"{fit['git_sha']}.", "",
         "Model: assay fixed effects + log2 depth, read length and run type + lab random effect "
         "(+ platform random effect for the GC slope and the dispersion), REML-EM. The group "
         "effects are the BLUPs (shrunk by their sampling error). `sd` is their SD over groups "
         f"with >= {MIN_TRACKS} tracks; `lo` and `hi` are their 5th and 95th percentiles. The "
         "noise floor is the same SD after the group labels are permuted within assay "
         f"({N_PERM} permutations). Log-scale parameters are in natural-log units.", "",
         "| param | statistic | version-4 SD | measured SD | lo | hi | n groups | n tracks "
         "| tau (REML) | null SD median | null SD q95 | above floor |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    n_meas = 0
    for p, e in fit["params"].items():
        d = fit["detail"][p]
        n_meas += e["n_groups"] > 0
        L.append(f"| `{p}` | {d['statistic']} | {_f(d.get('v4_sd'))} | {_f(e['sd'])} | "
                 f"{_f(e['lo'])} | {_f(e['hi'])} | {e['n_groups']} | {e['n_tracks']} | "
                 f"{_f(d.get('tau_reml'))} | {_f(d.get('sd_null_median'))} | "
                 f"{_f(d.get('sd_null_q95'))} | {'yes' if d.get('above_noise_floor') else 'no'} |")
    L += ["", "Shrunken group effects (effect, tracks):", ""]
    for p, d in fit["detail"].items():
        gs = sorted(d.get("groups", {}).items(), key=lambda kv: -kv[1]["n_tracks"])
        L.append(f"- `{p}`: " + "; ".join(f"{g} {v['effect']:+.3g} ({v['n_tracks']:.3g})"
                                         for g, v in gs))
    L += ["", f"Nuisance bounds: {n_meas} of 5 parameters measured"]
    return "\n".join(L) + "\n"


def _git_sha(code_dir) -> str:
    v = Path(code_dir) / "VERSION"
    if v.exists():
        return v.read_text().strip()
    try:
        import subprocess
        return subprocess.check_output(["git", "-C", str(code_dir), "rev-parse", "HEAD"],
                                       text=True).strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def cmd_fit(a) -> int:
    rows = read_tracks(a.tracks)
    ids = [j for j in (a.job_ids or "").split(",") if j]
    if not ids:
        raise SystemExit("--job-ids is required (non-empty list of Slurm job ids)")
    header = {"schema": SCHEMA,
              "git_sha": a.git_sha or _git_sha(Path(__file__).resolve().parents[2]),
              "slurm_job_ids": ids, "table": TABLE, "layer": "uniform",
              "n_excluded_experiments": N_EXCLUDED, "chroms": list(a.chroms.split(","))}
    fit = fit_all(rows, v4_sds(), header, a.n_perm)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(fit, indent=1) + "\n", encoding="utf-8")
    if a.report:
        Path(a.report).write_text(report(fit), encoding="utf-8")
    print(report(fit).splitlines()[-1])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    m.add_argument("--table", required=True)
    m.add_argument("--features", required=True)
    m.add_argument("--exclude", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--chroms", default=",".join(CHROMS))
    m.add_argument("--workers", type=int, default=4)
    f = sub.add_parser("fit")
    f.add_argument("--tracks", required=True)
    f.add_argument("--out", required=True)
    f.add_argument("--report", default="")
    f.add_argument("--job-ids", default=os.environ.get("SLURM_JOB_ID", ""))
    f.add_argument("--git-sha", default="")
    f.add_argument("--chroms", default=",".join(CHROMS))
    f.add_argument("--n-perm", type=int, default=N_PERM)
    a = ap.parse_args(argv)
    return cmd_measure(a) if a.cmd == "measure" else cmd_fit(a)


if __name__ == "__main__":
    sys.exit(main())
