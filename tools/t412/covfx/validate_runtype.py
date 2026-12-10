"""Validate the runtype transform on Solar (`.orchestrate/plan.md`, chunk C5).

    python tools/t412/covfx/validate_runtype.py --out DIR [--job-id ID ...]

Parts
- se (pinned): the 7 accessibility se views (read 1 of a paired-end base) against their base,
  m_lr_rmse, mode loo. Secondary: log acf-length ratio, m_lr_signal, the integer draw.
- ext (reported): ChIP replicate pairs whose frag_len differ by >= 30 bp, m_one_minus_r25, val.
  Secondary: the same step in the wrong direction, gains split by direction.
- ext_null_lt10 (reported): replicate pairs with a difference < 10 bp, frozen ext parameters;
  the transform must change (almost) nothing.
- se_histone: not testable (0 pairs outside the fold).
Also measures the ext.* / xcor.* priors on in_eic = train rows and fits the full-data
parameters (default_params) on all in_eic = train pairs. Writes result.json, secondary.json,
params_full.json and prints the validation table.
"""
import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

from t412.covfx import common as C
from t412.covfx import runtype as R

CHIP = ("narrow_histone", "broad_histone", "control")
SCORE_CHROMS = ("chr8", "chr21")
FIT_CHROMS = ("chr1",)
N_NULL = 5


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


# ----------------------------------------------------------------------------- secondary metrics

def acf_length(x, valid, max_lag=400) -> float:
    """First lag (bins) where the autocorrelation of log1p CPM over valid bins falls below 1/e."""
    v = np.log1p(C._cpm(x, valid))
    v = v - v.mean()
    n = v.shape[0]
    m = 1 << int(math.ceil(math.log2(2 * n)))
    f = np.fft.rfft(v, m)
    ac = np.fft.irfft(f * np.conj(f), m)[: max_lag + 1]
    ac = ac / ac[0] if ac[0] > 0 else ac
    below = np.nonzero(ac < 1 / math.e)[0]
    return float(below[0]) if below.size else float(max_lag)


def m_log_acf_ratio(pred, obs, ctx, parent) -> float:
    """|log(acf length of pred / acf length of obs)| (secondary, lower is better)."""
    v = ctx["valid"]
    return abs(math.log(max(acf_length(pred, v), 1) / max(acf_length(obs, v), 1)))


# ----------------------------------------------------------------------------- pairs and priors

def ext_pairs(rows, lo=None, hi=None) -> list:
    out = []
    for a, b in C.replicate_pairs(rows):
        if b["assay_class"] not in CHIP or R.is_paired(a) != R.is_paired(b):
            continue
        fa, fb = _f(a["frag_len"]), _f(b["frag_len"])
        if not (math.isfinite(fa) and math.isfinite(fb)):
            continue
        d = abs(fa - fb)
        if (lo is None or d >= lo) and (hi is None or d < hi):
            out.append((a, b))
    return out


def measure_ext_priors(rows) -> dict:
    """ext.* and xcor.* priors from in_eic = train rows (pooled base ChIP rows; replicates)."""
    base = [r for r in rows if not r["arm_knob"] and r["in_eic"] == "train"
            and r["unit"] == "pooled" and r["assay_class"] in CHIP
            and math.isfinite(r["ext_extsize"]) and r["ext_extsize"] > 0]
    P, info = {}, {"n_pooled_chip_train": len(base)}
    meds, within, lab_meds_all = [], [], []
    for cls in CHIP:
        e = np.array([r["ext_extsize"] for r in base if r["assay_class"] == cls])
        P[f"ext.{cls}.median_bp"] = float(np.median(e))
        info[f"n.{cls}"] = int(e.size)
        by_lab: dict = {}
        for r in base:
            if r["assay_class"] == cls:
                by_lab.setdefault(r["lab"], []).append(math.log(r["ext_extsize"]))
        for lab, v in by_lab.items():
            if len(v) >= 5:
                meds.append(float(np.median(v)) - math.log(P[f"ext.{cls}.median_bp"]))
                within.append(float(np.std(v, ddof=1)))
                lab_meds_all.append(math.exp(float(np.median(v))))
    P["ext.between_lab_logsd"] = float(np.std(meds, ddof=1)) if len(meds) > 1 else 0.2
    P["ext.within_lab_logsd"] = float(np.median(within)) if within else 0.15
    info["n_lab_class_groups"] = len(meds)
    ext = np.array([r["ext_extsize"] for r in base])
    P["ext.track_tail_frac"] = float((ext >= 300).mean())
    P["ext.lab_tail_frac"] = float(np.mean(np.array(lab_meds_all) >= 300)) if lab_meds_all else 0.0
    P["ext.tail_lo_bp"] = 300.0
    P["ext.tail_hi_bp"] = float(max(ext.max(), 300.0))
    # xcor error bound: replicate pairs (train, same antibody), robust SD of the difference / sqrt 2
    for name, pe in (("se", False), ("pe", True)):
        d = []
        for a, b in C.replicate_pairs(rows):
            if (b["in_eic"] != "train" or b["assay_class"] not in CHIP or R.is_paired(b) != pe
                    or R.is_paired(a) != pe or a.get("antibody") != b.get("antibody")):
                continue
            fa, fb = _f(a["frag_len"]), _f(b["frag_len"])
            if math.isfinite(fa) and math.isfinite(fb):
                d.append(fa - fb)
        d = np.array(d)
        info[f"xcor.n_pairs_{name}"] = int(d.size)
        if d.size >= 5:
            mad = float(np.median(np.abs(d - np.median(d)))) * 1.4826
            P[f"xcor.err_{name}_bp"] = mad / math.sqrt(2)
            info[f"xcor.sd_{name}_bp"] = float(np.std(d, ddof=1) / math.sqrt(2))
    if "xcor.err_pe_bp" not in P and "xcor.err_se_bp" in P:
        P["xcor.err_pe_bp"] = P["xcor.err_se_bp"]     # same estimator: xcor on read 1 only
        info["xcor.err_pe_from"] = "se (too few paired-end pairs)"
    return P, info


class Memo:
    """The runtype module with a memoized fit (score refits the same sets); `frozen` replaces the
    fit with fixed parameters."""

    def __init__(self, frozen=None):
        self.cache, self.frozen = {}, frozen
        for k in ("NAME", "COVARIATES", "STAGE", "PARAM_RANGES", "default_params",
                  "random_params", "apply", "to_priors"):
            setattr(self, k, getattr(R, k))

    def fit(self, pairs, load, ctx_of, chroms):
        if self.frozen is not None:
            return dict(self.frozen)
        key = (tuple(sorted((a["measurement_id"], b["measurement_id"]) for a, b in pairs)),
               tuple(chroms))
        if key not in self.cache:
            self.cache[key] = R.fit(pairs, load, ctx_of, chroms)
        return dict(self.cache[key])


def _load3(row_from, row_to):
    xs, os_, ctxs = [], [], []
    for c in SCORE_CHROMS:
        ctxs.append(C._ctx_of(row_to, c))
        xs.append(C.load_track(row_from, c))
        os_.append(C.load_track(row_to, c))
    return xs, os_, ctxs


def _ci(d, seed=0):
    return C._boot(np.asarray(d, float), 2000, seed)


# ----------------------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--job-id", action="append", default=[])
    ap.add_argument("--n-random", type=int, default=20)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = list(a.job_id) or [os.environ.get("SLURM_JOB_ID", "")]
    jobs = [j for j in jobs if j]
    t0 = time.time()
    rows = C.load_rows()
    log("rows", len(rows))

    se = C.knob_pairs(rows, "se")
    ext = ext_pairs(rows, lo=30)
    null = ext_pairs(rows, hi=10)
    log("pairs: se", len(se), "ext", len(ext), "null", len(null))

    # measured priors and full-data parameters (all in_eic = train pairs)
    pri, pri_info = measure_ext_priors(rows)
    log("ext priors", json.dumps(pri))
    memo = Memo()
    full_se = memo.fit([p for p in se if p[1]["in_eic"] == "train"], C.load_track, C._ctx_of,
                       FIT_CHROMS)
    log("full se fit", {k: round(v, 4) for k, v in full_se.items() if k.startswith("sepe.")})
    full = {**full_se, **pri}

    # part se (pinned)
    res = {}
    res["se"] = C.score(memo, se, C.m_lr_rmse, fit_chroms=FIT_CHROMS, score_chroms=SCORE_CHROMS,
                        n_random=a.n_random)
    log("se", C.report_table(res["se"]))

    # depth-matched null (retry 1): the paired-end base binomially thinned per bin to the se
    # view's line count (p = depth_reads se / depth_reads base; marginally exact per bin), scored
    # with the pinned metric; mean over N_NULL draws per experiment
    null_rows = []
    by_exp = {r["experiment"]: r for r in res["se"]["per_experiment"]}
    for i, (pf, pt) in enumerate(se):
        xs, os_, ctxs = _load3(pf, pt)
        cx = C._cat_ctx(ctxs)
        x, o = np.concatenate(xs), np.concatenate(os_)
        p = min(1.0, _f(pt["depth_reads"]) / _f(pf["depth_reads"]))
        rng = np.random.default_rng([11, i])
        vals = [C.m_lr_rmse(rng.binomial(x.astype(np.int64), p).astype(float), o, cx, x)
                for _ in range(N_NULL)]
        e = pt["experiment"]
        null_rows.append({"experiment": e, "p_thin": p, "null": float(np.mean(vals)),
                          "null_sd_over_draws": float(np.std(vals)),
                          "transform": by_exp[e]["transform"], "identity": by_exp[e]["identity"]})
    g = _ci([r["null"] - r["transform"] for r in null_rows], seed=3)
    res["se"]["null_depth_matched"] = {
        "description": "paired-end base binomially thinned to the se line count; m_lr_rmse",
        "n_draws": N_NULL, "null": float(np.mean([r["null"] for r in null_rows])),
        "gain_vs_null": g, "gain_vs_null_lo_mean_hi": [g[1], g[0], g[2]],
        "passes": bool(g[1] > 0), "per_experiment": null_rows}
    log("se null", json.dumps(res["se"]["null_depth_matched"])[:600])

    # inverse direction (retry 1, secondary): se view -> paired-end base
    se_inv = C.score(memo, [(b, a) for a, b in se], C.m_lr_rmse, fit_chroms=FIT_CHROMS,
                     score_chroms=SCORE_CHROMS, n_random=a.n_random)
    log("se inverse", C.report_table(se_inv))

    # secondary of se: acf length, signal strata, the draw (loo parameters, as in score)
    fit_se = [p for p in se if p[1]["in_eic"] == "train"]
    sec_se = []
    for i, (pf, pt) in enumerate(se):
        e = pt["experiment"]
        prm = memo.fit([p for p in fit_se if p[1]["experiment"] != e], C.load_track, C._ctx_of,
                       FIT_CHROMS)
        xs, os_, ctxs = _load3(pf, pt)
        cx = C._cat_ctx(ctxs)
        x, o = np.concatenate(xs), np.concatenate(os_)
        tr = np.concatenate([np.asarray(R.apply(xc, pf, pt, c, params=prm), float)
                             for xc, c in zip(xs, ctxs)])
        rng = np.random.default_rng([7, i])
        dr = np.concatenate([np.asarray(R.apply(xc, pf, pt, c, rng=rng, params=prm), float)
                             for xc, c in zip(xs, ctxs)])
        v = cx["valid"]
        row = {"experiment": e, "assay": pt["assay"],
               "acf_obs": acf_length(o, v), "acf_identity": acf_length(x, v),
               "acf_transform": acf_length(tr, v), "acf_draw": acf_length(dr, v)}
        for arm, pr in (("identity", x), ("transform", tr), ("draw", dr)):
            row[f"lr_rmse_{arm}"] = C.m_lr_rmse(pr, o, cx, x)
            row[f"lr_signal_{arm}"] = C.m_lr_signal(pr, o, cx, x)
            row[f"ks25_raw_{arm}"] = C.m_ks25_raw(pr, o, cx, x)
        sec_se.append(row)
        log("se secondary", {k: (round(val, 4) if isinstance(val, float) else val)
                             for k, val in row.items()})

    # part ext (reported)
    res["ext"] = C.score(memo, ext, C.m_one_minus_r25, fit_chroms=FIT_CHROMS,
                         score_chroms=SCORE_CHROMS, n_random=a.n_random)
    log("ext", C.report_table(res["ext"]))
    fit_ext = [p for p in ext if p[1]["in_eic"] == "train"]
    ext_prm = memo.fit(C._select_fit(fit_ext, 60, np.random.default_rng(0)), C.load_track,
                       C._ctx_of, FIT_CHROMS)
    full["ext.kernel_scale"] = ext_prm["ext.kernel_scale"]
    full["ext.sharpen_gain"] = ext_prm["ext.sharpen_gain"]
    grid = dict(R.LAST_FIT)
    _, held_ext, mode_ext = C.split_pairs(ext)
    sec_ext = []
    for pf, pt in held_ext:
        xs, os_, ctxs = _load3(pf, pt)
        cx = C._cat_ctx(ctxs)
        x, o = np.concatenate(xs), np.concatenate(os_)
        ef, et = R.extension(pf), R.extension(pt)
        tr = np.concatenate([np.asarray(R.apply(xc, pf, pt, c, params=ext_prm), float)
                             for xc, c in zip(xs, ctxs)])
        wrong = dict(pt, ext_extsize=max(2 * ef - et, 50.0))     # same step, wrong direction
        wr = np.concatenate([np.asarray(R.apply(xc, pf, wrong, c, params=ext_prm), float)
                             for xc, c in zip(xs, ctxs)])
        sec_ext.append({"experiment": pt["experiment"], "assay": pt["assay"], "e_from": ef,
                        "e_to": et, "identity": C.m_one_minus_r25(x, o, cx, x),
                        "transform": C.m_one_minus_r25(tr, o, cx, x),
                        "wrong_direction": C.m_one_minus_r25(wr, o, cx, x)})
    log("ext secondary", sec_ext)

    # part ext_null_lt10 (reported): frozen ext parameters
    res["ext_null_lt10"] = C.score(Memo(frozen=ext_prm), null, C.m_one_minus_r25,
                                   fit_chroms=FIT_CHROMS, score_chroms=SCORE_CHROMS,
                                   n_random=a.n_random)
    log("ext_null", C.report_table(res["ext_null_lt10"]))
    res["se_histone"] = {"verdict": "not testable", "mode": "loo", "n_held": 0}

    for k in ("se", "ext", "ext_null_lt10"):
        res[k].pop("per_experiment_full", None)
    C.write_result(res, "runtype", out, jobs)

    def split(rows_, key):
        up = [r for r in rows_ if r["e_to"] > r["e_from"]]
        dn = [r for r in rows_ if r["e_to"] < r["e_from"]]
        return {f"{n}_n": len(g) for n, g in (("up", up), ("down", dn))} | {
            f"{n}_gain_{key}": _ci([r["identity"] - r[key] for r in g]) if g else None
            for n, g in (("up", up), ("down", dn))}

    sec = {"se": sec_se,
           "se_inverse": {k: se_inv[k] for k in ("mode", "n_fit", "n_held", "transform",
                                                 "identity", "random", "gain_vs_identity",
                                                 "gain_vs_random", "verdict",
                                                 "per_experiment")},
           "se_summary": {
               "log_acf_ratio_identity": _ci([abs(math.log(r["acf_identity"] / r["acf_obs"]))
                                              for r in sec_se]),
               "log_acf_ratio_transform": _ci([abs(math.log(r["acf_transform"] / r["acf_obs"]))
                                               for r in sec_se]),
               "log_acf_ratio_draw": _ci([abs(math.log(r["acf_draw"] / r["acf_obs"]))
                                          for r in sec_se]),
               "lr_signal_gain_transform": _ci([r["lr_signal_identity"] - r["lr_signal_transform"]
                                                for r in sec_se]),
               "ks25_raw_gain_draw": _ci([r["ks25_raw_identity"] - r["ks25_raw_draw"]
                                          for r in sec_se])},
           "ext": sec_ext, "ext_mode": mode_ext,
           "ext_summary": {"transform": split(sec_ext, "transform"),
                           "wrong_direction": split(sec_ext, "wrong_direction"),
                           "gain_vs_wrong_direction": _ci([r["wrong_direction"] - r["transform"]
                                                           for r in sec_ext])},
           "ext_fit_grid": grid, "priors_info": pri_info, "seconds": time.time() - t0}
    (out / "secondary.json").write_text(json.dumps(C._jsonable(sec), indent=1) + "\n")
    (out / "params_full.json").write_text(json.dumps(full, indent=1, sort_keys=True) + "\n")
    r = json.loads((out / "result.json").read_text())
    print(C.report_table(r))
    log("verdict", r["verdict"], "seconds", round(time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
