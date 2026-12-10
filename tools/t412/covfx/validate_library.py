"""Validate and measure the library-enrichment transform (runs on Solar, under Slurm).

    validate_library.py --part score   --out DIR [--seed 0] [--strata own|average] [--null none|poisson|nb]
    validate_library.py --part measure --out DIR
    validate_library.py --part write   --out DIR --jobs J1,J2,...

score:   common.score on the replicate pairs. Pinned: metric m_lr_signal (strata from replicate
         A), identity = replicate A, random = params, per-pair fit on chr1, scored on chr8 + chr21.
         --strata average: the same pairs scored with strata from the assay Average (an
         independent stratifier; secondary, unpinned). --null poisson|nb: a null control. Each
         held-out pair (A, B) is replaced by two independent draws of one truth T = A + B, at the
         per-chromosome totals of A and of B (Poisson, or negative binomial with size NB_SIZE).
         Its true log k is 0, and it is fitted and scored exactly as the real pairs.
measure: on chr1 at 1 kb (40 bins), for every replicate pair (A, B), d = (log k_AB - log k_BA)/2
         (the transform's own fit). Groups of experiments: antibody differs, donor differs,
         neither (read-length / run-type pairs dropped); spread = RMS over experiments of d, 95%
         bootstrap over experiments, for all experiments and for in_eic = train only. Between
         experiments: log k of each training pooled base track against a leave-one-out assay
         Average (its own rate removed from the sum), centred per assay; sigma per assay class =
         pooled within-assay SD, 95% bootstrap over tracks. z: log SD of the 2 kb residual of B
         against the enriched A, minus the Poisson part.
"""
import argparse
import json
import math
import zlib
from pathlib import Path

import h5py
import numpy as np

from t412.covfx import common as C
from t412.covfx import library as L

DIFF_KEYS = ("antibody", "donor", "read_length", "run_type")
NULL_PREFIX = "NULL:"
NB_SIZE = 5.0
HISTONE = ("broad_histone", "narrow_histone")
ACCESS = ("accessibility_dnase", "accessibility_atac")


def _boot_stat(vals, fn, n_boot=2000, seed=0):
    vals = list(vals)
    if not vals:
        return [float("nan")] * 3
    rng = np.random.default_rng(seed)
    est = fn(vals)
    bs = [fn([vals[i] for i in rng.integers(0, len(vals), len(vals))]) for _ in range(n_boot)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return [float(est), float(lo), float(hi)]


def _rms(ds):
    return float(math.sqrt(np.mean(np.square(ds)))) if len(ds) else float("nan")


def _group(diff):
    if diff & {"read_length", "run_type"}:
        return "dropped"
    if "antibody" in diff:
        return "antibody"
    if "donor" in diff:
        return "donor"
    return "neither"


# ----------------------------------------------------------------------------- score

def m_lr_signal_average(pred, obs, ctx, parent):
    """m_lr_signal with the 12 signal strata taken from the assay Average (ctx["eta"]) instead of
    replicate A: an independent stratifier, so A's noise cannot select the strata."""
    return C.m_lr_signal(pred, obs, ctx, ctx["eta"])


def _install_null(kind, seed):
    """Make common.load_track serve null rows: two independent draws of T = A + B."""
    real = C.load_track

    def load(row, chrom):
        mid = row.get("measurement_id", "")
        if not mid.startswith(NULL_PREFIX):
            return real(row, chrom)
        side = row["_null_side"]
        a, b = real(row["_null_a"], chrom), real(row["_null_b"], chrom)
        t = a.astype(np.float64) + b.astype(np.float64)
        own = a if side == "a" else b
        mu = t * (float(own.sum()) / t.sum()) if t.sum() > 0 else t
        rng = np.random.default_rng([seed, zlib.crc32(mid.encode()), zlib.crc32(chrom.encode())])
        if kind == "nb":
            mu = rng.gamma(NB_SIZE, np.maximum(mu, 1e-12) / NB_SIZE) * (mu > 0)
        return rng.poisson(mu).astype(np.float32)

    C.load_track = load


def _null_pairs(pairs):
    out = []
    for a, b in pairs:
        rows = []
        for side, r in (("a", a), ("b", b)):
            q = dict(r)
            q["measurement_id"] = f"{NULL_PREFIX}{side}:{a['measurement_id']}|{b['measurement_id']}"
            q.update({"_null_side": side, "_null_a": a, "_null_b": b})
            rows.append(q)
        out.append(tuple(rows))
    return out


def part_score(out, seed, strata, null):
    rows = C.load_rows()
    pairs = C.replicate_pairs(rows)
    if null != "none":
        _install_null(null, seed)
        pairs = _null_pairs(pairs)
    fn = C.m_lr_signal if strata == "own" else m_lr_signal_average
    res = C.score(L, pairs, fn, per_pair_fit=True, random="params", seed=seed)
    # the fitted log k of every held-out pair (the same fit the scorer used)
    _, held, _ = C.split_pairs(pairs)
    res["fitted_log_k"] = [L.fit([p], C.load_track, C._ctx_of, ("chr1",))["log_k"] for p in held]
    tag = f"score_{strata}_{null}_seed{seed}"
    (out / f"{tag}.json").write_text(json.dumps(C._jsonable(res)) + "\n")
    print(tag)
    print(C.report_table(res))


# ----------------------------------------------------------------------------- measure

def _z_logsd(a, b, ctx, lk):
    """log SD of the 2 kb (80-bin) residual of b against enriched a, minus the Poisson part."""
    v = np.asarray(ctx["valid"], bool)
    pred = L._enrich(a, L._background(a, ctx), math.exp(lk), v)
    pb, vb = L.blocks(pred, v, 80)
    ab, _ = L.blocks(a, v, 80)
    bb, _ = L.blocks(b, v, 80)
    pb, ab, bb = pb[vb], ab[vb], bb[vb]
    pb = pb * (bb.sum() / pb.sum())
    m = (pb >= 20) & (ab >= 20) & (bb > 0)
    if m.sum() < 100:
        return float("nan")
    r = np.log(bb[m] / pb[m])
    var = float(np.var(r)) - float(np.mean(1.0 / pb[m] + 1.0 / ab[m]))
    return float(math.sqrt(max(var, 0.0)))


def _loo_eta(row, chrom, valid):
    """The assay Average on `chrom` with `row`'s own rate removed when it is in the sum."""
    with h5py.File(str(C.PATHS["average"]), "r") as f:
        g = f[row["assay"]]
        n = int(g.attrs.get("n_cells", 1))
        mids = [m.decode() if isinstance(m, bytes) else str(m)
                for m in g.attrs.get("measurement_ids", [])]
        s = np.zeros(valid.shape[0], np.float64)
        v = g[chrom][: valid.shape[0]]
        s[: v.shape[0]] = v
    inside = row["measurement_id"] in mids
    if inside:
        depth = float(row["depth_reads"]) if row.get("depth_reads") else 0.0
        if depth <= 0 or n < 2:
            return None, inside
        x = C.load_track(row, chrom).astype(np.float64)[: valid.shape[0]]
        s[: x.shape[0]] -= x * (1e6 / depth)
        s = np.maximum(s, 0.0) / (n - 1)
    else:
        s = s / max(n, 1)
    return s * valid, inside


def part_measure(out):
    rows = C.load_rows()
    pairs = C.replicate_pairs(rows)
    chrom = "chr1"
    per_pair = []
    for a, b in pairs:
        ctx = C.load_ctx(chrom, b["assay"])
        xa, xb = C.load_track(a, chrom), C.load_track(b, chrom)
        lab = L.fit_logk([xa], [xb], [ctx], block=40)
        lba = L.fit_logk([xb], [xa], [ctx], block=40)
        d = 0.5 * (lab - lba)
        per_pair.append({"experiment": b["experiment"], "assay": b["assay"],
                         "assay_class": b["assay_class"], "in_eic": b["in_eic"],
                         "a": a["measurement_id"], "b": b["measurement_id"],
                         "logk_ab_1kb": lab, "logk_ba_1kb": lba, "d": d,
                         "logk_ab_25bp": L.fit_logk([xa], [xb], [ctx], block=1),
                         "z_logsd": _z_logsd(xa, xb, ctx, d),
                         "diff": [k for k in DIFF_KEYS if (a.get(k) or "") != (b.get(k) or "")]})
    by_exp = {}
    for p in per_pair:
        e = by_exp.setdefault(p["experiment"], {"d": [], "diff": set(), "in_eic": p["in_eic"]})
        e["d"].append(p["d"])
        e["diff"] |= set(p["diff"])
    spread = {}
    for scope in ("all", "train"):
        groups = {}
        for e in by_exp.values():
            if scope == "train" and e["in_eic"] != "train":
                continue
            groups.setdefault(_group(e["diff"]), []).append(_rms(e["d"]))
        spread[scope] = {k: {"n_experiments": len(v), "rms_d": _boot_stat(v, _rms, seed=1),
                             "per_experiment": v} for k, v in groups.items()}
    tr = [p for p in per_pair if p["in_eic"] == "train"]
    zs = [p["z_logsd"] for p in tr if np.isfinite(p["z_logsd"])]
    zstat = {"n_pairs": len(zs), "median": _boot_stat(zs, lambda s: float(np.median(s)), seed=2),
             "p10_p90": [float(np.percentile(zs, 10)), float(np.percentile(zs, 90))] if zs else None}
    lk25 = [p["logk_ab_25bp"] for p in tr]
    dtr = [p["d"] for p in tr]
    fit_stats = {"n_pairs": len(tr),
                 "logk_25bp_directional": {"median": float(np.median(lk25)),
                                           "p10": float(np.percentile(lk25, 10)),
                                           "p90": float(np.percentile(lk25, 90))},
                 "d_symmetric_1kb": {"median": float(np.median(dtr)), "rms": _rms(dtr),
                                     "p10": float(np.percentile(dtr, 10)),
                                     "p90": float(np.percentile(dtr, 90))}}

    base = [r for r in rows if not r.get("arm_knob") and r.get("unit") == "pooled"
            and r["in_eic"] == "train" and r["assay"] != C.CONTROL]
    between = []
    for r in base:
        ctx = C.load_ctx(chrom, r["assay"])
        if ctx["eta"] is None:
            continue
        eta, inside = _loo_eta(r, chrom, ctx["valid"].astype(np.float64))
        if eta is None or eta.sum() <= 0:
            continue
        lk = L.fit_logk([eta], [C.load_track(r, chrom)], [ctx], block=40)
        between.append({"experiment": r["experiment"], "assay": r["assay"],
                        "assay_class": r["assay_class"], "logk": lk, "in_average": inside})
    by_assay = {}
    for t in between:
        by_assay.setdefault(t["assay"], []).append(t)
    for ts in by_assay.values():
        mu = float(np.mean([t["logk"] for t in ts]))
        for t in ts:
            t["centred"] = t["logk"] - mu
            t["n_assay"] = len(ts)

    def pooled_sd(ts):
        ts = [t for t in ts if t["n_assay"] >= 2]
        if not ts:
            return float("nan")
        ss = sum(t["centred"] ** 2 for t in ts)
        dof = len(ts) - len({t["assay"] for t in ts})
        return float(math.sqrt(ss / max(dof, 1)))

    sel = {c: (c,) for c in sorted({t["assay_class"] for t in between})}
    sel.update({"histone": HISTONE, "accessibility": ACCESS,
                "all": tuple({t["assay_class"] for t in between})})
    sigma = {}
    for i, (name, cls) in enumerate(sel.items()):
        ts = [t for t in between if t["assay_class"] in cls]
        sigma[name] = {"n_tracks": sum(1 for t in ts if t["n_assay"] >= 2),
                       "n_assays": len({t["assay"] for t in ts if t["n_assay"] >= 2}),
                       "sigma": _boot_stat(ts, pooled_sd, seed=3 + i)}
    doc = {"chrom": chrom, "block_bins": 40, "groups": spread, "z": zstat, "fit": fit_stats,
           "sigma": sigma, "n_in_average": sum(t["in_average"] for t in between),
           "per_pair": per_pair, "between": between}
    (out / "measure.json").write_text(json.dumps(C._jsonable(doc)) + "\n")
    print(json.dumps(C._jsonable({k: doc[k] for k in ("z", "fit", "sigma", "n_in_average")}),
                     indent=1))
    print(json.dumps(C._jsonable({s: {k: {"n": v["n_experiments"], "rms_d": v["rms_d"]}
                                      for k, v in g.items()} for s, g in spread.items()})))


# ----------------------------------------------------------------------------- write

def _summ(r):
    keys = ("transform", "identity", "random", "gain_vs_identity", "gain_vs_random", "n_held",
            "metric", "verdict")
    out = {k: r.get(k) for k in keys}
    out["lr_rmse"] = {a: (r["metrics"][a] or {}).get("lr_rmse") for a in r["metrics"]}
    out["lr_by_stratum"] = {a: (r["metrics"][a] or {}).get("lr_by_stratum") for a in r["metrics"]}
    lk = r.get("fitted_log_k") or []
    out["fitted_log_k"] = ({"median": float(np.median(lk)), "rms": _rms(lk), "n": len(lk)}
                           if lk else None)
    return out


def _paired_diff(real, null, n_boot=2000, seed=7):
    """95% bootstrap over experiments of (real gain vs identity - null gain vs identity)."""
    r = {e["experiment"]: e["identity"] - e["transform"] for e in real["per_experiment"]}
    n = {e["experiment"]: e["identity"] - e["transform"] for e in null["per_experiment"]}
    ex = sorted(set(r) & set(n))
    return C._boot([r[e] - n[e] for e in ex], n_boot, seed)


def part_write(out, jobs, result_dir):
    res = json.loads((out / "score_own_none_seed0.json").read_text())
    meas = json.loads((out / "measure.json").read_text())
    sec = {}
    for tag in ("own_none_seed1", "average_none_seed0", "own_poisson_seed0", "own_nb_seed0"):
        f = out / f"score_{tag}.json"
        if f.exists():
            sec[tag] = json.loads(f.read_text())
    res["secondary"] = {k: _summ(v) for k, v in sec.items()}
    res["primary_fit"] = _summ(res)
    # Null rule, fixed before the null was scored: the evidence is void if the Poisson null's
    # gain vs identity has its 95% lower end above 0 and its mean is at least half the real gain.
    nul = sec.get("own_poisson_seed0")
    rule = None
    if nul is not None:
        gi, gn = res["gain_vs_identity"], nul["gain_vs_identity"]
        similar = bool(gn[1] > 0 and gn[0] >= 0.5 * gi[0])
        rule = {"real_gain": gi, "null_poisson_gain": gn,
                "null_nb_gain": sec.get("own_nb_seed0", {}).get("gain_vs_identity"),
                "real_minus_null_poisson": _paired_diff(res, nul),
                "null_similar": similar}
    res["null_control"] = rule
    g = meas["groups"]
    res["measured"] = {"groups": {s: {k: {kk: vv for kk, vv in v.items() if kk != "per_experiment"}
                                      for k, v in gg.items()} for s, gg in g.items()},
                       "z": meas["z"], "fit": meas["fit"], "sigma": meas["sigma"],
                       "n_in_average": meas["n_in_average"]}
    if rule and rule["null_similar"]:
        res["verdict"] = "not testable"
        res["note"] = ("pinned gains are above 0, but the Poisson null control (two draws of one "
                       "truth) shows a gain of similar size, so the pinned metric cannot tell the "
                       "mechanism from regression to the mean")
    parts = {"replicates": res}
    nei = g["all"]["neither"]
    rng = np.random.default_rng(5)
    for name in ("antibody", "donor"):
        st = g["all"].get(name, {"n_experiments": 0, "rms_d": [float("nan")] * 3,
                                 "per_experiment": []})
        exceeds = bool(np.isfinite(st["rms_d"][0]) and st["rms_d"][0] > nei["rms_d"][2])
        q = {"verdict": "not testable", "mode": "measured", "n_held": 0,
             "n_experiments": st["n_experiments"], "rms_d": st["rms_d"],
             "neither_rms_d": nei["rms_d"], "exceeds_neither_interval": exceeds,
             "gain_vs_identity": None, "gain_vs_random": None}
        a, n = np.array(st["per_experiment"]), np.array(nei["per_experiment"])
        if a.size and n.size:
            bs = [_rms(a[rng.integers(0, a.size, a.size)]) - _rms(n[rng.integers(0, n.size, n.size)])
                  for _ in range(2000)]
            lo, hi = np.percentile(bs, [2.5, 97.5])
            q["rms_d_minus_neither"] = [_rms(a) - _rms(n), float(lo), float(hi)]
        q["note"] = ("no transform is scored for this part; rms_d_minus_neither is RMS(d) of this "
                     "group minus the neither group (two-sample bootstrap over experiments)")
        parts[name] = q
    C.write_result(parts, "library", result_dir, jobs)
    print(C.report_table({"parts": parts}))
    print(json.dumps(C._jsonable({"null_control": rule, "secondary": res["secondary"],
                                  "primary_fit": res["primary_fit"]}), indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("score", "measure", "write"), required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--strata", choices=("own", "average"), default="own")
    ap.add_argument("--null", choices=("none", "poisson", "nb"), default="none")
    ap.add_argument("--jobs", default="")
    ap.add_argument("--result-dir", default=None)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.part == "score":
        part_score(out, a.seed, a.strata, a.null)
    elif a.part == "measure":
        part_measure(out)
    else:
        part_write(out, [j for j in a.jobs.split(",") if j], a.result_dir or out)


if __name__ == "__main__":
    main()
