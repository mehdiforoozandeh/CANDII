"""Validate the MAPQ transform (t412 covfx C3) on real base -> mapq-0 view pairs. Runs on Solar.

    validate_mapq.py --out DIR [--job ID]   held-out score (pinned: m_lr_rmse, mode val), writes
                                            DIR/result.json and prints the validation table
    validate_mapq.py --dev --out DIR        form choice on train pairs only: half of the train
                                            experiments play the held-out role (no val row read)
    validate_mapq.py --dev-drawn --out DIR  train-only check of the drawn path (rng given): least
                                            squares vs k-scaled parameters vs identity
    validate_mapq.py --depth-null --out DIR held-out (val) pairs: the committed transform vs a
                                            depth-matched null (base drawn as Poisson at the
                                            rate scaled to the MAPQ-0 view's total); writes
                                            DIR/depth_null.json (not a pinned part)
    validate_mapq.py --fit-all --out DIR    the fit `common.score` makes (at most 60 train experiments,
                                            seed 0, chr1); writes DIR/params.json
"""
import argparse
import json
import os
import sys
import types
from pathlib import Path

import numpy as np

from t412.covfx import common as C
from t412.covfx import mapq as M


def _pairs(rows):
    return C.knob_pairs(rows, "mapq", "0")


def _mult_only():
    """Form "rate": the generator's version-4 form, x0 = x / kept_s (c_s = 0, b_s = ratio of
    stratum means)."""
    def fit(pairs, load, ctx_of, chroms):
        p = M.fit(pairs, load, ctx_of, chroms)
        q = {}
        stats = {}
        for a, b in pairs:
            if M._thr(a) == 0:
                a, b = b, a
            for ch in chroms:
                ctx = ctx_of(b, ch)
                v = ctx["valid"]
                x, o = load(a, ch)[v].astype(np.float64), load(b, ch)[v].astype(np.float64)
                s = ctx["mapcls"][v].astype(np.int64)
                for k in (a.get("assay_class", ""), "all"):
                    st = stats.setdefault(k, np.zeros((M.N_MAP, 2)))
                    st[:, 0] += np.bincount(s, x, M.N_MAP)[:M.N_MAP]
                    st[:, 1] += np.bincount(s, o, M.N_MAP)[:M.N_MAP]
        for k in M.CLASSES:
            st = stats.get(k, stats["all"])
            for s in range(M.N_MAP):
                q[f"{k}.b.{s}"] = float(max(st[s, 1] / max(st[s, 0], 1e-12), 1.0))
                q[f"{k}.c.{s}"] = 0.0
                q[f"{k}.r.{s}"] = p[f"{k}.r.{s}"]
        return q
    return types.SimpleNamespace(fit=fit, apply=M.apply, random_params=M.random_params)


def _ols_only():
    """Form "local + uniform", least squares only (no calibration step)."""
    def fit(pairs, load, ctx_of, chroms):
        keep = M.CAL_PASSES
        M.CAL_PASSES = 0
        try:
            return M.fit(pairs, load, ctx_of, chroms)
        finally:
            M.CAL_PASSES = keep
    return types.SimpleNamespace(fit=fit, apply=M.apply, random_params=M.random_params)


def _calibrated_as_ls(p):
    """Parameters whose b, c are the k-scaled values (what the drawn path would use if k were
    folded in), with k = 1."""
    q = dict(p)
    for k in M.CLASSES:
        b, c = M._coef(p, k, expected=True)
        for s in range(M.N_MAP):
            q[f"{k}.b.{s}"], q[f"{k}.c.{s}"], q[f"{k}.k.{s}"] = float(b[s]), float(c[s]), 1.0
    return q


def _dev_split(train):
    exps = sorted({p[1]["experiment"] for p in train})
    dev = set(np.random.default_rng(7).permutation(exps)[:20].tolist())
    return [p for p in train if p[1]["experiment"] not in dev], \
        [p for p in train if p[1]["experiment"] in dev]


def dev_drawn(train, out, n_seeds=2):
    fit_pairs, dev = _dev_split(train)
    sel = C._select_fit(fit_pairs, 30, np.random.default_rng(0))
    prm = M.fit(sel, C.load_track, C._ctx_of, ("chr1",))
    arms = {"drawn_least_squares": prm, "drawn_k_scaled": _calibrated_as_ls(prm)}
    per = {a: [] for a in ["identity", "expected_k"] + [f"{a}_seed{i}" for a in arms
                                                          for i in range(n_seeds)]}
    zf = {a: [] for a in per}
    for j, (rf, rt) in enumerate(dev):
        ctxs = [C._ctx_of(rt, ch) for ch in ("chr8", "chr21")]
        xs = [C.load_track(rf, ch) for ch in ("chr8", "chr21")]
        o = np.concatenate([C.load_track(rt, ch) for ch in ("chr8", "chr21")])
        cx = C._cat_ctx(ctxs)
        x = np.concatenate(xs)
        preds = {"identity": x,
                 "expected_k": np.concatenate([M.apply(a, rf, rt, c, params=prm)
                                               for a, c in zip(xs, ctxs)])}
        for a, p in arms.items():
            for i in range(n_seeds):
                rng = np.random.default_rng([i, j])
                preds[f"{a}_seed{i}"] = np.concatenate(
                    [M.apply(xa, rf, rt, c, rng=rng, params=p) for xa, c in zip(xs, ctxs)])
        for a, pr in preds.items():
            per[a].append(C.m_lr_rmse(np.asarray(pr, np.float64), o, cx, x))
            zf[a].append(C.metrics(np.asarray(pr, np.float64), o, cx)["zero_frac_err"])
    res = {"n_dev": len({p[1]["experiment"] for p in dev}), "n_fit": len({p[1]["experiment"] for p in sel}),
           "metric": "m_lr_rmse", "arms": {}}
    ident = np.array(per["identity"])
    for a in per:
        v = np.array(per[a])
        res["arms"][a] = {"mean": float(v.mean()), "gain_vs_identity": C._boot(ident - v, 2000, 0),
                          "zero_frac_err": float(np.mean(zf[a]))}
        print(f"[drawn] {a}: m_lr_rmse {v.mean():.4f} gain_id {res['arms'][a]['gain_vs_identity']} "
              f"zero_frac_err {np.mean(zf[a]):.4f}", flush=True)
    (out / "dev_drawn.json").write_text(json.dumps(C._jsonable(res), indent=1) + "\n")


def depth_null(pairs, out, n_seeds=3):
    """Per held-out experiment, on chr8 + chr21 with the pinned metric: the transform (expected
    path, committed default_params, = the scored fit), the drawn transform (least squares, one
    draw per seed), identity, and two depth-matched nulls with scale = T_o / T_x (T = total over
    valid bins; no per-stratum change): `depth_null_add` = x + Poisson((scale - 1) x), i.e. the
    base reads plus added reads in proportion to the local rate (the same noise structure as the
    drawn transform); `depth_null_redraw` = Poisson(scale x). A deterministic x * scale equals
    identity under the CPM metric. Gains are [mean, lo, hi], 95% bootstrap over experiments."""
    held = [p for p in pairs if p[1]["in_eic"] == "val"]
    prm = M.default_params()
    rows = {}
    for j, (rf, rt) in enumerate(held):
        ctxs = [C._ctx_of(rt, ch) for ch in ("chr8", "chr21")]
        xs = [C.load_track(rf, ch) for ch in ("chr8", "chr21")]
        cx = C._cat_ctx(ctxs)
        x = np.concatenate(xs).astype(np.float64)
        o = np.concatenate([C.load_track(rt, ch) for ch in ("chr8", "chr21")]).astype(np.float64)
        v = cx["valid"]
        scale = o[v].sum() / x[v].sum()
        m = {"identity": C.m_lr_rmse(x, o, cx, x),
             "transform": C.m_lr_rmse(np.concatenate(
                 [M.apply(a, rf, rt, c, params=prm) for a, c in zip(xs, ctxs)]).astype(np.float64),
                 o, cx, x)}
        nulls, redraw, drawn = [], [], []
        xi = np.maximum(np.rint(x), 0)
        for i in range(n_seeds):
            rng = np.random.default_rng([100 + i, j])
            nulls.append(C.m_lr_rmse(xi + rng.poisson(x * max(scale - 1.0, 0.0)), o, cx, x))
            redraw.append(C.m_lr_rmse(rng.poisson(x * scale).astype(np.float64), o, cx, x))
            drawn.append(C.m_lr_rmse(np.concatenate(
                [M.apply(a, rf, rt, c, rng=rng, params=prm) for a, c in zip(xs, ctxs)]
            ).astype(np.float64), o, cx, x))
        m["depth_null"], m["drawn_least_squares"] = float(np.mean(nulls)), float(np.mean(drawn))
        m["depth_null_redraw"] = float(np.mean(redraw))
        m["depth_null_seed_sd"] = float(np.std(nulls))
        m["scale"] = float(scale)
        e = rt["experiment"]
        rows.setdefault(e, []).append(m)
    keys = ("identity", "transform", "drawn_least_squares", "depth_null", "depth_null_redraw",
            "depth_null_seed_sd", "scale")
    per = {e: {k: float(np.mean([r[k] for r in rs])) for k in keys} for e, rs in rows.items()}
    a = {k: np.array([per[e][k] for e in sorted(per)]) for k in keys}
    res = {"n_held": len(per), "metric": "m_lr_rmse", "n_seeds": n_seeds,
           "means": {k: float(a[k].mean()) for k in keys},
           "gain_transform_vs_depth_null": C._boot(a["depth_null"] - a["transform"], 2000, 0),
           "gain_drawn_vs_depth_null": C._boot(a["depth_null"] - a["drawn_least_squares"], 2000, 1),
           "gain_depth_null_vs_identity": C._boot(a["identity"] - a["depth_null"], 2000, 2),
           "gain_transform_vs_depth_null_redraw": C._boot(a["depth_null_redraw"] - a["transform"],
                                                          2000, 3),
           "gain_drawn_vs_depth_null_redraw": C._boot(a["depth_null_redraw"]
                                                      - a["drawn_least_squares"], 2000, 4),
           "null_definition": "depth_null = x + Poisson((T_o/T_x - 1) x); depth_null_redraw = "
                              "Poisson((T_o/T_x) x); T over valid bins of chr8+chr21",
           "per_experiment": per}
    (out / "depth_null.json").write_text(json.dumps(C._jsonable(res), indent=1) + "\n")
    print(json.dumps(C._jsonable({k: res[k] for k in res if k != "per_experiment"})), flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--job", default=os.environ.get("SLURM_JOB_ID", ""))
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--fit-all", action="store_true")
    ap.add_argument("--dev-drawn", action="store_true")
    ap.add_argument("--depth-null", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = C.load_rows()
    pairs = _pairs(rows)
    train = [p for p in pairs if p[1]["in_eic"] == "train"]
    print(f"mapq0 pairs: {len(pairs)}; train {len(train)}; "
          f"val experiments {len({p[1]['experiment'] for p in pairs if p[1]['in_eic'] == 'val'})}",
          flush=True)

    if a.depth_null:
        depth_null(pairs, out)
        return 0

    if a.fit_all:
        sel = C._select_fit(train, 60, np.random.default_rng(0))
        prm = M.fit(sel, C.load_track, C._ctx_of, ("chr1",))
        (out / "params.json").write_text(json.dumps(prm, indent=1, sort_keys=True) + "\n")
        dflt = M.default_params()
        diff = max(abs(prm[k] - dflt[k]) for k in prm)
        print(f"fit-all: max |fit - committed default_params| = {diff:.2e}", flush=True)
        if a.dev_drawn:
            dev_drawn(train, out)
        if not a.dev:
            return 0

    if a.dev:
        exps = sorted({p[1]["experiment"] for p in train})
        rng = np.random.default_rng(7)
        dev = set(rng.permutation(exps)[:20].tolist())
        dpairs = []
        for f, t in train:
            if t["experiment"] in dev:
                t = dict(t, in_eic="val")
            dpairs.append((f, t))
        res = {}
        for name, mod in (("rate", _mult_only()), ("local_uniform_ols", _ols_only()),
                          ("local_uniform_calibrated", M)):
            r = C.score(mod, dpairs, C.m_lr_rmse, n_random=2, n_boot=1000, max_fit=30)
            res[name] = r
            print(f"[dev] {name}: transform {r['transform']:.4f} identity {r['identity']:.4f} "
                  f"random {r['random']:.4f} gain_id {r['gain_vs_identity']} "
                  f"strata {[None if v is None else round(v, 3) for v in r['metrics']['transform']['lr_by_stratum']]}",
                  flush=True)
        (out / "dev.json").write_text(json.dumps(C._jsonable(
            {k: {f: v[f] for f in ("transform", "identity", "random", "gain_vs_identity",
                                   "n_held", "n_fit", "metrics")} for k, v in res.items()}),
            indent=1) + "\n")
        return 0

    part = C.score(M, pairs, C.m_lr_rmse)
    result = {"mapq0": part,
              "pipeline": {"verdict": "not testable", "mode": "none", "n_held": 0,
                           "note": "no pair isolates pipeline_id; label only"},
              "pipeline_version": {"verdict": "not testable", "mode": "none", "n_held": 0,
                                   "note": "no pair isolates pipeline_version_id; label only"}}
    jobs = [j for j in a.job.split(",") if j]
    C.write_result(result, "mapq", out, jobs)
    print(C.report_table({"parts": result}))
    print(f"seconds_fit {part['seconds_fit']:.1f} seconds_per_pair {part['seconds_per_pair']:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
