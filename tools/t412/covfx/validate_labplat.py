"""Validate the lab and platform transform (chunk C6) on Solar.

    python tools/t412/covfx/validate_labplat.py --out DIR [--list] [--dev] [--job ID ...]

Rows: histone (narrow, broad) pooled base rows (no arm_knob) of the `uniform` layer whose assay
has an Average, restricted to the (class, lab) cells with >= 5 training experiments. Part
`signal`: common.score_between with m_gc_curve, identity = the Average, random = swapped lab and
platform labels, fit on all training experiments (chr1), score on the val experiments (chr8,
chr21). --dev: a training-only split-half run of two transform forms (with and without the SNR
step), used to freeze the form before the held-out scoring. Also writes the direct checks of
the control pairs of cells C18 (platform only), C32 and C46 (null level).
"""
import argparse
import hashlib
import json
import sys
import time
import types
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from t412.covfx import common as C  # noqa: E402
from t412.covfx import labplat as L  # noqa: E402

HISTONE = ("narrow_histone", "broad_histone")
LAYER = None              # both layers; no experiment has a row in both
DIRECT_CELLS = ("C18", "C32", "C46")
SWAP = ("lab", "platform")
MAX_FIT = 100000          # every training experiment (no subsample)


def base_rows(rows, classes):
    with h5py.File(C.PATHS["average"], "r") as f:
        have = set(f.keys())
    return [r for r in rows if not r.get("arm_knob") and r.get("unit") == "pooled"
            and (LAYER is None or r.get("layer") == LAYER) and r.get("assay_class") in classes
            and r.get("assay") in have]


def eligible(rows):
    n = {}
    for r in rows:
        if r["in_eic"] == "train":
            n.setdefault((r["assay_class"], r["lab"]), set()).add(r["experiment"])
    ok = {k for k, v in n.items() if len(v) >= L.MIN_N}
    return [r for r in rows if (r["assay_class"], r["lab"]) in ok], n


def module_with(use_snr):
    return types.SimpleNamespace(
        NAME=L.NAME, apply=L.apply, random_params=L.random_params,
        fit=lambda pairs, load, ctx_of, chroms: L.fit(pairs, load, ctx_of, chroms,
                                                       use_snr=use_snr))


def direct_checks(rows, params):
    """Control pairs of the cells C18, C32, C46: m_gc_curve of B against A (identity) and of
    the transformed A (to B's lab and platform) against B, on chr8 + chr21, both directions."""
    out = {}
    ctrl = [r for r in rows if not r.get("arm_knob") and r.get("unit") == "pooled"
            and r.get("assay_class") == "control" and r.get("cell") in DIRECT_CELLS]
    for cell in DIRECT_CELLS:
        g = sorted([r for r in ctrl if r["cell"] == cell and r.get("layer") == LAYER],
                   key=lambda r: r["experiment"])
        if len(g) < 2:
            g = sorted([r for r in ctrl if r["cell"] == cell], key=lambda r: r["experiment"])
        exps = sorted({r["experiment"] for r in g})
        if len(exps) < 2:
            out[cell] = {"note": f"{len(exps)} experiment(s)"}
            continue
        a = next(r for r in g if r["experiment"] == exps[0])
        b = next(r for r in g if r["experiment"] == exps[1])
        ctxs = [C.load_ctx(c, a["assay"]) for c in ("chr8", "chr21")]
        cx = C._cat_ctx(ctxs)
        ta = [C.load_track(a, c) for c in ("chr8", "chr21")]
        tb = [C.load_track(b, c) for c in ("chr8", "chr21")]
        res = {"a": {k: a.get(k) for k in ("experiment", "lab", "platform", "donor", "in_eic")},
               "b": {k: b.get(k) for k in ("experiment", "lab", "platform", "donor", "in_eic")}}
        for name, (src, dst, xs, os_) in {"a_to_b": (a, b, ta, tb),
                                          "b_to_a": (b, a, tb, ta)}.items():
            x, o = np.concatenate(xs), np.concatenate(os_)
            p = np.concatenate([L.apply(xc, src, dst, ctx, params=params)
                                for xc, ctx in zip(xs, ctxs)])
            res[name] = {"identity": C.m_gc_curve(x, o, cx, x),
                         "transform": C.m_gc_curve(p, o, cx, x),
                         "top1_err_identity": C.metrics(x, o, cx)["top1_err"]}
        out[cell] = res
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--dev-form", type=int, nargs="*", default=[0, 1])
    ap.add_argument("--job", nargs="*", default=[])
    ap.add_argument("--n-random", type=int, default=20)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = C.load_rows()
    hist = base_rows(rows, HISTONE)
    sel, ntrain = eligible(hist)
    held = sorted({r["experiment"] for r in sel if r["in_eic"] == "val"})
    summary = {"n_histone_rows": len(hist), "n_selected_rows": len(sel),
               "n_train_exp": len({r["experiment"] for r in sel if r["in_eic"] == "train"}),
               "n_val_exp": len(held),
               "cells": {f"{k[0]} | {k[1]}": len(v) for k, v in sorted(ntrain.items())},
               "labs_selected": sorted({(r["assay_class"], r["lab"]) for r in sel}),
               "platforms": sorted({r["platform"] for r in sel})}
    print(json.dumps(summary, indent=1, default=str))
    if a.list:
        return 0

    if a.dev:
        train = [dict(r) for r in sel if r["in_eic"] == "train"]
        for r in train:
            h = int(hashlib.sha1(r["experiment"].encode()).hexdigest(), 16)
            r["in_eic"] = "val" if h % 2 else "train"
        dev = {}
        for use_snr in a.dev_form:
            t0 = time.time()
            res = C.score_between(module_with(bool(use_snr)), train, C.m_gc_curve, SWAP,
                                  n_random=a.n_random, max_fit=MAX_FIT)
            res.pop("per_experiment", None)
            dev[f"use_snr={use_snr}"] = res
            print(f"dev use_snr={use_snr}: n_fit {res['n_fit']} n_held {res['n_held']} "
                  f"T {res['transform']:.4f} I {res['identity']:.4f} R {res['random']:.4f} "
                  f"gi {res['gain_vs_identity']} gr {res['gain_vs_random']} "
                  f"top1 T {res['metrics']['transform']['top1_err']:.3f} "
                  f"I {res['metrics']['identity']['top1_err']:.3f} ({time.time() - t0:.0f} s)",
                  flush=True)
        tag = "".join(str(f) for f in a.dev_form)
        (out / f"dev_{tag}.json").write_text(json.dumps(C._jsonable(dev), indent=1))
        return 0

    use_snr = bool(L.default_params().get("use_snr", 0.0))
    fit_pairs = [(C.average_row(r["assay"]), r) for r in sel if r["in_eic"] == "train"]
    t0 = time.time()
    per_exp = L.fit_per_experiment(fit_pairs, C.load_track, C._ctx_of, ("chr1",), use_snr)
    params = L.aggregate(per_exp, use_snr)
    print(f"fit: {len(per_exp)} experiments, {time.time() - t0:.0f} s", flush=True)
    (out / "params.json").write_text(json.dumps({"params": params, "per_experiment": per_exp},
                                                indent=1))
    # score_between's own fit sees the same pairs (every train experiment, chr1): reuse it.
    mod = types.SimpleNamespace(NAME=L.NAME, apply=L.apply, random_params=L.random_params,
                                fit=lambda *args: params)
    res = C.score_between(mod, sel, C.m_gc_curve, SWAP, n_random=a.n_random, max_fit=MAX_FIT)
    res["fitted_params"] = params
    res["direct_checks"] = direct_checks(rows, params)
    C.write_result({"signal": res}, "labplat", out, a.job)
    print(C.report_table(json.loads((out / "result.json").read_text())))
    print(json.dumps(C._jsonable(res["direct_checks"]), indent=1))
    print("top1_err", {k: v["top1_err"] for k, v in res["metrics"].items() if v})
    return 0


if __name__ == "__main__":
    sys.exit(main())
