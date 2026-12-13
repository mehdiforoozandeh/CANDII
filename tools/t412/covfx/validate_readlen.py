"""Validate the read-length transform on real crop pairs (Solar only; data stay there).

    python tools/t412/covfx/validate_readlen.py --explore           # fit pairs only: form choice
    python tools/t412/covfx/validate_readlen.py --defaults          # fit default_params (train)
    python tools/t412/covfx/validate_readlen.py --out DIR           # held-out scoring, result.json
    python tools/t412/covfx/validate_readlen.py --null BASE --out DIR   # depth-matched null

Parts: crop36 and crop50 (parent -> crop view), pinned metric m_lr_rmse, identity = parent
unchanged, random = params. `--explore` and `--defaults` open in_eic = train pairs only.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from t412.covfx import common as C          # noqa: E402
from t412.covfx import readlen as R         # noqa: E402

PARTS = {"crop36": "36", "crop50": "50"}


def part_pairs(rows):
    return {k: C.knob_pairs(rows, "crop", v) for k, v in PARTS.items()}


def train_pairs(rows):
    out = []
    for prs in part_pairs(rows).values():
        out += [p for p in prs if p[1]["in_eic"] == "train"]
    return out


def explore(rows):
    """Leave-one-experiment-out over the train crop pairs: fit on chr1 of the other experiments,
    score m_lr_rmse on chr8+chr21 of the left-out pairs, per h form and estimator."""
    tp = train_pairs(rows)
    print(f"train crop pairs {len(tp)}, experiments {len({p[1]['experiment'] for p in tp})}")
    cache = {}
    for est in ("sum", "binlr"):
        cache[est] = R.pair_logratios(tp, C.load_track, C._ctx_of, ("chr1",), est)
    # per-pair stratum effects (relative to stratum 0), sum estimator, all three chromosomes
    allc = R.pair_logratios(tp, C.load_track, C._ctx_of, ("chr1", "chr8", "chr21"), "sum")
    for e, rt, lf, lt, y in allc:
        print(f"pair {e} {rt} {lf:.0f}->{lt:.0f} abs0 {y[0]:+.3f} rel " +
              " ".join(f"{v:+.2f}" for v in (y - y[0])))
    scored = {}
    for (rf, rt_row) in tp:
        cs = ("chr8", "chr21")
        ctx = C._cat_ctx([C._ctx_of(rt_row, c) for c in cs])
        xs = [C.load_track(rf, c) for c in cs]
        o = np.concatenate([C.load_track(rt_row, c) for c in cs])
        scored[(rt_row["measurement_id"])] = (rf, rt_row, xs, o, ctx,
                                              [C._ctx_of(rt_row, c) for c in cs])
    res = {}
    for est in ("sum", "binlr"):
        for form in R.H_FORMS:
            vals, idv = [], []
            for mid, (rf, rt_row, xs, o, ctx, ctxs) in scored.items():
                e = rt_row["experiment"]
                recs = [r for r in cache[est] if r[0] != e]
                prm = R.fit_from_logratios(recs, form=form, n_boot=0)
                old = R.H_FORM
                R.H_FORM = form
                pred = np.concatenate([R.apply(x, rf, rt_row, c, params=prm)
                                       for x, c in zip(xs, ctxs)])
                R.H_FORM = old
                x = np.concatenate(xs)
                vals.append(C.m_lr_rmse(pred, o, ctx, x))
                idv.append(C.m_lr_rmse(x, o, ctx, x))
            vals, idv = np.array(vals), np.array(idv)
            se = np.array([R.run_type(scored[m][1]) == "se" for m in scored])
            res[(est, form)] = (vals.mean(), vals[se].mean(), idv.mean(), idv[se].mean())
            print(f"loeo est={est} form={form}: transform all {vals.mean():.4f} se "
                  f"{vals[se].mean():.4f} | identity all {idv.mean():.4f} se {idv[se].mean():.4f}")
    best = min(res, key=lambda k: res[k][0])
    print(f"best (lowest mean LOEO m_lr_rmse, all train pairs): {best}")


def defaults(rows):
    tp = train_pairs(rows)
    prm = R.fit(tp, C.load_track, C._ctx_of, ("chr1",))
    print(json.dumps({k: round(v, 3) for k, v in prm.items()}))


def validate(rows, out):
    job = os.environ.get("SLURM_JOB_ID", "")
    result = {}
    for k, prs in part_pairs(rows).items():
        r = C.score(R, prs, C.m_lr_rmse)
        result[k] = r
        print(k, "per experiment:", json.dumps(r["per_experiment"]))
    C.write_result(result, "readlen", out, [job] if job else [])
    doc = json.loads((Path(out) / "result.json").read_text())
    print(C.report_table(doc))
    print("verdict", doc["verdict"], "seconds_per_pair", doc["seconds_per_pair"])


def _boot_lmh(d, n_boot=2000, seed=0):
    """[lo, med, hi]: 2.5%, 50% and 97.5% points of the bootstrap mean over experiments."""
    d = np.asarray(d, np.float64)
    rng = np.random.default_rng(seed)
    means = d[rng.integers(0, d.size, (n_boot, d.size))].mean(1)
    return [float(v) for v in np.percentile(means, [2.5, 50, 97.5])]


def depth_null(rows, base, out, n_null=20, seed=0):
    """Depth-matched null (post-hoc control, C4b). For each held-out pair, binomially thin the
    parent (score chromosomes) with p = view total / parent total over valid bins, so the
    null has the view's depth and no per-stratum change. Score it with the pinned m_lr_rmse
    (mean over `n_null` draws) and report the transform's gain over it per part. The fit and
    the transform arm repeat `common.score` exactly (val mode, seed 0, chr1 fit). `base` is the
    committed result.json; its pinned numbers and verdict are copied unchanged."""
    doc = json.loads(Path(base).read_text())
    job = os.environ.get("SLURM_JOB_ID", "")
    gains, detail = {}, {}
    cs = ("chr8", "chr21")
    for k, prs in part_pairs(rows).items():
        fit, held, mode = C.split_pairs(prs)
        assert mode == "val", mode
        sel = C._select_fit(fit, 60, np.random.default_rng(seed))
        prm = R.fit(sel, C.load_track, C._ctx_of, ("chr1",))
        per = {}
        for i, (rf, rt) in enumerate(held):
            ctxs = [C._ctx_of(rt, c) for c in cs]
            xs = [C.load_track(rf, c) for c in cs]
            cx = C._cat_ctx(ctxs)
            x = np.concatenate(xs).astype(np.float64)
            o = np.concatenate([C.load_track(rt, c) for c in cs]).astype(np.float64)
            pt = np.concatenate([np.asarray(R.apply(xc.copy(), rf, rt, c, rng=None, params=prm),
                                            np.float64) for xc, c in zip(xs, ctxs)])
            v = cx["valid"]
            p = float(o[v].sum() / x[v].sum())
            pc = min(p, 1.0)
            xi = np.asarray(x, np.int64)
            nv, strata = [], []
            for d in range(n_null):
                g = np.random.default_rng([seed, i, d])
                nul = g.binomial(xi, pc).astype(np.float64) if pc < 1 else x
                nv.append(C.m_lr_rmse(nul, o, cx, x))
                if d == 0:
                    lr = np.log((C._cpm(nul, v) + C.PSEUDO) / (C._cpm(o, v) + C.PSEUDO))
                    strata = C._strata_rmse(lr, cx["mapcls"][v].astype(np.int64), C.N_MAP)[1]
            e = rt["experiment"]
            per.setdefault(e, []).append({
                "transform": C.m_lr_rmse(pt, o, cx, x), "identity": C.m_lr_rmse(x, o, cx, x),
                "null": float(np.mean(nv)), "null_draw_sd": float(np.std(nv, ddof=1)),
                "p": p, "null_lr_by_stratum_draw0": [float(s) for s in strata]})
        rows_e = []
        for e in sorted(per):
            r = {a: float(np.mean([q[a] for q in per[e]]))
                 for a in ("transform", "identity", "null", "null_draw_sd", "p")}
            r["experiment"] = e
            r["null_lr_by_stratum_draw0"] = per[e][0]["null_lr_by_stratum_draw0"]
            rows_e.append(r)
        t = np.array([r["transform"] for r in rows_e])
        nl = np.array([r["null"] for r in rows_e])
        ident = np.array([r["identity"] for r in rows_e])
        gains[k] = _boot_lmh(nl - t, seed=seed)
        detail[k] = {"n_held": len(rows_e), "null": float(nl.mean()),
                     "transform": float(t.mean()), "identity": float(ident.mean()),
                     "null_minus_identity": _boot_lmh(nl - ident, seed=seed + 1),
                     "n_better_than_null": int((t < nl).sum()), "per_experiment": rows_e}
        print(k, json.dumps(detail[k]["per_experiment"]))
        print(k, "gain_vs_depth_null [lo,med,hi]", gains[k])
    doc["gain_vs_depth_null"] = gains
    doc["depth_null"] = {"format": "gain triples are [lo, med, hi] of the bootstrap mean "
                         "over held-out experiments of (null - transform), 2000 draws",
                         "n_null_draws": n_null, "metric": "m_lr_rmse",
                         "null": "parent binomially thinned to the view's valid-bin total on "
                                 "chr8+chr21 (p capped at 1)",
                         "slurm_job_id": job, "parts": detail}
    if job and job not in doc["slurm_job_ids"]:
        doc["slurm_job_ids"].append(job)
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "result.json").write_text(json.dumps(doc, indent=1) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--explore", action="store_true")
    ap.add_argument("--defaults", action="store_true")
    ap.add_argument("--null", help="committed result.json: run the depth-matched null")
    a = ap.parse_args(argv)
    rows = C.load_rows()
    if a.null:
        depth_null(rows, a.null, a.out)
    elif a.explore:
        explore(rows)
    elif a.defaults:
        defaults(rows)
    else:
        validate(rows, a.out)


if __name__ == "__main__":
    main()
