"""Validate the read-length transform on real crop pairs (Solar only; data stay there).

    python tools/t412/covfx/validate_readlen.py --explore           # fit pairs only: form choice
    python tools/t412/covfx/validate_readlen.py --defaults          # fit default_params (train)
    python tools/t412/covfx/validate_readlen.py --out DIR           # held-out scoring, result.json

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


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--explore", action="store_true")
    ap.add_argument("--defaults", action="store_true")
    a = ap.parse_args(argv)
    rows = C.load_rows()
    if a.explore:
        explore(rows)
    elif a.defaults:
        defaults(rows)
    else:
        validate(rows, a.out)


if __name__ == "__main__":
    main()
