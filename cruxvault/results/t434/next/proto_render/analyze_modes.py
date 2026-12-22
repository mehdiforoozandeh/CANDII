"""Tables of the rendering-modes follow-up (PREREG_MODES.md). Reads rows_modes.tsv(.gz) in this
folder; writes tables_modes.md and numbers_modes.json. Run: python analyze_modes.py"""
from __future__ import annotations

import importlib.util
import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("pr_analyze", HERE / "analyze.py")
A = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A)

SEEDS = ("seed0", "seed1", "seed2")
CLASSES = A.CLASSES
VARIANTS = ("exp", "exp_pois", "nocap", "nocap_exp", "ctl_pred", "ctl_none", "nodedup", "corrected",
            "seedmean", "seedmean_exp")
TEXT = {"v2": "recipe v2 (score of the mean)", "exp": "expectation over the NB",
        "exp_pois": "expectation, Poisson noise only", "nocap": "no tag cap",
        "nocap_exp": "no tag cap, expectation", "ctl_pred": "predicted control",
        "ctl_none": "no control", "nodedup": "no deduplication step",
        "corrected": "corrected processing", "seedmean": "mean of the seeds' signals",
        "seedmean_exp": "mean of the seeds' expectation signals"}
BLEND = {"none": "model alone", "ridge5": "blend, model share 0.25"}


def gmean(v):
    v = [x for x in v if x > 0 and not math.isnan(x)]
    return math.exp(statistics.mean(math.log(x) for x in v)) if v else float("nan")


def main() -> int:
    rows = A.read_tsv(HERE / "rows_modes.tsv")
    ix = {(r["track"], r["source"], r["blend"], r["variant"]): r for r in rows}
    tracks = sorted({r["track"] for r in rows})
    info = {r["track"]: r for r in rows}
    of = lambda c: [t for t in tracks if c == "all" or A.klass(info[t]) == c]  # noqa: E731
    f = A.f
    md, N = [], {"n": len(tracks)}

    def entry(src, b, v, cls):
        return {t: A.meas(ix[(t, src, b, v)]) for t in of(cls) if (t, src, b, v) in ix}

    floors = {}
    for b in BLEND:
        for cls in CLASSES:
            v = [A.compare(entry(s, b, "v2", cls), entry("ens", b, "v2", cls))["primary"] for s in SEEDS]
            floors[(b, cls)] = A.floor2(v)

    # ---- 1. count against signal
    md.append("## M1. Count space against signal space (recipe v2 cores, 45 validation experiments)\n")
    md.append("Geometric mean over the experiments of the group. Count space: the core's count mean "
              "at the recorded processing (no tag cap) against the experiment's own count table. "
              "Signal space: recipe v2 against the official signal track.\n")
    r1 = []
    for b in BLEND:
        for src in ("ens",) + SEEDS:
            for cls in CLASSES:
                rr = [ix[(t, src, b, "v2")] for t in of(cls)]
                if not rr:
                    continue
                g = lambda k: gmean([float(r[k]) for r in rr])  # noqa: E731
                sig_mean = gmean([float(r["sx"]) / float(r["sy"]) for r in rr])
                sig_top = [float(r["x_top"]) / float(r["y_top"]) for r in rr]
                r1.append([BLEND[b], src, cls, len(rr), f(g("cnt_ratio_mean"), 2, False),
                           f(g("cnt_ratio_top1"), 2, False), f(g("cnt_calib_top1"), 2, False),
                           f(sig_mean, 2, False), f(gmean(sig_top), 2, False),
                           f(min(sig_top), 2, False), f(max(sig_top), 2, False)])
    md.append(A.table(["rendering", "source", "group", "n", "count: whole track",
                       "count: top 1 %", "count: model / data at the model's top 1 %",
                       "signal: whole track", "signal: top 1 %", "signal top 1 %: min", "max"], r1))
    N["m1"] = r1
    sz = [float(ix[(t, "ens", "none", "v2")]["size_median"]) for t in tracks]
    md.append(f"NB size of the 3-seed-mean core, median per experiment: median "
              f"{statistics.median(sz):.3f}, range {min(sz):.3f} to {max(sz):.3f}.\n")
    N["size"] = [min(sz), statistics.median(sz), max(sz)]

    # ---- 2. every variant against v2
    md.append("## M2. Every rendering variant against recipe v2\n")
    md.append("Primary = mean log(mse of the variant / mse of recipe v2), same source and blend. "
              "Signal ratios: geometric mean of rendered / measured.\n")
    r2 = []
    for b in ("ridge5", "none"):
        for v in ("v2",) + VARIANTS:
            for cls in CLASSES:
                ens = entry("ens", b, v, cls)
                ref = entry("ens", b, "v2", cls)
                if not ens:
                    continue
                c = A.compare(ens, ref)
                per = [A.compare(entry(s, b, v, cls), entry(s, b, "v2", cls))["primary"] for s in SEEDS]
                per = [x for x in per if not math.isnan(x)]
                fl = A.fmax(floors[(b, cls)], A.floor2(per)) if len(per) == 3 else floors[(b, cls)]
                tr = sorted(ens)
                top = gmean([float(ix[(t, "ens", b, v)]["x_top"]) / float(ix[(t, "ens", b, v)]["y_top"]) for t in tr])
                whole = gmean([float(ix[(t, "ens", b, v)]["sx"]) / float(ix[(t, "ens", b, v)]["sy"]) for t in tr])
                r2.append([BLEND[b], TEXT[v], cls, c["n"]]
                          + ([f(x) for x in per] if len(per) == 3 else ["n/a"] * 3)
                          + [f(c["primary"]), f(fl, 3, False),
                             "reference" if v == "v2" else A.verdict(c["primary"], fl),
                             f(c["d_r"], 4), f(c["matched"]), f"{c['better']} of {c['n']}",
                             f(top, 2, False), f(whole, 2, False)])
    md.append(A.table(["rendering", "variant", "group", "n", "seed 0", "seed 1", "seed 2",
                       "3-seed mean", "noise floor", "verdict", "d_r", "matched",
                       "experiments better", "signal: top 1 %", "signal: whole track"], r2))
    N["m2"] = r2

    # ---- 3. Jensen gap
    md.append("## M3. Jensen gap: expectation against the score of the mean, same core\n")
    r3 = []
    for b in BLEND:
        for v in ("exp", "exp_pois", "seedmean", "seedmean_exp"):
            for cls in CLASSES:
                tr = [t for t in of(cls) if (t, "ens", b, v) in ix]
                if not tr:
                    continue
                gt = gmean([float(ix[(t, "ens", b, v)]["x_top"]) / float(ix[(t, "ens", b, "v2")]["x_top"]) for t in tr])
                gw = gmean([float(ix[(t, "ens", b, v)]["sx"]) / float(ix[(t, "ens", b, "v2")]["sx"]) for t in tr])
                r3.append([BLEND[b], TEXT[v], cls, len(tr), f(gt, 3, False), f(gw, 3, False)])
    md.append(A.table(["rendering", "variant", "group", "n", "top 1 %: variant / recipe v2",
                       "whole track: variant / recipe v2"], r3))
    N["m3"] = r3
    err = [float(r["exp_err_max"]) for r in rows if r.get("exp_err_max")]
    nu = [int(r["n_unique"]) for r in rows if r.get("n_unique")]
    md.append(f"Rounding of the expectation: largest relative error on the samples {max(err):.4f} "
              f"(median {statistics.median(err):.4f}); distinct (mu, lambda, size) triples per "
              f"render: median {int(statistics.median(nu))}.\n")
    (HERE / "tables_modes.md").write_text("\n".join(md), encoding="utf-8")
    (HERE / "numbers_modes.json").write_text(json.dumps(N, indent=1) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
