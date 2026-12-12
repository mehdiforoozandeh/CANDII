"""Choose MIN_REAL, the real training pairs a (key, class, run type) stratum needs before the
covariate-effect check scores synthetic pairs in it (t412 plan v6, D35; chunk C13t). Laptop, no
data: reads the per-pair values of the real reference (C15, `../t412_qc2_effects/pair_values.tsv`)
and the run type of every real pair (`../t412_v6_r4/diag_v6_r4/real_pair_meta.tsv`).

For every stratum with at least 3 held-out (val) pairs and each n from 3 to its training count,
draw B subsets of n training pairs without replacement, build the 5-95 % ranges from the subset
(`qc2_effects.stratum_stats`), and score the val pairs as if synthetic (`score_stratum`). The
curve is the pass rate at n: mean over draws, then over the strata with at least n training
pairs (every stratum is also reported). MIN_REAL is the smallest n at which every larger n keeps
the curve at or above 0.90 (D30).

    python min_real_curve.py      # writes min_real_curve.tsv, min_real_curve.json
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "tools"))
from t412 import qc2_effects as QE  # noqa: E402

B, TARGET, SEED = 200, 0.90, 0


def load():
    rt = {}
    with open(HERE.parent / "t412_v6_r4/diag_v6_r4/real_pair_meta.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rt[r["view"]] = r["p_run_type"] or "unknown"
    g = defaultdict(lambda: {"train": [], "val": []})
    with open(HERE.parent / "t412_qc2_effects/pair_values.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = {s: float(r[s]) for s in QE.STATS}
            g[(r["key"], r["assay_class"], rt[r["view"]])][r["split"]].append(d)
    return g


def main():
    g = load()
    rng = np.random.default_rng(SEED)
    strata = {k: v for k, v in sorted(g.items()) if len(v["val"]) >= QE.MIN_PAIRS}
    rows, per = [], {}
    for (key, cls, rt), v in strata.items():
        tr = v["train"]
        for n in range(3, len(tr) + 1):
            ok = 0
            for _ in range(B if n < len(tr) else 1):
                idx = rng.choice(len(tr), n, replace=False)
                r = {"stats": QE.stratum_stats([tr[i] for i in idx], rng, n_boot=1)}
                ok += QE.score_stratum(r, v["val"])["status"] == "pass"
            rate = ok / (B if n < len(tr) else 1)
            per[(key, cls, rt, n)] = rate
            rows.append((key, cls, rt, len(tr), len(v["val"]), n, rate))
    nmax = max(len(v["train"]) for v in strata.values())
    curve = []
    for n in range(3, nmax + 1):
        rs = [per[(k, c, t, n)] for (k, c, t) in strata if (k, c, t, n) in per]
        curve.append((n, len(rs), float(np.mean(rs))))
    ok_from = None
    for n, m, r in reversed(curve):
        if r < TARGET:
            break
        ok_from = n
    with open(HERE / "min_real_curve.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("key", "assay_class", "run_type", "n_train", "n_val", "n", "pass_rate"))
        w.writerows((*r[:6], f"{r[6]:.3f}") for r in rows)
    doc = {"draws": B, "target": TARGET, "seed": SEED,
           "strata": [f"{k}/{c}/{t} (train {len(v['train'])}, val {len(v['val'])})"
                      for (k, c, t), v in strata.items()],
           "curve": [{"n": n, "n_strata": m, "pass_rate": round(r, 4)} for n, m, r in curve],
           "min_real": ok_from}
    (HERE / "min_real_curve.json").write_text(json.dumps(doc, indent=1) + "\n")
    for n, m, r in curve:
        if n <= 25 or n % 10 == 0:
            print(n, m, f"{r:.3f}")
    print("min_real", ok_from)


if __name__ == "__main__":
    main()
