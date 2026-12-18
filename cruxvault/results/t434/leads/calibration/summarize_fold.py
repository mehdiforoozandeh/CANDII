"""The trunk trained with one fold of training libraries left out, beside the original trunk.

    python summarize_fold.py <fold scores dir with score_*.json> <original scores dir with seed*/>
                             <fold_per_library.tsv from summarize_seen.py> <out dir>

Writes fold_board.tsv: every board measure for (1) the original training-only model, seed 0 and
its 3-seed mean and sample SD, unchanged head; (2) the fold trunk, unchanged head; (3) the fold
trunk with each head fitted on the left-out libraries; and the two differences in units of the
original's seed SD. Aggregation: summarize_scores.macro (as the frozen scorer).
Writes fold_accuracy.tsv: mean accuracy per validation library under the fold trunk against the
original trunk (paired over libraries; mean difference and its standard error), all validation
libraries and by mark group, from the imputation-condition forward passes (64 regions).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from summarize_scores import DEFECTIVE, HERE, macro  # noqa: E402


def load(d, bad):
    return [r for r in (json.loads(p.read_text()) for p in sorted(Path(d).glob("score_*.json")))
            if r["target"] not in bad]


def main():
    fold, orig, perlib, out = (Path(x) for x in sys.argv[1:5])
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    for r in csv.DictReader(open(HERE.parent / "tables" / "libs.tsv"), delimiter="\t"):
        if r["role"] == "val" and set(r["inputs"].split(",")) & bad:
            bad.add(r["target"])
    O = {d.name: macro(load(d, bad), "base")[0] for d in sorted(orig.glob("seed*"))}
    fr = load(fold, bad)
    arms = sorted({k for r in fr for k in r["arms"]}, key=lambda k: (k != "base", k))
    arms = [a for a in arms if all(a in r["arms"] for r in fr)]
    F = {a: macro(fr, a)[0] for a in arms}
    print("fold targets", len(fr), "arms", arms, "original seeds", sorted(O))
    with open(out / "fold_board.tsv", "w") as f:
        f.write("measure\toriginal_seed0\toriginal_seed_mean\toriginal_seed_sd\tfold_trunk_unchanged"
                + "".join(f"\tfold_trunk_{a}" for a in arms[1:])
                + "\tfold_unchanged_minus_original_seed0_in_sd"
                + "".join(f"\t{a}_minus_fold_unchanged_in_sd" for a in arms[1:]) + "\n")
        for k in F["base"]:
            v = [O[s][k] for s in sorted(O)]
            sd = float(np.std(v, ddof=1))
            z = lambda d: f"{d / sd:+.2f}" if sd > 0 else "NA"  # noqa
            f.write("\t".join([k, f"{O['seed0'][k]:.5f}", f"{np.mean(v):.5f}", f"{sd:.5f}",
                               f"{F['base'][k]:.5f}"] + [f"{F[a][k]:.5f}" for a in arms[1:]]
                              + [z(F["base"][k] - O["seed0"][k])]
                              + [z(F[a][k] - F["base"][k]) for a in arms[1:]]) + "\n")
    rows = list(csv.DictReader(open(perlib), delimiter="\t"))
    runs = sorted({r["run"] for r in rows})
    fo = [x for x in runs if x.startswith("fold")][0]
    og = [x for x in runs if "trainonly" in x][0]
    by = {(r["run"], r["target"]): r for r in rows if r["role"] == "val"}
    keys = ["pearson", "pearson_log1p", "mse_over_var", "mse_log1p", "pit_dev", "cov90",
            "obs_over_pred_below_0.05", "obs_over_pred_12.8_25.6"]
    with open(out / "fold_accuracy.tsv", "w") as f:
        f.write("mark_group\tvalidation_libraries\tmeasure\toriginal_trunk\tfold_trunk\t"
                "paired_difference\tstandard_error\n")
        tg = sorted(t for (r, t) in by if r == fo and (og, t) in by)
        for g in ["all"] + sorted({by[fo, t]["mark_group"] for t in tg}):
            ts = [t for t in tg if g == "all" or by[fo, t]["mark_group"] == g]
            for k in keys:
                a = np.array([float(by[og, t][k]) for t in ts])
                b = np.array([float(by[fo, t][k]) for t in ts])
                se = float(np.std(b - a, ddof=1) / np.sqrt(len(ts))) if len(ts) > 1 else float("nan")
                f.write(f"{g}\t{len(ts)}\t{k}\t{a.mean():.4f}\t{b.mean():.4f}\t"
                        f"{(b - a).mean():+.4f}\t{se:.4f}\n")


if __name__ == "__main__":
    main()
