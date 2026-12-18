"""Seen against unseen: the imputation condition of step 1 under two frozen runs.

    python summarize_seen.py <dir with <run>_seed0/step1_*.npz> <out dir> [<prefix>]

With a prefix the two files are <prefix>_by_role.tsv and <prefix>_per_library.tsv.

Writes seen_vs_unseen.tsv: per run x role (training / validation libraries): calibration with
bins pooled over libraries (90% coverage and its calibrated value, PIT deviation, observed over
predicted mean in two strata of the predicted mean), and the mean accuracy per library (Pearson
correlation and mean squared error of the predicted mean against the observed count, raw and on
log(1 + x)), as the mean and the median over libraries. Also seen_per_library.tsv.
Validation rows drop the defective library and the target with a defective input (as the board);
the defective library itself is listed in seen_per_library.tsv (role `val_defective`).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

GRID = np.linspace(0, 1, 21)
LOW, HIGH = 0, 9            # strata: predicted mean below 0.05; 12.8 to 25.6
HERE = Path(__file__).resolve()
DEFECTIVE = HERE.parents[5] / "tools" / "onion_eval" / "defective_rows.tsv"


def acc_stats(z):
    s = lambda k: float(z[k].sum())  # noqa
    N = s("N")

    def corr_mse(sy, sy2, sm, sm2, sym):
        cov = sym / N - sy * sm / N ** 2
        vy, vm = sy2 / N - (sy / N) ** 2, sm2 / N - (sm / N) ** 2
        return cov / np.sqrt(max(vy * vm, 1e-300)), (sy2 - 2 * sym + sm2) / N
    r, mse = corr_mse(s("y"), s("y2"), s("mu_imp"), s("mu2_imp"), s("ymu_imp"))
    rl, msel = corr_mse(s("l_y"), s("l_y2"), s("l_mu_imp"), s("l_mu2_imp"), s("l_ymu_imp"))
    return {"pearson": r, "mse": mse, "pearson_log1p": rl, "mse_log1p": msel,
            "mse_over_var": mse / max(s("y2") / N - (s("y") / N) ** 2, 1e-300)}


def cal_stats(z):
    N = float(z["N"].sum())
    st = lambda k, i: float(z[k][:, i].sum())  # noqa
    return {"bins": int(N), "cov90": float(z["cov90_imp"].sum()) / N,
            "cov90_cal": float(z["cov90_cal_imp"].sum()) / N,
            "pit_dev": float(np.mean(np.abs(z["pit_imp"].sum((0, 1)) / N - GRID))),
            "obs_over_pred_below_0.05": st("y", LOW) / max(st("mu_imp", LOW), 1e-12),
            "obs_over_pred_12.8_25.6": st("y", HIGH) / max(st("mu_imp", HIGH), 1e-12),
            "cov90_12.8_25.6": st("cov90_imp", HIGH) / max(st("N", HIGH), 1),
            "cov90_cal_12.8_25.6": st("cov90_cal_imp", HIGH) / max(st("N", HIGH), 1),
            "share_bins_below_0.05": st("N", LOW) / N}


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    drop = set(bad)
    for r in csv.DictReader(open(HERE.parent / "tables" / "libs.tsv"), delimiter="\t"):
        if r["role"] == "val" and set(r["inputs"].split(",")) & bad:
            drop.add(r["target"])
    rows, per = [], []
    for d in sorted(src.glob("*_seed*")):
        pools, accs = {}, {}
        for p in sorted(d.glob("step1_*.json")):
            m = json.loads(p.read_text())
            z = dict(np.load(p.with_suffix(".npz")))
            role = m["role"] if m["target"] not in drop else (
                "val_defective" if m["target"] in bad else "val_defective_input")
            a = acc_stats(z)
            c = cal_stats(z)
            per.append({"run": d.name, "target": m["target"], "assay": m["assay"],
                        "cell": m["cell"], "role": role, "mark_group": m["group"], **c, **a})
            for g in ("all", m["group"]):
                pl = pools.setdefault((role, g), {})
                for k in z:
                    pl[k] = pl.get(k, 0) + z[k]
                accs.setdefault((role, g), []).append(a)
        for (role, g), z in sorted(pools.items()):
            al = accs[role, g]
            r = {"run": d.name, "role": role, "mark_group": g, "libraries": len(al), **cal_stats(z)}
            for k in al[0]:
                r[k + "_mean"] = float(np.mean([x[k] for x in al]))
                r[k + "_median"] = float(np.median([x[k] for x in al]))
            rows.append(r)
    names = (("seen_vs_unseen.tsv", "seen_per_library.tsv") if len(sys.argv) < 4 else
             (sys.argv[3] + "_by_role.tsv", sys.argv[3] + "_per_library.tsv"))
    for name, rs in zip(names, (rows, per)):
        with open(out / name, "w") as f:
            cols = list(rs[0])
            f.write("\t".join(cols) + "\n")
            for r in rs:
                f.write("\t".join(f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c])
                                  for c in cols) + "\n")
    print(len(per), "library rows")


if __name__ == "__main__":
    main()
