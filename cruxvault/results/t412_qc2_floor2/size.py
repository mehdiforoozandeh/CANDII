"""Set-size check of the effect floor (t412, chunk C13g). The floor batch has 5-16 cells per side;
synthetic sets have 36 tracks against every real reference cell. Real-vs-real sets of 36 do not
exist (the largest assay, chipseq-control, has 31 training cells), so this measures the trend
instead: per assay, the floor-batch effect against sqrt(1/m + 1/n) (the scale of the sampling
noise of a two-sample Wasserstein-1), and the effect that the per-assay ratio predicts at 36
synthetic tracks against the assay's training cells. Reads the stored events only.

    python size.py      (cwd = this folder; numpy only) -> size.json
"""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
M_SYN = 36


def main():
    cal = json.loads((HERE / "qc2_calibration.json").read_text())
    ev = cal["floor"]["events"]["floor"]
    eff, mn = defaultdict(list), defaultdict(list)
    for e in ev:
        eff[e["assay"]] += [x for x in e["effect"] if x is not None and x < 1e8]
        mn[e["assay"]].append((e["m"], e["n"]))
    rows, xs, ys = {}, [], []
    for a in cal["high_weight"]:
        m, n = np.mean([x for x, _ in mn[a]]), np.mean([y for _, y in mn[a]])
        s = float(np.sqrt(1 / m + 1 / n))
        med, q95 = float(np.median(eff[a])), float(np.quantile(eff[a], 0.95))
        nref = cal["n_real_cells_train"][a]
        s36 = float(np.sqrt(1 / M_SYN + 1 / nref))
        rows[a] = {"m": m, "n": n, "noise_scale": s, "median_effect": med, "q95_effect": q95,
                   "ratio_median": med / s, "n_real_cells": nref, "noise_scale_36": s36,
                   "pred_median_36": med / s * s36, "pred_q95_36": q95 / s * s36}
        xs.append(s)
        ys.append(med)
    out = {"m_syn": M_SYN, "assays": rows,
           "corr_median_vs_noise_scale": float(np.corrcoef(xs, ys)[0, 1]),
           "max_cells_per_side": max(r["m"] for r in rows.values()),
           "floor_q": cal["floor"]["quantile"],
           "floors": {k: v["floor"] for k, v in cal["floor"]["stats"].items()}}
    (HERE / "size.json").write_text(json.dumps(out, indent=1) + "\n")
    for a, r in rows.items():
        print(f"{a}: m {r['m']:.0f} n {r['n']:.1f} median {r['median_effect']:.3f} "
              f"-> at 36 vs {r['n_real_cells']}: median {r['pred_median_36']:.3f} "
              f"q95 {r['pred_q95_36']:.3f}")
    print(f"corr {out['corr_median_vs_noise_scale']:.2f}")


if __name__ == "__main__":
    main()
