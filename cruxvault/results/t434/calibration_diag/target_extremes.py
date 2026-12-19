#!/usr/bin/env python
"""Per target: the observed over predicted mean at the two ends of the predicted mean, the best
common factor on n, and the library's recorded quality measures (from the measurement table, kept
in meta.json by diag_bins.py). Reads only diag_bins.py's stats.npz and meta.json.

    python target_extremes.py OUT_DIR      -> OUT_DIR/tables/per_target_extremes.tsv

low  = bins with predicted mean < 0.2, mid = 0.4 to 3.2, high = above 6.4 (strata of MU_EDGES).
"""
import json
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
z = np.load(out / "stats.npz")
meta = json.loads((out / "meta.json").read_text())
sc, names = z["sc"], meta["stores"]
si = {k: i for i, k in enumerate(meta["scalars"])}
S_MU = len(meta["mu_edges"]) + 1
BANDS = {"low": [0, 1, 2], "mid": [4, 5, 6], "high": [8, 9, 10]}
nf = np.array(meta["nfac"])
grid = np.linspace(0.0, 1.0, 21)
qc = ("frip", "nsc", "rsc", "nrf", "pbc1", "depth_reads", "read_length", "lab")
hdr = ["target", "assay", "cell", "store", "oracle_mean_scale", "best_log2_n_factor"]
for b in BANDS:
    hdr += [f"bin_share_{b}", f"y_over_mu_{b}", f"pred_var_over_sq_err_{b}", f"cov90_gap_{b}",
            f"zero_obs_minus_exp_{b}"]
hdr += list(qc)
rows = []
for ti, m in enumerate(meta["targets"]):
    for vi, nm in enumerate(names):
        s = sc[ti, vi][:, :S_MU]
        N = s[si["N"]].sum()
        fb = z["fb_nfac"][ti, vi].sum(1)
        dev = [np.mean(np.abs(fb[i] / z["n_sub"][ti, vi].sum() - grid)) for i in range(len(nf))]
        r = [m["target"], m["assay"], m["cell"], nm, m["per_store"][nm]["c"],
             float(nf[int(np.argmin(dev))])]
        for ks in BANDS.values():
            g = lambda k: float(s[si[k]][ks].sum())  # noqa: E731
            n_ = g("N")
            if n_ <= 0:
                r += [0.0, "", "", "", ""]
                continue
            r += [n_ / N, g("y") / g("mu"), (g("mu") + g("exc")) / g("se"),
                  (g("cov90_obs") - g("cov90_sim")) / n_, (g("zero_obs") - g("zero_exp")) / n_]
        r += [m.get(k, "") for k in qc]
        rows.append(r)
f = lambda x: x if isinstance(x, str) else f"{x:.6g}"  # noqa: E731
(out / "tables").mkdir(exist_ok=True)
with open(out / "tables" / "per_target_extremes.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join(f(x) for x in r) + "\n")
print(len(rows), "rows")
