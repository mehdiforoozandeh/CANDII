"""Step 1 tables from the per-library files of `calib_head.py step1` (step1_<i>.npz / .json).

    python summarize_step1.py <dir with step1_*.npz> <out dir>

Writes
  step1_by_stratum.tsv  role x mark group x bin group (masked / visible / both) x stratum of the
                        imputed mean: geometric-mean ratio of the size (denoising / imputation),
                        of the mean, and the calibration of each condition against the pr2 counts.
  step1_by_group.tsv    the same pooled over strata (and a row `all` over mark groups).
  step1_per_library.tsv one row per library, pooled over strata and bin groups.
A ratio row pools bins: sum over libraries of the per-bin log ratios / number of bins.
"""
import json
import sys
from pathlib import Path

import numpy as np

MU_EDGES = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6]
LABELS = ["<0.05"] + [f"{a}-{b}" for a, b in zip(MU_EDGES[:-1], MU_EDGES[1:])] + [">25.6"]
GRID = np.linspace(0, 1, 21)
BIN = {0: "masked", 1: "visible"}


def row(z, sel_g, sel_s):
    """z: dict of summed arrays [2, S]; sel_g: list of bin groups; sel_s: list of strata."""
    ix = np.ix_(sel_g, sel_s)
    s = lambda k: float(z[k][ix].sum())  # noqa
    N = s("N")
    if N < 1:
        return None
    out = {"bins": int(N),
           "size_ratio_den_over_imp": np.exp((s("logn_den") - s("logn_imp")) / N),
           "geomean_size_imp": np.exp(s("logn_imp") / N),
           "geomean_size_den": np.exp(s("logn_den") / N),
           "rms_log2_size_diff": np.sqrt(s("dlogn2") / N) / np.log(2),
           "mean_ratio_den_over_imp": np.exp((s("logmu_den") - s("logmu_imp")) / N),
           "rms_log2_mean_diff": np.sqrt(s("dlogmu2") / N) / np.log(2),
           "obs_over_pred_imp": s("y") / max(s("mu_imp"), 1e-12),
           "obs_over_pred_den": s("y") / max(s("mu_den"), 1e-12)}
    for c in ("imp", "den"):
        out[f"cov90_{c}"] = s(f"cov90_{c}") / N
        out[f"cov90_cal_{c}"] = s(f"cov90_cal_{c}") / N
        out[f"nll_{c}"] = s(f"nll_{c}") / N
        f = z[f"pit_{c}"][sel_g][:, sel_s].sum((0, 1)) / N
        out[f"pit_dev_{c}"] = float(np.mean(np.abs(f - GRID)))
    return out


def add(acc, z):
    for k in z:
        acc[k] = acc.get(k, 0) + z[k]


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    libs = []
    for p in sorted(src.glob("step1_*.json")):
        meta = json.loads(p.read_text())
        z = dict(np.load(p.with_suffix(".npz")))
        libs.append((meta, z))
    S = len(LABELS)
    pools = {}
    for meta, z in libs:
        for g in (meta["group"], "all"):
            add(pools.setdefault((meta["role"], g), {}), z)
    cols = None
    with open(out / "step1_by_stratum.tsv", "w") as f1, open(out / "step1_by_group.tsv", "w") as f2:
        for (role, g), z in sorted(pools.items()):
            n_lib = sum(1 for m, _ in libs if m["role"] == role and g in (m["group"], "all"))
            for bname, sel_g in (("masked", [0]), ("visible", [1]), ("both", [0, 1])):
                for si in list(range(S)) + [None]:
                    r = row(z, sel_g, [si] if si is not None else list(range(S)))
                    if r is None:
                        continue
                    if cols is None:
                        cols = list(r)
                        hdr = "role\tmark_group\tlibraries\tbin_group\tstratum\t" + "\t".join(cols)
                        f1.write(hdr + "\n")
                        f2.write(hdr + "\n")
                    line = "\t".join([role, g, str(n_lib), bname,
                                      LABELS[si] if si is not None else "all"]
                                     + [f"{r[c]:.5g}" for c in cols]) + "\n"
                    (f2 if si is None else f1).write(line)
    with open(out / "step1_per_library.tsv", "w") as f:
        f.write("target\tassay\tcell\trole\tmark_group\twindows\tn_inputs\t" + "\t".join(cols) + "\n")
        for meta, z in libs:
            r = row(z, [0, 1], list(range(S)))
            f.write("\t".join([meta["target"], meta["assay"], meta["cell"], meta["role"],
                               meta["group"], str(meta["windows"]), str(len(meta["inputs"]))]
                              + [f"{r[c]:.5g}" for c in cols]) + "\n")
    print(f"{len(libs)} libraries")


if __name__ == "__main__":
    main()
