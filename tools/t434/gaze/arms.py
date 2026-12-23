"""Stage 5: designed arms. The same reads processed another way (cropped to 36 or 50 bp, read 1
only, duplicates kept, no mapping-quality filter, thinned), each against its base view. This
isolates the effect of a processing covariate from biology. Writes out/arms.json."""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np

from . import common as C


def stat(c, v):
    x = c[v].astype(np.float64)
    m = x.mean()
    s = np.sort(x)
    k = max(int(0.01 * s.size), 1)
    return {"mean": m, "zero": float((x == 0).mean()), "vmr": float(x.var() / max(m, 1e-12)),
            "top1_share": float(s[-k:].sum() / max(s.sum(), 1e-12))}


def one(job):
    arm, base = job
    v = C.valid()
    try:
        a = C.read_counts(arm["counts_path"])
        b = C.read_counts(base["counts_path"])
    except Exception as e:
        return {"measurement_id": arm["measurement_id"], "error": repr(e)}
    sa, sb = stat(a, v), stat(b, v)
    ta, tb = C.tr(a, sa["mean"])[v], C.tr(b, sb["mean"])[v]
    d = ta - tb
    top = b[v] >= np.quantile(b[v], 0.99)
    out = {k: arm[k] for k in ("measurement_id", "experiment", "assay", "assay_class", "cell",
                               "in_eic", "layer", "arm_knob", "arm_value", "run_type",
                               "read_length", "depth_reads", "frag_len")}
    out.update(base_read_length=base["read_length"], base_run_type=base["run_type"],
               base_depth=base["depth_reads"], base_frag_len=base["frag_len"],
               arm=sa, base=sb, pearson=C.pearson(ta.astype(np.float64), tb.astype(np.float64)),
               mse=float(np.mean(d * d)), d_top1=float(d[top].mean()), d_rest=float(d[~top].mean()),
               count_ratio_top1=float(a[v][top].sum() / max(b[v][top].sum(), 1)),
               count_ratio_rest=float(a[v][~top].sum() / max(b[v][~top].sum(), 1)),
               slope=float(np.dot(d - d.mean(), tb - tb.mean()) / np.dot(tb - tb.mean(), tb - tb.mean())))
    return out


def main():
    rs = [r for r in C.rows() if r["unit"] == "pooled"]
    base = {(r["experiment"], r["layer"]): r for r in rs if r["arm_knob"] == ""}
    jobs = []
    for r in rs:
        if r["arm_knob"] == "" or (r["experiment"], r["layer"]) not in base:
            continue
        if r["arm_knob"] == "depth" and r["arm_value"] != "0.125":
            continue
        jobs.append((r, base[(r["experiment"], r["layer"])]))
    print(len(jobs), "arm rows", flush=True)
    with Pool(max(C.NCPU - 1, 1)) as p:
        res = p.map(one, jobs, chunksize=4)
    C.dump("arms.json", {"rows": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
