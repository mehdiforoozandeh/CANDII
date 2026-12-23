"""Stage 0: cache the study bins of every training and validation base view as uint16 matrices.

Groups (one .npy and one .index.tsv each under cache/):
  base  pooled base views (counts.h5)         pr1, pr2  their pseudoreplicate halves
  rep   biological replicate base views (br1, br2, ...)
valid.npy marks bins that are covered in at least one training base view and are not an
artifact (mean input-control fold over 20). meta.json holds the segments and the clip counts.
"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool

import numpy as np

from . import common as C

COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
        "unit", "layer", "depth_reads", "depth_fragments", "run_type", "read_length", "platform",
        "lab", "pipeline", "dedup", "frag_len", "nsc", "rsc", "nrf", "pbc1", "frip",
        "control_measurement_id"]


def _one(job):
    group, i, path, which, n = job
    try:
        x = C.read_counts(path, which)
    except Exception as e:  # a missing half is recorded, not fatal
        return group, i, -1, 0, 0, repr(e)
    m = np.load(C.CACHE / f"{group}.npy", mmap_mode="r+")
    clip = int((x > 65535).sum())
    m[i] = np.minimum(x, 65535).astype(np.uint16)
    m.flush()
    return group, i, int(x.sum()), int(x.max()), clip, ""


def main():
    C.CACHE.mkdir(parents=True, exist_ok=True)
    rs = C.rows()
    assert all(r["in_eic"] in C.ROLES for r in rs)
    base, rep = C.base_rows(rs), C.rep_rows(rs)
    n = C.read_counts(base[0]["counts_path"]).size
    import h5py
    with h5py.File(base[0]["counts_path"][3:], "r") as f:
        seg, o = [], 0
        for c, off in C.CHROMS:
            ln = f[c].shape[0] - off
            seg.append((c, o, o + ln))
            o += ln
    groups = {"base": (base, "counts"), "pr1": (base, "pr1"), "pr2": (base, "pr2"),
              "rep": (rep, "counts")}
    jobs = []
    for g, (rr, which) in groups.items():
        np.lib.format.open_memmap(C.CACHE / f"{g}.npy", mode="w+", dtype=np.uint16,
                                  shape=(len(rr), n))
        jobs += [(g, i, r["counts_path"], which, n) for i, r in enumerate(rr)]
    with Pool(C.NCPU) as p:
        res = p.map(_one, jobs, chunksize=4)
    info = {(g, i): (tot, mx, clip, err) for g, i, tot, mx, clip, err in res}
    for g, (rr, which) in groups.items():
        with open(C.CACHE / f"{g}.index.tsv", "w") as fh:
            fh.write("\t".join(["row"] + COLS + ["total", "max", "clipped", "error"]) + "\n")
            for i, r in enumerate(rr):
                fh.write("\t".join([str(i)] + [r[c] for c in COLS] +
                                   [str(v) for v in info[(g, i)]]) + "\n")
    B = C.mat("base")
    tr_i = [i for i, r in enumerate(base) if r["in_eic"] == "train"]
    cov = np.zeros(n, np.float64)
    ctl = np.zeros(n, np.float64)
    nctl = 0
    for i in tr_i:
        x = np.asarray(B[i], np.float64)
        cov += x
        if base[i]["assay_class"] == "control":
            ctl += x / max(x.mean(), 1e-9)
            nctl += 1
    ctl /= max(nctl, 1)
    v = (cov > 0) & (ctl <= 20.0)
    np.save(C.CACHE / "valid.npy", v)
    np.save(C.CACHE / "ctl_mean_fold.npy", ctl.astype(np.float32))
    means = {g: [float(np.asarray(C.mat(g)[i], np.float64)[v].mean()) for i in range(len(rr))]
             for g, (rr, _) in groups.items()}
    (C.CACHE / "meta.json").write_text(json.dumps({
        "segments": seg, "n_bins": n, "n_valid": int(v.sum()),
        "n_uncovered": int((cov == 0).sum()), "n_artifact": int(((cov > 0) & (ctl > 20)).sum()),
        "n_rows": {g: len(rr) for g, (rr, _) in groups.items()},
        "errors": [list(k) + [e[3]] for k, e in info.items() if e[3]],
        "clipped": int(sum(e[2] for e in info.values())), "mean_valid": means}))
    print(json.dumps({k: v for k, v in C.meta().items() if k != "mean_valid"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
