"""gaze3 stage 0: cache counts of every training and validation base view, per chromosome.

cache/<chrom>/base.npy      uint16 [rows x bins]   pooled base views (367 rows)
cache/<chrom>/valpr1.npy    uint16 [val rows x bins] first read half of the validation rows
cache/<chrom>/valid.npy     bool: mask.h5 (no N, no blacklist) & covered in >=1 training view &
                            mean control fold <= 20 & (chr21: bin >= 400,000)
cache/<chrom>/ctl_fold.npy  float32 mean fold of the training controls; cov0.npy: no training read
cache/<chrom>/k1_{base,pr1,pr2,mapq0}.npy float32 [rows x 1 kb blocks] sums over valid bins
cache/<chrom>/xsum_<assay>.npy float32: sum over training cells of arcsinh(count/mean) (25 bp)
cache/meta.json, cache/base.index.tsv
Track means are taken on valid bins of the discovery chromosomes only.
"""
import json, sys, time
from multiprocessing import Pool
import numpy as np
import h5py
import g3

COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
        "layer", "depth_reads", "run_type", "read_length", "lab", "frag_len", "frip",
        "control_measurement_id"]
CHROMS = g3.DISC + g3.CONF


def _base(job):
    i, path, chrom = job
    with h5py.File(path, "r") as f:
        x = f[chrom][:]
    m = np.load(g3.CACHE / chrom / "base.npy", mmap_mode="r+")
    m[i] = np.minimum(x, 65535).astype(np.uint16); m.flush()
    return int((x > 65535).sum())


def _valpr1(job):
    j, path, chrom = job
    with h5py.File(path, "r") as f:
        x = f[chrom][:]
    m = np.load(g3.CACHE / chrom / "valpr1.npy", mmap_mode="r+")
    m[j] = np.minimum(x, 65535).astype(np.uint16); m.flush()


def _k1(job):
    name, i, path, chrom = job
    try:
        with h5py.File(path, "r") as f:
            x = f[chrom][:].astype(np.float32)
    except Exception as e:
        return name, i, repr(e)
    v = np.load(g3.CACHE / chrom / "valid.npy")
    s = g3.pool_sum(x * v, 40)
    m = np.load(g3.CACHE / chrom / f"k1_{name}.npy", mmap_mode="r+")
    m[i] = s; m.flush()
    return name, i, ""


def main():
    t0 = time.time()
    rs = g3.rows()
    base = g3.base_rows(rs)
    assert len({r["measurement_id"] for r in base}) == len(base)
    mapq = {r["parent_measurement_id"]: r for r in rs if r["arm_knob"] == "mapq" and r["arm_value"] == "0"
            and r["unit"] == "pooled"}
    val = [i for i, r in enumerate(base) if r["in_eic"] == "val"]
    with h5py.File(g3.GENOME / "mask.h5", "r") as f:
        nb = {c: f[c].shape[0] for c in CHROMS}
        gmask = {c: f[c][:].astype(bool) for c in CHROMS}
    g3.CACHE.mkdir(parents=True, exist_ok=True)
    with open(g3.CACHE / "base.index.tsv", "w") as fh:
        fh.write("\t".join(["row"] + COLS + ["has_mapq0"]) + "\n")
        for i, r in enumerate(base):
            fh.write("\t".join([str(i)] + [r[c] for c in COLS] + [str(int(r["measurement_id"] in mapq))]) + "\n")
    clip = 0
    for c in CHROMS:
        (g3.CACHE / c).mkdir(exist_ok=True)
        np.lib.format.open_memmap(g3.CACHE / c / "base.npy", mode="w+", dtype=np.uint16, shape=(len(base), nb[c]))
        np.lib.format.open_memmap(g3.CACHE / c / "valpr1.npy", mode="w+", dtype=np.uint16, shape=(len(val), nb[c]))
    with Pool(g3.NCPU) as p:
        clip = sum(p.map(_base, [(i, g3.h5path(r), c) for c in CHROMS for i, r in enumerate(base)], chunksize=4))
        p.map(_valpr1, [(j, g3.h5path(base[i], "pr1"), c) for c in CHROMS for j, i in enumerate(val)], chunksize=4)
    print("base done", time.time() - t0, flush=True)
    tr_i = [i for i, r in enumerate(base) if r["in_eic"] == "train"]
    info = {}
    for c in CHROMS:
        B = g3.mat("base", c)
        cov = np.zeros(nb[c]); ctl = np.zeros(nb[c]); nctl = 0
        for i in tr_i:
            x = np.asarray(B[i], np.float64)
            cov += x
            if base[i]["assay_class"] == "control":
                ctl += x / max(x.mean(), 1e-9); nctl += 1
        ctl /= max(nctl, 1)
        v = gmask[c] & (cov > 0) & (ctl <= 20)
        if c in g3.OFFSET:
            v[:g3.OFFSET[c]] = False
        np.save(g3.CACHE / c / "valid.npy", v)
        np.save(g3.CACHE / c / "ctl_fold.npy", ctl.astype(np.float32))
        np.save(g3.CACHE / c / "cov0.npy", cov == 0)
        info[c] = {"n_bins": nb[c], "n_valid": int(v.sum()), "n_genome_mask0": int((~gmask[c]).sum()),
                   "n_uncovered": int((cov == 0).sum()), "n_ctl_gt20": int(((cov > 0) & (ctl > 20)).sum())}
        print(c, info[c], flush=True)
    # track means on valid bins of the discovery chromosomes
    s = np.zeros(len(base)); n = 0
    for c in g3.DISC:
        v = np.load(g3.CACHE / c / "valid.npy"); B = g3.mat("base", c)
        for i in range(len(base)):
            s[i] += float(np.asarray(B[i])[v].sum(dtype=np.float64))
        n += int(v.sum())
    means = (s / n).tolist()
    # per-assay sum over training cells of the transformed track
    assays = sorted({base[i]["assay"] for i in tr_i})
    for c in CHROMS:
        B = g3.mat("base", c)
        for a in assays:
            ii = [i for i in tr_i if base[i]["assay"] == a]
            acc = np.zeros(nb[c], np.float32)
            for i in ii:
                acc += g3.tr(B[i], means[i])
            np.save(g3.CACHE / c / f"xsum_{a}.npy", acc)
    print("xsum done", time.time() - t0, flush=True)
    jobs = []
    for c in CHROMS:
        for name in ("base", "pr1", "pr2", "mapq0"):
            np.lib.format.open_memmap(g3.CACHE / c / f"k1_{name}.npy", mode="w+", dtype=np.float32,
                                      shape=(len(base), nb[c] // 40))
        for i, r in enumerate(base):
            jobs += [("base", i, g3.h5path(r), c), ("pr1", i, g3.h5path(r, "pr1"), c), ("pr2", i, g3.h5path(r, "pr2"), c)]
            if r["measurement_id"] in mapq:
                jobs.append(("mapq0", i, g3.h5path(mapq[r["measurement_id"]]), c))
    with Pool(g3.NCPU) as p:
        res = p.map(_k1, jobs, chunksize=4)
    errs = [list(r) for r in res if r[2]]
    (g3.CACHE / "meta.json").write_text(json.dumps({
        "chroms": info, "means": means, "clipped": clip, "assays": assays, "val_rows": val,
        "n_rows": len(base), "errors": errs[:50], "n_errors": len(errs), "seconds": time.time() - t0}))
    print(json.dumps({"clipped": clip, "n_errors": len(errs), "errs": errs[:5], "seconds": time.time() - t0}))
    print("DONE")


if __name__ == "__main__":
    sys.exit(main())
