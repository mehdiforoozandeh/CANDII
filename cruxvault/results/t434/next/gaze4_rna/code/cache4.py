"""gaze4 stage 0: count arrays of the confirmation chromosomes, gene tables, gene-level summaries.

    python cache4.py
cache/<chr12|chr17>/base.npy, valid.npy, ctl_fold.npy, xsum_<assay>.npy   same rules as the third gaze's cache.py
cache/genes_<chrom>.tsv   protein-coding and lncRNA genes of GENCODE V44 basic; the TSS is the transcript start with the highest
                          training-average H3K4me3 within +-500 bp (cell-independent, EIC training data only)
cache/<chrom>/gs_base.npy   float32 [367 tracks x genes x 96]  mean of arcsinh(count/track mean) over valid bins of each region
cache/<chrom>/gs_pr1.npy, gs_pr2.npy  float16: the same from each read half, counts doubled (noise floor)
cache/<chrom>/gs_xsum.npy   float32 [assays x genes x 96] of the per-assay sum over training cells (meta: assays)
This script computes no statistic. On chr12 and chr17 it only builds arrays.
"""
import json, sys, time
from multiprocessing import Pool
import numpy as np
import pandas as pd
import h5py
import g4
from g4 import g3

DL = g3.ANNOT / "dl"
BASE = g3.base_rows()
assert [r["measurement_id"] for r in BASE] == [r["measurement_id"] for r in g4.IDX]
TR = [i for i, r in enumerate(BASE) if r["in_eic"] == "train"]
ASSAYS = g4.META["assays"]


def _base(job):
    i, chrom = job
    with h5py.File(g3.h5path(BASE[i]), "r") as f:
        x = f[chrom][:]
    m = np.load(g4.CACHE4 / chrom / "base.npy", mmap_mode="r+")
    m[i] = np.minimum(x, 65535).astype(np.uint16); m.flush()
    return 0


def build_conf():
    with h5py.File(g3.GENOME / "mask.h5", "r") as f:
        gmask = {c: f[c][:].astype(bool) for c in g4.CONF}
    for c in g4.CONF:
        (g4.CACHE4 / c).mkdir(parents=True, exist_ok=True)
        np.lib.format.open_memmap(g4.CACHE4 / c / "base.npy", mode="w+", dtype=np.uint16, shape=(len(BASE), gmask[c].size))
    with Pool(g4.NCPU) as p:
        p.map(_base, [(i, c) for c in g4.CONF for i in range(len(BASE))], chunksize=4)
    info = {}
    for c in g4.CONF:
        B = np.load(g4.CACHE4 / c / "base.npy", mmap_mode="r"); nb = B.shape[1]
        cov = np.zeros(nb); ctl = np.zeros(nb); nctl = 0
        acc = {a: np.zeros(nb, np.float32) for a in ASSAYS}
        for i in TR:
            x = np.asarray(B[i], np.float64); cov += x
            if BASE[i]["assay_class"] == "control":
                ctl += x / max(x.mean(), 1e-9); nctl += 1
            acc[BASE[i]["assay"]] += g3.tr(B[i], g4.MEANS[i])
        ctl /= max(nctl, 1)
        v = gmask[c] & (cov > 0) & (ctl <= 20)
        np.save(g4.CACHE4 / c / "valid.npy", v); np.save(g4.CACHE4 / c / "ctl_fold.npy", ctl.astype(np.float32))
        for a in ASSAYS:
            np.save(g4.CACHE4 / c / f"xsum_{a}.npy", acc[a])
        info[c] = {"n_bins": int(nb), "n_valid": int(v.sum())}
    return info


def gene_table(chrom):
    g = pd.read_csv(DL / "wgEncodeGencodeBasicV44.txt.gz", sep="\t", header=None, usecols=[1, 2, 3, 4, 5, 8, 9, 10, 12],
                    names=["tx", "chrom", "strand", "s", "e", "nex", "es", "ee", "name"])
    at = pd.read_csv(DL / "wgEncodeGencodeAttrsV44.txt.gz", sep="\t", header=None, usecols=[0, 2, 4], names=["gene", "gtype", "tx"])
    g = g[g.chrom == chrom].merge(at, on="tx", how="left")
    g = g[g.gtype.isin(["protein_coding", "lncRNA"])].copy()
    g["txtss"] = np.where(g.strand == "+", g.s, g.e - 1)
    g["exlen"] = [int((np.array(b.strip(",").split(","), int) - np.array(a.strip(",").split(","), int)).sum()) for a, b in zip(g.es, g.ee)]
    k4 = np.load(g4.cdir(chrom) / "xsum_H3K4me3.npy"); cs = np.concatenate([[0.0], np.cumsum(k4, dtype=np.float64)])
    nb = k4.size
    b = np.clip(g.txtss.values // 25, 20, nb - 21); g["k4"] = cs[b + 21] - cs[b - 20]
    rows = []
    for (gene, strand), d in g.groupby(["gene", "strand"]):
        j = d.k4.values.argmax(); s, e = int(d.s.min()), int(d.e.max())
        tss = int(d.txtss.values[j]); tes = e - 1 if strand == "+" else s
        five = s if strand == "+" else e - 1
        rows.append({"gene": gene.split(".")[0], "name": d.name.values[0], "gtype": d.gtype.values[0], "chrom": chrom, "strand": strand,
                     "s": s, "e": e, "tss": tss, "tes": tes, "tss_5prime": five, "len": abs(tes - tss) + 1, "span": e - s,
                     "n_tss": int(len(set(d.txtss.values // 100))), "n_tx": len(d), "n_exons": int(d.nex.max()), "exlen": int(d.exlen.max())})
    t = pd.DataFrame(rows).drop_duplicates("gene").sort_values("tss").reset_index(drop=True)
    # promoter CpG island, bidirectional promoter, gene density (annotation only)
    cg = pd.read_csv(DL / "cpgIslandExt.txt.gz", sep="\t", header=None, usecols=[1, 2, 3], names=["chrom", "s", "e"])
    cg = cg[cg.chrom == chrom].sort_values("s"); cgs, cge = cg.s.values, cg.e.values
    j = np.clip(np.searchsorted(cgs, t.tss.values + 500) - 1, 0, len(cgs) - 1)
    t["cgi"] = ((cge[j] > t.tss.values - 500) & (cgs[j] < t.tss.values + 500)).astype(int)
    pc = t[t.gtype == "protein_coding"]; ptss = pc.tss.values; psg = np.where(pc.strand.values == "+", 1, -1)
    bid, dens, near = [], [], []
    for tss, st, gid in zip(t.tss.values, t.strand.values, t.gene.values):
        sg = 1 if st == "+" else -1
        d = (ptss - tss) * sg                    # oriented offset of other protein-coding TSS
        other = pc.gene.values != gid
        bid.append(int(np.any(other & (psg == -sg) & (d < 0) & (d > -1000))))
        dens.append(int((other & (np.abs(d) < 500_000)).sum()))
        near.append(int(np.abs(d[other]).min()) if other.any() else -1)
    t["bidir"] = bid; t["dens_1mb"] = dens; t["near_pc_tss"] = near
    t.to_csv(g4.CACHE4 / f"genes_{chrom}.tsv", sep="\t", index=False)
    return len(t), int((t.gtype == "protein_coding").sum())


_IV = {}; _V = {}


def _gs(job):
    i, chrom = job
    if chrom not in _IV:
        _IV[chrom] = g4.gene_iv(chrom); _V[chrom] = np.load(g4.cdir(chrom) / "valid.npy")
    iv, v = _IV[chrom], _V[chrom]
    b = np.asarray(g4.mat("base", chrom)[i]).astype(np.float32)
    out = [g4.summarize(g3.tr(b, g4.MEANS[i]), v, iv)]
    try:
        with h5py.File(g3.h5path(BASE[i], "pr1"), "r") as f:
            p1 = f[chrom][:].astype(np.float32)
        p2 = np.maximum(b - p1, 0)
        out += [g4.summarize(g3.tr(2 * p1, g4.MEANS[i]), v, iv), g4.summarize(g3.tr(2 * p2, g4.MEANS[i]), v, iv)]
        err = ""
    except Exception as e:
        out += [np.full_like(out[0], np.nan)] * 2; err = repr(e)
    for nm, o in zip(("base", "pr1", "pr2"), out):
        m = np.load(g4.CACHE4 / chrom / f"gs_{nm}.npy", mmap_mode="r+"); m[i] = o; m.flush()
    return i, chrom, err


def main():
    t0 = time.time()
    info = build_conf() if not (g4.CACHE4 / g4.CONF[-1] / "xsum_H3K4me3.npy").exists() else {}
    print("conf cache", info, time.time() - t0, flush=True)
    ng = {c: gene_table(c) for c in g4.ALL}
    print("genes", ng, time.time() - t0, flush=True)
    for c in g4.ALL:
        (g4.CACHE4 / c).mkdir(parents=True, exist_ok=True)
        for nm, dt in (("base", np.float32), ("pr1", np.float16), ("pr2", np.float16)):
            np.lib.format.open_memmap(g4.CACHE4 / c / f"gs_{nm}.npy", mode="w+", dtype=dt, shape=(len(BASE), ng[c][0], g4.NF))
        iv = g4.gene_iv(c); one = np.ones(iv.shape[0] and g4.mat("valid", c).shape[0], bool)
        v = np.load(g4.cdir(c) / "valid.npy")
        xs = np.stack([g4.summarize(np.load(g4.cdir(c) / f"xsum_{a}.npy"), v, iv) for a in ASSAYS])
        np.save(g4.CACHE4 / c / "gs_xsum.npy", xs)
        np.save(g4.CACHE4 / c / "gs_nvalid.npy", g4.summarize(v.astype(np.float32), one, iv))
    print("xsum summaries", time.time() - t0, flush=True)
    with Pool(g4.NCPU) as p:
        res = p.map(_gs, [(i, c) for c in g4.ALL for i in range(len(BASE))], chunksize=2)
    errs = [r for r in res if r[2]]
    (g4.CACHE4 / "meta4.json").write_text(json.dumps({"conf": info, "genes": ng, "n_errors": len(errs), "errors": errs[:20],
                                                       "assays": ASSAYS, "seconds": time.time() - t0}))
    print(json.dumps({"n_errors": len(errs), "errs": errs[:3], "seconds": time.time() - t0}))
    print("DONE")


if __name__ == "__main__":
    sys.exit(main())
