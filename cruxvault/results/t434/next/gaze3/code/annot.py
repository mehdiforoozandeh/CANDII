"""gaze3 stage 0b: 25 bp annotation arrays per chromosome, from hg38 sequence and public files.

    python annot.py            (one process per chromosome, largest first)
annot/<chrom>/<name>.npy, 25 bp unless stated:
  gc, cpg (uint8 counts per bin), nfrac; di16 [bins x 16] uint8; k4_1kb [1 kb blocks x 256] uint16
  rep_class (uint8, see REP), rep_name (uint16 index into annot/rep_names.json), rep_div (uint16, milliDiv)
  cgi (uint8 covered bases), cgi_dist (int32 bins); segdup, umap36, blacklist, exon (uint8 covered bases)
  tss_dist (int32, signed, + = downstream of the nearest protein-coding TSS), tss_any (int32)
  gb_plus, gb_minus (uint8 flags, protein-coding gene body), gene_id (int32, longest covering
  protein-coding gene, -1 none), gene_rel (float16, 0 at TSS to 1 at TES); annot/genes_<chrom>.tsv
  phast (float16 mean phastCons100way, nan without data)
  ccre (uint8 class: 1 PLS 2 pELS 3 dELS 4 DNase-H3K4me3 5 CTCF-only), ccre_ctcf (flag)  [EXTERNAL DATA]
  motif_<name> (float16 max log-odds over both strands and all starts in the bin),
  motif_CTCF_strand (int8 +1/-1 strand of the best CTCF match); annot/<chrom>/motifs.json thresholds
"""
import json, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import pandas as pd
import h5py
import g3

DL = g3.ANNOT / "dl"
CHROMS = ("chr1", "chr8", "chr10", "chr19", "chr21")
REP = ["none", "L1", "L2", "LINE_other", "Alu", "MIR", "SINE_other", "ERV1", "ERVK", "ERVL", "ERVL-MaLR",
       "LTR_other", "DNA", "Satellite", "Simple_repeat", "Low_complexity", "other"]
MOTIFS = ["CTCF", "SP1", "NRF1", "YY1", "GABPA", "CREB1", "FOS::JUN", "CEBPB", "GATA1", "HNF4A", "FOXA1",
          "REST", "TP53", "NFYA", "KLF4", "ZNF143", "SPI1", "RUNX1", "MEF2A", "TBP"]


def rep_cat(cls, fam):
    if cls == "LINE":
        return 1 if fam == "L1" else 2 if fam == "L2" else 3
    if cls == "SINE":
        return 4 if fam == "Alu" else 5 if fam == "MIR" else 6
    if cls == "LTR":
        return {"ERV1": 7, "ERVK": 8, "ERVL": 9, "ERVL-MaLR": 10}.get(fam, 11)
    return {"DNA": 12, "Satellite": 13, "Simple_repeat": 14, "Low_complexity": 15}.get(cls, 16)


def cover(starts, ends, nbp, nb):
    """uint8 per 25 bp bin: number of bases covered by the union of [start, end) intervals."""
    d = np.zeros(nbp + 1, np.int32)
    np.add.at(d, np.clip(starts, 0, nbp), 1)
    np.add.at(d, np.clip(ends, 0, nbp), -1)
    c = (np.cumsum(d[:-1]) > 0)
    return c[:nb * 25].reshape(nb, 25).sum(1).astype(np.uint8)


def nearest(pos_sorted, x):
    """index of the nearest element of pos_sorted for each x"""
    j = np.clip(np.searchsorted(pos_sorted, x), 1, len(pos_sorted) - 1)
    left = pos_sorted[j - 1]; right = pos_sorted[j]
    return np.where(x - left <= right - x, j - 1, j)


def read_jaspar():
    out, name, rows = {}, None, []
    for line in open(DL / "JASPAR2024_CORE_vertebrates_nr_pfms_jaspar.txt"):
        if line.startswith(">"):
            if name and len(rows) == 4:
                out.setdefault(name[1], (name[0], np.array(rows, float).T))
            f = line[1:].split(); name = (f[0], f[1]); rows = []
        elif line.strip():
            rows.append([float(v) for v in line[line.index("[") + 1:line.index("]")].split()])
    if name and len(rows) == 4:
        out.setdefault(name[1], (name[0], np.array(rows, float).T))
    return out


def one(chrom):
    t0 = time.time()
    O = g3.ANNOT / chrom; O.mkdir(parents=True, exist_ok=True)
    with h5py.File(g3.GENOME / "dna.h5", "r") as f:
        seq = f[chrom][:]
    nbp = seq.size; nb = nbp // 25; S = seq[:nb * 25]
    sv = lambda n, a: np.save(O / f"{n}.npy", a)
    # sequence composition
    gc = ((S == 1) | (S == 2)).reshape(nb, 25).sum(1).astype(np.uint8); sv("gc", gc)
    cg = np.zeros(nb * 25, bool); cg[:-1] = (S[:-1] == 1) & (S[1:] == 2)
    sv("cpg", cg.reshape(nb, 25).sum(1).astype(np.uint8)); del cg
    sv("nfrac", (S == 4).reshape(nb, 25).mean(1).astype(np.float16))
    ok = (S[:-1] < 4) & (S[1:] < 4)
    code = (S[:-1].astype(np.int64) * 4 + S[1:])[ok]
    b = (np.arange(nb * 25 - 1, dtype=np.int64) // 25)[ok]
    sv("di16", np.bincount(b * 16 + code, minlength=nb * 16).reshape(nb, 16).astype(np.uint8)); del code, b, ok
    n1 = nb // 40; T = S[:n1 * 1000]
    k = T[:-3].astype(np.int64) * 64 + T[1:-2].astype(np.int64) * 16 + T[2:-1].astype(np.int64) * 4 + T[3:]
    ok = (T[:-3] < 4) & (T[1:-2] < 4) & (T[2:-1] < 4) & (T[3:] < 4)
    b = (np.arange(k.size, dtype=np.int64) // 1000)[ok]
    sv("k4_1kb", np.bincount(b * 256 + k[ok], minlength=n1 * 256).reshape(n1, 256).astype(np.uint16)); del k, ok, b, T
    print(chrom, "seq", int(time.time() - t0), flush=True)
    # repeats
    r = pd.read_csv(DL / "rmsk.txt.gz", sep="\t", header=None, usecols=[2, 5, 6, 7, 9, 10, 11, 12],
                    names=["div", "chrom", "s", "e", "strand", "name", "cls", "fam"])
    names = json.loads((g3.ANNOT / "rep_names.json").read_text())
    nid = {n: i for i, n in enumerate(names)}
    r = r[r.chrom == chrom]
    rc = np.zeros(nb, np.uint8); rn = np.zeros(nb, np.uint16); rd = np.zeros(nb, np.uint16)
    for s, e, cls, fam, name, div in zip(r.s.values, r.e.values, r.cls.values, r.fam.values, r.name.values, r["div"].values):
        a, z = (s + 12) // 25, (e + 12) // 25          # bins covered over more than half
        if z > a:
            rc[a:z] = rep_cat(cls, fam); rn[a:z] = nid.get(name, 0); rd[a:z] = div
    sv("rep_class", rc); sv("rep_name", rn); sv("rep_div", rd); del r
    # CpG islands, segmental duplications, Umap, blacklist
    c = pd.read_csv(DL / "cpgIslandExt.txt.gz", sep="\t", header=None, usecols=[1, 2, 3], names=["chrom", "s", "e"])
    c = c[c.chrom == chrom].sort_values("s")
    cgi = cover(c.s.values, c.e.values, nbp, nb); sv("cgi", cgi)
    mid = np.sort(((c.s.values + c.e.values) // 2)); x = np.arange(nb) * 25 + 12
    lo = np.searchsorted(c.e.values, x); st = c.s.values; en = c.e.values   # distance to nearest island edge
    j = np.clip(lo, 0, len(c) - 1); dr = np.maximum(st[j] - x, 0); dl = np.maximum(x - en[np.clip(lo - 1, 0, len(c) - 1)], 0)
    d = np.where(lo == 0, dr, np.where(lo >= len(c), dl, np.minimum(dl, dr)))
    d[cgi > 0] = 0; sv("cgi_dist", (d // 25).astype(np.int32))
    sd = pd.read_csv(DL / "genomicSuperDups.txt.gz", sep="\t", header=None, usecols=[1, 2, 3], names=["chrom", "s", "e"])
    sd = sd[sd.chrom == chrom]; sv("segdup", cover(sd.s.values, sd.e.values, nbp, nb))
    u = pd.read_csv(DL / "k36.umap.bed.gz", sep="\t", header=None, skiprows=1, usecols=[0, 1, 2], names=["chrom", "s", "e"])
    u = u[u.chrom == chrom]; sv("umap36", cover(u.s.values, u.e.values, nbp, nb)); del u
    bl = pd.read_csv(g3.GENOME / "hg38-blacklist.v2.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
    bl = bl[bl.chrom == chrom]; sv("blacklist", cover(bl.s.values, bl.e.values, nbp, nb))
    # genes
    g = pd.read_csv(DL / "wgEncodeGencodeBasicV44.txt.gz", sep="\t", header=None, usecols=[1, 2, 3, 4, 5, 9, 10, 12],
                    names=["tx", "chrom", "strand", "s", "e", "es", "ee", "gene"])
    at = pd.read_csv(DL / "wgEncodeGencodeAttrsV44.txt.gz", sep="\t", header=None, usecols=[2, 4], names=["gtype", "tx"])
    g = g[g.chrom == chrom].merge(at, on="tx", how="left")
    pc = g[g.gtype == "protein_coding"]
    ex_s = np.concatenate([np.array(v.strip(",").split(","), int) for v in pc.es.values])
    ex_e = np.concatenate([np.array(v.strip(",").split(","), int) for v in pc.ee.values])
    sv("exon", cover(ex_s, ex_e, nbp, nb))
    tss = np.where(g.strand.values == "+", g.s.values, g.e.values - 1)
    order = np.argsort(tss); ts = tss[order]
    j = nearest(ts, x); sv("tss_any", (np.abs(x - ts[j]) // 25).astype(np.int32))
    ptss = np.where(pc.strand.values == "+", pc.s.values, pc.e.values - 1); psgn = np.where(pc.strand.values == "+", 1, -1)
    o = np.argsort(ptss); ptss, psgn = ptss[o], psgn[o]
    j = nearest(ptss, x); sv("tss_dist", (np.sign(x - ptss[j]) * psgn[j] * (np.abs(x - ptss[j]) // 25)).astype(np.int32))
    gg = pc.groupby(["gene", "strand"]).agg(s=("s", "min"), e=("e", "max")).reset_index()
    gg["len"] = gg.e - gg.s; gg = gg.sort_values("len").reset_index(drop=True)      # longest written last
    gp = np.zeros(nb, np.uint8); gm = np.zeros(nb, np.uint8); gid = np.full(nb, -1, np.int32); rel = np.full(nb, np.nan, np.float16)
    for i, (s, e, sd_) in enumerate(zip(gg.s.values, gg.e.values, gg.strand.values)):
        a, z = s // 25, max(e // 25, s // 25 + 1)
        (gp if sd_ == "+" else gm)[a:z] = 1; gid[a:z] = i
        t = (np.arange(a, z) - a + 0.5) / (z - a); rel[a:z] = t if sd_ == "+" else 1 - t
    sv("gb_plus", gp); sv("gb_minus", gm); sv("gene_id", gid); sv("gene_rel", rel)
    gg.to_csv(g3.ANNOT / f"genes_{chrom}.tsv", sep="\t")
    # cCRE (external experimental data: analysis only)
    cc = pd.read_csv(DL / "GRCh38-cCREs.bed", sep="\t", header=None, usecols=[0, 1, 2, 5], names=["chrom", "s", "e", "k"])
    cc = cc[cc.chrom == chrom]; cls = np.zeros(nb, np.uint8); ctb = np.zeros(nb, np.uint8)
    cm = {"PLS": 1, "pELS": 2, "dELS": 3, "DNase-H3K4me3": 4, "CTCF-only": 5}
    for s, e, kk in zip(cc.s.values, cc.e.values, cc.k.values):
        a, z = s // 25, (e - 1) // 25 + 1
        cls[a:z] = cm.get(kk.split(",")[0], 0); ctb[a:z] = int("CTCF-bound" in kk)
    sv("ccre", cls); sv("ccre_ctcf", ctb)
    print(chrom, "tables", int(time.time() - t0), flush=True)
    # phastCons
    awk = ('/^fixedStep/{split($3,a,"=");pos=a[2]-1;next}{b=int(pos/25);if(b!=cb){if(n)print cb,s,n;cb=b;s=0;n=0}'
           's+=$1;n++;pos++}END{if(n)print cb,s,n}')
    p = subprocess.run(f"zcat {DL}/{chrom}.phastCons100way.wigFix.gz | awk '{awk}' > {O}/phast.txt", shell=True)
    ph = np.full(nb, np.nan, np.float32)
    t = np.loadtxt(O / "phast.txt") if p.returncode == 0 else np.zeros((0, 3))
    if len(t):
        keep = t[:, 0] < nb
        acc = np.bincount(t[keep, 0].astype(int), t[keep, 1], minlength=nb); cnt = np.bincount(t[keep, 0].astype(int), t[keep, 2], minlength=nb)
        ph = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)
    sv("phast", ph.astype(np.float16)); (O / "phast.txt").unlink(missing_ok=True)
    print(chrom, "phast", int(time.time() - t0), flush=True)
    # motifs
    J = read_jaspar(); mj = {}
    rng = np.random.default_rng(0)
    for m in MOTIFS:
        if m not in J:
            mj[m] = None; continue
        mid_, pfm = J[m]
        pr = (pfm + 0.2) / (pfm.sum(1, keepdims=True) + 0.8)
        lo = np.log2(pr / 0.25).astype(np.float32)                     # [L x 4]
        L = lo.shape[0]
        best = None; strand = None; thr = []
        for sgn, M in ((1, lo), (-1, lo[::-1, ::-1])):
            M5 = np.concatenate([M, np.full((L, 1), -10, np.float32)], 1)
            acc = np.zeros(nbp - L + 1, np.float32)
            for jx in range(L):
                acc += M5[jx][seq[jx:nbp - L + 1 + jx]]
            thr.append(acc[rng.integers(0, acc.size, 2_000_000)])
            pad = np.full(nb * 25, -100, np.float32); pad[:min(acc.size, nb * 25)] = acc[:nb * 25]; del acc
            bm = pad.reshape(nb, 25).max(1); del pad
            if best is None:
                best, strand = bm, np.full(nb, 1, np.int8)
            else:
                strand[bm > best] = -1; best = np.maximum(best, bm)
        fn = m.replace("::", "_")
        sv(f"motif_{fn}", best.astype(np.float16))
        if m == "CTCF":
            sv("motif_CTCF_strand", strand)
        t = np.concatenate(thr)
        mj[m] = {"id": mid_, "L": int(L), "max": float(lo.max(1).sum()), "thr_1e-4": float(np.quantile(t, 1 - 1e-4)),
                 "thr_1e-5": float(np.quantile(t, 1 - 1e-5))}
        print(chrom, m, int(time.time() - t0), flush=True)
    (O / "motifs.json").write_text(json.dumps(mj, indent=1))
    (O / "DONE").write_text(str(time.time() - t0))
    return chrom, time.time() - t0


if __name__ == "__main__":
    r = pd.read_csv(DL / "rmsk.txt.gz", sep="\t", header=None, usecols=[10], names=["name"])
    names = ["none"] + r.name.value_counts().index.tolist()
    (g3.ANNOT / "rep_names.json").write_text(json.dumps(names)); del r
    (g3.ANNOT / "rep_classes.json").write_text(json.dumps(REP))
    todo = [c for c in CHROMS if not (g3.ANNOT / c / "DONE").exists()]
    with Pool(min(g3.NCPU, len(todo))) as p:
        for res in p.imap_unordered(one, todo):
            print("finished", res, flush=True)
    print("DONE")
