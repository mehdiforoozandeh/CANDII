"""gaze4 shared pieces. Reuses the third gaze's library (g3) and cache, read only.

Discovery chromosomes: chr1, chr8, chr21. Confirmation chromosomes (chosen in CHARTER.md before any look,
opened once in the attack step): chr12, chr17. Blind rows are dropped at the table read (g3.rows).
The third gaze's cache holds chr1, chr8, chr21 (and chr10, chr19, not used here); this gaze's cache holds chr12, chr17
count arrays and the gene-level summaries of all five chromosomes.
"""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/project/compbio-lab/mfa76/gaze3/code")
import g3  # noqa: E402

G4 = Path("/project/compbio-lab/mfa76/gaze4_rna")
CACHE4, OUT4, PRED4, RNA = G4 / "cache", G4 / "out", G4 / "pred", G4 / "rna"
DISC = ("chr1", "chr8", "chr21")
CONF = ("chr12", "chr17")
ALL = DISC + CONF
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
IDX = g3.index(); META = g3.meta(); MEANS = META["means"]
NF = 96
# feature layout of a gene summary (strand-oriented; + is the direction of transcription)
F_TSS = slice(0, 40)     # TSS -5 kb .. +5 kb in 250 bp steps
F_TES = slice(40, 80)    # TES -5 kb .. +5 kb in 250 bp steps
F_BODY = slice(80, 90)   # TSS .. TES in 10 equal parts
F_UP50, F_UP10, F_DN10, F_DN50, F_RING20, F_RING100 = 90, 91, 92, 93, 94, 95
PROM = slice(16, 24)     # TSS +-1 kb inside F_TSS


def cdir(chrom):
    """cache folder that holds the 25 bp arrays of a chromosome"""
    return (g3.CACHE if chrom in g3.DISC else CACHE4) / chrom


def mat(name, chrom):
    return np.load(cdir(chrom) / f"{name}.npy", mmap_mode="r")


def genes(chrom):
    import pandas as pd
    return pd.read_csv(CACHE4 / f"genes_{chrom}.tsv", sep="\t")


def gs(name, chrom):
    return np.load(CACHE4 / chrom / f"gs_{name}.npy", mmap_mode="r")


def dump(name, obj):
    OUT4.mkdir(parents=True, exist_ok=True)
    (OUT4 / name).write_text(json.dumps(obj, indent=1, default=float))


def intervals(tssb, tesb, sgn, nb):
    """bin intervals [G x 98 x 2] for the 96 features (the two rings use two intervals each)"""
    G = len(tssb); out = np.zeros((G, 98, 2), np.int64)

    def put(k, anchor, a, b):          # oriented bin offsets [a, b) around anchor
        lo = np.where(sgn > 0, anchor + a, anchor - b + 1); hi = np.where(sgn > 0, anchor + b, anchor - a + 1)
        out[:, k, 0] = lo; out[:, k, 1] = hi
    for j in range(40):
        put(j, tssb, (j - 20) * 10, (j - 19) * 10)
        put(40 + j, tesb, (j - 20) * 10, (j - 19) * 10)
    n = np.abs(tesb - tssb) + 1
    for d in range(10):
        a = (d * n) // 10; b = ((d + 1) * n) // 10
        put(80 + d, tssb, a, b)
    put(90, tssb, -2000, -400); put(91, tssb, -400, -200)
    put(92, tesb, 200, 400); put(93, tesb, 400, 2000)
    put(94, tssb, -800, -200); put(96, tssb, 200, 800)
    put(95, tssb, -4000, -800); put(97, tssb, 800, 4000)
    return np.clip(out, 0, nb)


def summarize(x, valid, iv):
    """mean of x over the valid bins of each interval -> float32 [G x 96]; nan where no valid bin"""
    cs = np.concatenate([[0.0], np.cumsum(np.where(valid, x, 0), dtype=np.float64)])
    cv = np.concatenate([[0], np.cumsum(valid, dtype=np.int64)])
    S = cs[iv[..., 1]] - cs[iv[..., 0]]; N = (cv[iv[..., 1]] - cv[iv[..., 0]]).astype(np.float64)
    S[:, 94] += S[:, 96]; N[:, 94] += N[:, 96]; S[:, 95] += S[:, 97]; N[:, 95] += N[:, 97]
    S, N = S[:, :96], N[:, :96]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(N > 0, S / N, np.nan).astype(np.float32)


def gene_iv(chrom):
    g = genes(chrom); nb = mat("valid", chrom).shape[0]
    return intervals(g.tss.values // 25, g.tes.values // 25, np.where(g.strand.values == "+", 1, -1), nb)


# ---------- gene-level helpers ----------
REG = ("prom", "body", "tes", "up10", "up50", "dn10", "dn50", "ring20", "ring100")


def regions(X):
    """[..., 96] -> [..., 9] collapsed regions (see REG): promoter = TSS +-1 kb, body = deciles 2..10, tes = TES +-1 kb"""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.stack([np.nanmean(X[..., 16:24], -1), np.nanmean(X[..., 81:90], -1), np.nanmean(X[..., 56:64], -1),
                         X[..., 91], X[..., 90], X[..., 92], X[..., 93], X[..., 94], X[..., 95]], -1)


def expr_for(chrom, pc_only=True):
    """(gene table rows kept, E [genes x cells], cells, meta) aligned to the gene table of a chromosome"""
    z = np.load(CACHE4 / "expr.npz"); pos = {g: k for k, g in enumerate(z["genes"])}
    g = genes(chrom); keep = np.array([(x in pos) and (not pc_only or t == "protein_coding") for x, t in zip(g.gene.values, g.gtype.values)])
    idx = np.flatnonzero(keep); E = z["E"][[pos[x] for x in g.gene.values[idx]]]
    return idx, E, [str(c) for c in z["cells"]], json.loads((CACHE4 / "expr_meta.json").read_text())


def expr_reps(chrom, gidx):
    z = np.load(CACHE4 / "expr.npz"); pos = {g: k for k, g in enumerate(z["genes"])}
    g = genes(chrom)
    return z["R"][[pos[x] for x in g.gene.values[gidx]]], [str(c) for c in z["file_cell"]]


def rows_of(cell=None, assay=None, role=None, control=False):
    return [i for i, r in enumerate(IDX) if (cell is None or r["cell"] == cell) and (assay is None or r["assay"] == assay)
            and (role is None or r["in_eic"] == role) and (control or r["assay_class"] != "control")]


NTRAIN = {}
for _r in IDX:
    if _r["in_eic"] == "train":
        NTRAIN[_r["assay"]] = NTRAIN.get(_r["assay"], 0) + 1


def xmean_gs(chrom, i=None, assay=None, X=None):
    """gene summary of the cross-cell average of an assay over training cells, leaving out row i if it is a training row"""
    a = assay or IDX[i]["assay"]; xs = gs("xsum", chrom)[META["assays"].index(a)]
    if i is not None and IDX[i]["in_eic"] == "train":
        own = np.asarray((gs("base", chrom) if X is None else X)[i], np.float32)
        return (xs - own) / max(NTRAIN[a] - 1, 1)
    return xs / NTRAIN[a]


def ridge_fit(X, y, lams=(0.01, 0.1, 1, 10, 100), seed=0):
    """standardized ridge; lambda (times n) chosen on a 20% holdout of the fit rows; returns predict function and lambda"""
    mu = np.nanmean(X, 0); X = np.where(np.isfinite(X), X, mu); sd = X.std(0) + 1e-6
    Z = (X - mu) / sd; ym = y.mean()
    r = np.random.default_rng(seed); h = r.random(len(y)) < 0.2
    best = None
    A = Z[~h].T @ Z[~h]; b = Z[~h].T @ (y[~h] - ym)
    for lam in lams:
        w = np.linalg.solve(A + lam * (~h).sum() / 100 * np.eye(Z.shape[1]), b)
        e = ((Z[h] @ w + ym - y[h]) ** 2).mean()
        if best is None or e < best[0]:
            best = (e, lam)
    lam = best[1]
    w = np.linalg.solve(Z.T @ Z + lam * len(y) / 100 * np.eye(Z.shape[1]), Z.T @ (y - ym))

    def pred(Xn):
        Xn = np.where(np.isfinite(Xn), Xn, mu)
        return ((Xn - mu) / sd) @ w + ym
    return pred, lam


def r2(y, p):
    return float(1 - ((y - p) ** 2).sum() / (((y - y.mean()) ** 2).sum() + 1e-30))


def pear(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10:
        return float("nan")
    return g3.pearson(np.asarray(a[m], np.float64), np.asarray(b[m], np.float64))


def by_cell(vals, cells):
    """median per cell type, then summary over cell types (the independent unit)"""
    d = {}
    for v, c in zip(vals, cells):
        if np.isfinite(v):
            d.setdefault(c, []).append(v)
    m = np.array([np.median(v) for v in d.values()])
    s = g3.summ(m); s["n_cells"] = int(len(m)); s["n_units"] = int(sum(len(v) for v in d.values()))
    if len(m) >= 5:
        from scipy.stats import wilcoxon
        try:
            s["p_wilcoxon"] = float(wilcoxon(m).pvalue)
        except Exception:
            s["p_wilcoxon"] = None
    return s
