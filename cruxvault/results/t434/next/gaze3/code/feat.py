"""gaze3: sequence and annotation feature matrices at 25 bp (subsampled), 1 kb and 10 kb.

Two groups. "seq": computable from the reference sequence alone (k-mers, CpG, CpG islands,
RepeatMasker classes, motif matches, Umap mappability, segmental duplications).
"ann": needs a catalog or cross-species alignment (GENCODE genes, phastCons).
"""
import json
import numpy as np
from scipy.ndimage import uniform_filter1d
import g3

MOT = ["CTCF", "SP1", "NRF1", "YY1", "GABPA", "CREB1", "FOS_JUN", "CEBPB", "GATA1", "HNF4A", "FOXA1",
       "REST", "TP53", "NFYA", "KLF4", "ZNF143", "SPI1", "RUNX1", "MEF2A", "TBP"]
NREP = 17


def motif_thr(chrom):
    j = json.loads((g3.ANNOT / chrom / "motifs.json").read_text())
    return {k.replace("::", "_"): v["thr_1e-4"] for k, v in j.items() if v}


def blocks(x, k, how="mean"):
    n = (x.shape[0] // k) * k
    y = x[:n].reshape(-1, k, *x.shape[1:]).astype(np.float32)
    return y.mean(1) if how == "mean" else y.max(1)


def coarse(chrom, k=40):
    """(names, groups, X[blocks x F]) at k bins per block (k = 40: 1 kb)."""
    A = lambda n: np.asarray(g3.ann(n, chrom))
    nb = A("gc").shape[0]; n1 = nb // k
    cols, names, grp = [], [], []
    def add(n, x, g="seq"):
        cols.append(np.asarray(x, np.float32).reshape(n1, -1)); names.extend([n] if cols[-1].shape[1] == 1 else [f"{n}{i}" for i in range(cols[-1].shape[1])]); grp.extend([g] * cols[-1].shape[1])
    k4 = np.asarray(g3.ann("k4_1kb", chrom), np.float32) / 1000.0          # [1 kb blocks x 256]
    if k != 40:
        k4 = blocks(k4[:(n1 * k // 40)], k // 40)
    add("k4_", k4[:n1])
    gc = blocks(A("gc"), k) / 25; cpg = blocks(A("cpg"), k) / 25
    add("gc", gc); add("cpg", cpg); add("cpg_oe", cpg / np.maximum((gc / 2) ** 2, 1e-3))
    for w in (10, 100):
        add(f"gc_s{w}", uniform_filter1d(gc, w, mode="nearest")); add(f"cpg_s{w}", uniform_filter1d(cpg, w, mode="nearest"))
    cgi = blocks(A("cgi"), k) / 25; add("cgi", cgi); add("cgi_any", cgi > 0)
    add("cgi_logdist", np.log10(1 + blocks(A("cgi_dist"), k)))
    rc = A("rep_class"); add("rep_", np.stack([blocks(rc == c, k) for c in range(NREP)], 1))
    rd = A("rep_div").astype(np.float32); add("rep_div", blocks(np.where(rc > 0, rd, 0), k) / 1000)
    thr = motif_thr(chrom)
    for m in MOT:
        if m in thr:
            s = np.asarray(g3.ann(f"motif_{m}", chrom), np.float32)
            add(f"mhit_{m}", blocks(s >= thr[m], k)); add(f"mmax_{m}", np.maximum(blocks(s, k, "max") - thr[m], -5))
    add("segdup", blocks(A("segdup"), k) / 25); add("umap", blocks(A("umap36"), k) / 25)
    td = A("tss_dist").astype(np.float32)
    add("tss_logdist", np.log10(1 + np.abs(blocks(td, k))), "ann"); add("tss_down", blocks(td > 0, k), "ann")
    add("tss_anylog", np.log10(1 + blocks(A("tss_any"), k)), "ann")
    add("tss_1kb", blocks(np.abs(td) < 40, k), "ann"); add("tss_5kb", blocks(np.abs(td) < 200, k), "ann")
    add("gb_plus", blocks(A("gb_plus"), k), "ann"); add("gb_minus", blocks(A("gb_minus"), k), "ann")
    add("exon", blocks(A("exon"), k) / 25, "ann")
    rel = np.nan_to_num(A("gene_rel").astype(np.float32), nan=-1.0); add("gene_rel", blocks(rel, k), "ann")
    ph = np.nan_to_num(A("phast").astype(np.float32), nan=0.0); add("phast", blocks(ph, k), "ann"); add("phast_max", blocks(ph, k, "max"), "ann")
    return names, np.array(grp), np.concatenate(cols, 1)


def fine(chrom, sel):
    """(names, groups, X[len(sel) x F]) at 25 bp for the bin indices sel."""
    A = lambda n: np.asarray(g3.ann(n, chrom))
    cols, names, grp = [], [], []
    def add(n, x, g="seq"):
        x = np.asarray(x, np.float32).reshape(len(sel), -1)
        cols.append(x); names.extend([n] if x.shape[1] == 1 else [f"{n}{i}" for i in range(x.shape[1])]); grp.extend([g] * x.shape[1])
    add("di", A("di16")[sel] / 24.0)
    gc = A("gc").astype(np.float32) / 25; cpg = A("cpg").astype(np.float32) / 25
    add("gc", gc[sel]); add("cpg", cpg[sel])
    for w in (5, 40, 400, 4000):
        add(f"gc_s{w}", uniform_filter1d(gc, w, mode="nearest")[sel]); add(f"cpg_s{w}", uniform_filter1d(cpg, w, mode="nearest")[sel])
    add("cgi", A("cgi")[sel] > 0); add("cgi_logdist", np.log10(1 + A("cgi_dist")[sel]))
    rc = A("rep_class")[sel]; add("rep_", np.stack([rc == c for c in range(NREP)], 1))
    add("rep_div", np.where(rc > 0, A("rep_div")[sel], 0) / 1000)
    thr = motif_thr(chrom)
    for m in MOT:
        if m in thr:
            s = np.asarray(g3.ann(f"motif_{m}", chrom), np.float32)
            add(f"mmax_{m}", np.maximum(s[sel] - thr[m], -5))
            add(f"mnear_{m}", uniform_filter1d((s >= thr[m]).astype(np.float32), 9, mode="nearest")[sel])
    add("segdup", A("segdup")[sel] / 25); add("umap", A("umap36")[sel] / 25)
    td = A("tss_dist")[sel].astype(np.float32)
    add("tss_logdist", np.log10(1 + np.abs(td)), "ann"); add("tss_down", td > 0, "ann")
    add("tss_down_log", np.where(td > 0, np.log10(1 + np.abs(td)), 0), "ann")
    add("tss_anylog", np.log10(1 + A("tss_any")[sel]), "ann")
    add("gb_plus", A("gb_plus")[sel], "ann"); add("gb_minus", A("gb_minus")[sel], "ann"); add("exon", A("exon")[sel] / 25, "ann")
    add("gene_rel", np.nan_to_num(A("gene_rel")[sel].astype(np.float32), nan=-1.0), "ann")
    ph = np.nan_to_num(A("phast").astype(np.float32), nan=0.0)
    add("phast", ph[sel], "ann"); add("phast_s5", uniform_filter1d(ph, 5, mode="nearest")[sel], "ann")
    return names, np.array(grp), np.concatenate(cols, 1)


def ridge_fit(X, Y, lam=1e-3):
    mu = X.mean(0); sd = X.std(0) + 1e-6; Z = (X - mu) / sd; ym = Y.mean(0)
    A = Z.T.astype(np.float64) @ Z; A += lam * len(Z) * np.eye(A.shape[0])
    W = np.linalg.solve(A, Z.T.astype(np.float64) @ (Y - ym))
    return lambda Xn: ((Xn - mu) / sd) @ W + ym


def mlp_fit(X, Y, epochs=20, hidden=256, seed=0, wd=1e-4):
    import torch
    torch.manual_seed(seed); torch.set_num_threads(g3.NCPU)
    mu = X.mean(0); sd = X.std(0) + 1e-6; ym = Y.mean(0); ys = Y.std(0) + 1e-6
    Xt = torch.tensor((X - mu) / sd, dtype=torch.float32); Yt = torch.tensor((Y - ym) / ys, dtype=torch.float32)
    net = torch.nn.Sequential(torch.nn.Linear(X.shape[1], hidden), torch.nn.GELU(), torch.nn.Linear(hidden, hidden),
                              torch.nn.GELU(), torch.nn.Linear(hidden, Y.shape[1]))
    opt = torch.optim.AdamW(net.parameters(), 2e-3, weight_decay=wd)
    n = len(Xt); bs = 2048; steps = epochs * (n // bs + 1)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, 3e-3, total_steps=steps)
    for _ in range(epochs):
        perm = torch.randperm(n)
        for b in range(0, n, bs):
            j = perm[b:b + bs]
            loss = ((net(Xt[j]) - Yt[j]) ** 2).mean()
            opt.zero_grad(); loss.backward(); opt.step(); sched.step()
    net.eval()
    def pred(Xn):
        with torch.no_grad():
            return net(torch.tensor((Xn - mu) / sd, dtype=torch.float32)).numpy() * ys + ym
    return pred


def r2(y, p):
    y = np.asarray(y, np.float64); p = np.asarray(p, np.float64)
    return 1 - ((y - p) ** 2).sum(0) / (((y - y.mean(0)) ** 2).sum(0) + 1e-30)


def corr_cols(a, b):
    a = a - a.mean(0); b = b - b.mean(0)
    return (a * b).sum(0) / np.sqrt((a * a).sum(0) * (b * b).sum(0) + 1e-30)
