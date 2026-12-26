"""gaze4 lens A (question 1, forward): how much of expression is readable from a cell's tracks at genes.

    python a_forward.py                 fit on chr1 genes, test on chr8 + chr21 genes; cells held out one at a time
    python a_forward.py chr12,chr17     attack step only: apply the stored weights to the confirmation chromosomes
A1  per assay and region: correlation over test genes of (signal - mean of other cells) with (expression - mean of other cells), per cell.
A2  ridge on a panel of assays (9 regions each; a missing assay is filled with the cross-cell average), cell held out, in four feature sets:
    all = every track of the cell; inp = training-role tracks only (what the model sees as input); xm = cross-cell averages only
    (no information on the cell); and each with the mean expression of the other cells as a feature (+E).
A3  region ladder for the 'all' set: promoter; + body; + TES; + flanks; + rings.
Writes out/a_forward[_conf].json and cache/proxy_<chrom>.npz (proxy expression per cell and gene, from 'all' and from 'inp').
Protein-coding genes only. The unit of every summary is the cell type.
"""
import json, sys
from multiprocessing import Pool
import numpy as np
import g4
from g4 import g3

CONFMODE = len(sys.argv) > 1
TEST = tuple(sys.argv[1].split(",")) if CONFMODE else ("chr8", "chr21")
CH = ("chr1",) + TEST
D = {}
for c in CH:
    gi, E, CELLS, EM = g4.expr_for(c)
    D[c] = {"gi": gi, "E": E, "X": g4.regions(np.asarray(g4.gs("base", c))[:, gi]),
            "XM": {a: g4.regions(np.asarray(g4.gs("xsum", c)[k][gi]) / g4.NTRAIN[a]) for k, a in enumerate(g4.META["assays"]) if a in g4.NTRAIN and a != "chipseq-control"}}
IDX = g4.IDX
ROWS = {(r["cell"], r["assay"]): i for i, r in enumerate(IDX) if r["assay_class"] != "control"}
ASSAYS = sorted({a for (_, a) in ROWS})
NC = {a: sum(1 for c in CELLS if (c, a) in ROWS) for a in ASSAYS}
PANEL = [a for a in ASSAYS if NC[a] >= 8]
SUB = {"prom": [0], "prom+body": [0, 1], "+tes": [0, 1, 2], "+flanks": [0, 1, 2, 3, 4, 5, 6], "+rings": list(range(9))}
SUBI = {"+rings": list(range(9)), "promonly": [0], "noprom": [1, 2, 3, 4, 5, 6, 7, 8]}   # for the input-only proxy


def feat(cell, chrom, mode, regs=range(9)):
    regs = list(regs); cols = []
    for a in PANEL:
        xm = D[chrom]["XM"][a][:, regs]
        i = ROWS.get((cell, a))
        ok = i is not None and mode != "xm" and (mode == "all" or IDX[i]["in_eic"] == "train")
        if ok and IDX[i]["in_eic"] == "train":     # leave the cell out of its own cross-cell average
            xm = (xm * g4.NTRAIN[a] - D[chrom]["X"][i][:, regs]) / max(g4.NTRAIN[a] - 1, 1)
        cols += [D[chrom]["X"][i][:, regs] if ok else xm, xm]
    return np.concatenate(cols, 1)


def loo_mean(E, k):
    return (E.sum(1) - E[:, k]) / (E.shape[1] - 1)


def one(k):
    cell = CELLS[k]; others = [j for j in range(len(CELLS)) if j != k]
    res = {"cell": cell, "n_assays": sum(1 for a in ASSAYS if (cell, a) in ROWS), "n_inputs": sum(1 for a in ASSAYS if (cell, a) in ROWS and IDX[ROWS[(cell, a)]]["in_eic"] == "train")}
    yt = np.concatenate([D[c]["E"][:, k] for c in TEST]); bt = np.concatenate([loo_mean(D[c]["E"], k) for c in TEST])
    res["base_r2"] = g4.r2(yt, bt); prox = {}
    wdir = g4.CACHE4 / "proxyw"; wdir.mkdir(exist_ok=True)
    for mode in ("all", "inp", "xm"):
        for regname, regs in (SUB.items() if mode == "all" else SUBI.items() if mode == "inp" else [("+rings", SUB["+rings"])]):
            for plusE in (False, True):
                if regname != "+rings" and plusE:
                    continue
                key = f"{mode}|{regname}|{'E' if plusE else 'noE'}"
                wf = wdir / f"{cell}.{key.replace('|', '_').replace('+', 'p')}.npz"
                def build(cl, ch, kk):
                    F = feat(cl, ch, mode, regs)
                    return np.concatenate([F, loo_mean(D[ch]["E"], kk)[:, None]], 1) if plusE else F
                if CONFMODE:
                    z = np.load(wf); mu, sd, w, ym = z["mu"], z["sd"], z["w"], float(z["ym"])
                    Xt = np.concatenate([build(cell, c, k) for c in TEST]); Xt = np.where(np.isfinite(Xt), Xt, mu)
                    p = ((Xt - mu) / sd) @ w + ym
                else:
                    Xf = np.concatenate([build(CELLS[j], "chr1", j) for j in others]); yf = np.concatenate([D["chr1"]["E"][:, j] for j in others])
                    mu = np.nanmean(Xf, 0); sd = np.where(np.isfinite(Xf), Xf, mu).std(0) + 1e-6
                    pred, lam = g4.ridge_fit(Xf, yf)
                    Z = (np.where(np.isfinite(Xf), Xf, mu) - mu) / sd
                    w = np.linalg.solve(Z.T @ Z + lam * len(yf) / 100 * np.eye(Z.shape[1]), Z.T @ (yf - yf.mean()))
                    np.savez(wf, mu=mu, sd=sd, w=w, ym=yf.mean(), lam=lam)
                    p = pred(np.concatenate([build(cell, c, k) for c in TEST]))
                res[key] = {"r2": g4.r2(yt, p), "skill_vs_other_cells_mean": float(1 - ((yt - p) ** 2).sum() / ((yt - bt) ** 2).sum()),
                            "r_specific": g4.pear(p - bt, yt - bt), "r": g4.pear(p, yt)}
                if not plusE and ((regname == "+rings" and mode in ("all", "inp")) or (mode == "inp" and regname in ("promonly", "noprom"))):
                    pk = mode if regname == "+rings" else mode + "_" + regname
                    prox[pk] = p
                    if not CONFMODE:      # proxy on the fit chromosome too (the cell is held out of the fit)
                        prox[pk + "_chr1"] = pred(build(cell, "chr1", k))
    return res, prox


def a1():
    out = {}
    for a in ASSAYS:
        cs = [c for c in CELLS if (c, a) in ROWS]
        if len(cs) < 4:
            continue
        ks = [CELLS.index(c) for c in cs]; rows = [ROWS[(c, a)] for c in cs]
        X = np.concatenate([D[c]["X"][rows] for c in TEST], 1)          # cells x genes x 9
        E = np.concatenate([D[c]["E"][:, ks] for c in TEST], 0).T        # cells x genes
        dX = X - (X.sum(0, keepdims=True) - X) / (len(cs) - 1); dE = E - (E.sum(0, keepdims=True) - E) / (len(cs) - 1)
        out[a] = {"n_cells": len(cs), "class": IDX[rows[0]]["assay_class"]}
        for ri, rn in enumerate(g4.REG):
            rs = [g4.pear(dX[j, :, ri], dE[j]) for j in range(len(cs))]; ra = [g4.pear(X[j, :, ri], E[j]) for j in range(len(cs))]
            out[a][rn] = {"r_specific": g3.summ(rs), "r_absolute": g3.summ(ra)}
    return out


if __name__ == "__main__":
    with Pool(g4.NCPU) as p:
        res = p.map(one, range(len(CELLS)))
    R = [r for r, _ in res]
    keys = [k for k in R[0] if "|" in k]
    summ = {k: {m: g3.summ([r[k][m] for r in R]) for m in ("r2", "skill_vs_other_cells_mean", "r_specific", "r")} for k in keys}
    summ["base_r2"] = g3.summ([r["base_r2"] for r in R])
    q = {c: EM[c]["quality"] for c in CELLS}
    for grp in ("same donor", "same term only"):
        summ["inp|+rings|E|" + grp] = g3.summ([r["inp|+rings|E"]["skill_vs_other_cells_mean"] for r in R if q[r["cell"]] == grp])
        summ["all|+rings|E|" + grp] = g3.summ([r["all|+rings|E"]["skill_vs_other_cells_mean"] for r in R if q[r["cell"]] == grp])
    tag = "_conf" if CONFMODE else ""
    PK = ("all", "inp", "inp_promonly", "inp_noprom")
    g4.dump(f"a_forward{tag}.json", {"test": TEST, "panel": PANEL, "n_cells_by_assay": NC, "cells": R, "summary": summ, "a1": a1()})
    if not CONFMODE:
        np.savez(g4.CACHE4 / "proxy_chr1.npz", gi=D["chr1"]["gi"], cells=np.array(CELLS), **{mode: np.stack([pr[mode + "_chr1"] for _, pr in res]) for mode in PK})
    n = 0
    for c in TEST:
        m = len(D[c]["gi"])
        np.savez(g4.CACHE4 / f"proxy_{c}.npz", gi=D[c]["gi"], cells=np.array(CELLS), **{mode: np.stack([pr[mode][n:n + m] for _, pr in res]) for mode in PK})
        n += m
    for k in ("base_r2",):
        print(k, summ[k]["median"])
    for k in keys:
        print(k, {m: round(summ[k][m]["median"], 3) for m in summ[k]})
    print("DONE")
