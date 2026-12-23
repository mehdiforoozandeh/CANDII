"""Stage 4: structure across assays within a cell.

For the cells with the most base views: the assay x assay correlation of the study transform at
six resolutions (25 bp to 10 kb), each assay predicted from all other assays of the same cell by
least squares (fit chr1, test chr8 + chr21), and lagged cross-correlation at 25 bp out to 10 kb.
Writes out/xassay.json.
"""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np

from . import common as C
from .xcell import fit, gram, lin_eval

RES = [1, 4, 16, 40, 200, 400]
LAGS = [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 400]
CORE = ["DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3",
        "H3K9ac", "H3K4me2", "H2AFZ", "H3K79me2", "H4K20me1", "chipseq-control"]
NCELL = 20


def one(job):
    cell, rows = job
    v = C.valid()
    B = C.mat("base")
    nfit = C.segs()[0][2]
    names = [r["assay"] for r in rows]
    cs = [np.asarray(B[int(r["row"])]) for r in rows]
    out = {"cell": cell, "assays": names, "rows": [int(r["row"]) for r in rows],
           "in_eic": [r["in_eic"] for r in rows], "corr": {}, "ols": {}, "best": {}}
    n = len(rows)
    for res in RES:
        cols = []
        for c in cs:
            s, ok = C.pool(c, v, res)
            cols.append(np.arcsinh(s[ok] / s[ok].mean()).astype(np.float32))
        isfit = (np.arange(ok.size) < nfit // res)[ok]
        X = np.vstack(cols)
        Cm = np.corrcoef(X)
        out["corr"][res] = Cm.tolist()
        ols, best = [], []
        Gf, Gt = gram(X[:, isfit]), gram(X[:, ~isfit])
        for t in range(n):
            # every other assay of the cell (the control included) is a feature
            F = np.zeros((n, n + 1))
            for a_, j in enumerate([j for j in range(n) if j != t]):
                F[a_, j] = 1
            F[-1, -1] = 1
            cf = fit(Gf, F, t)
            ols.append(lin_eval(Gt, cf[:-1], cf[-1], t)[0])
            cc = Cm[t].copy()
            cc[t] = -2
            best.append([names[int(np.argmax(cc))], float(cc.max())])
        out["ols"][res] = ols
        out["best"][res] = best
        if res == 1:
            keep = [j for j in range(n) if names[j] in CORE]
            Z = []
            for j in keep:
                z = np.zeros(v.size, np.float32)
                x = X[j]
                z[v] = (x - x.mean()) / x.std()
                Z.append(z)
            lag = {}
            nv = float(v.sum())
            for a in range(len(keep)):
                for b in range(a, len(keep)):
                    cur = []
                    for k in LAGS:
                        if k == 0:
                            cur.append(float(np.dot(Z[a], Z[b]) / nv))
                        else:
                            cur.append(float(0.5 * (np.dot(Z[a][:-k], Z[b][k:]) +
                                                    np.dot(Z[a][k:], Z[b][:-k])) / nv))
                    lag[f"{names[keep[a]]}|{names[keep[b]]}"] = cur
            out["lag"] = lag
            del Z
    return out


def main():
    idx = [r for r in C.index("base") if not r["error"]]
    ctl = {r["measurement_id"]: r for r in idx if r["assay_class"] == "control"}
    cells = {}
    for r in idx:
        if r["assay_class"] == "control" or not r["cell"]:
            continue
        d = cells.setdefault(r["cell"], {})
        if r["assay"] not in d or r["layer"] == "uniform":
            d[r["assay"]] = r
    jobs = []
    for cell in sorted(cells, key=lambda c: -len(cells[c]))[:NCELL]:
        rows = [cells[cell][a] for a in sorted(cells[cell])]
        cm = [r["control_measurement_id"] for r in rows if r["control_measurement_id"] in ctl]
        if cm:
            rows.append(ctl[max(set(cm), key=cm.count)])
        jobs.append((cell, rows))
    with Pool(min(max(C.NCPU // 3, 1), len(jobs))) as p:
        res = p.map(one, jobs, chunksize=1)
    C.dump("xassay.json", {"res": RES, "lags": LAGS, "core": CORE, "cells": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
