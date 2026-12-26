"""gaze4 lens B (question 1, reverse): does expression explain a track's signal at genes beyond the cell's other tracks?

    python b_reverse.py                fit over chr1 genes, test over chr8 + chr21 genes
    python b_reverse.py chr12,chr17    attack step only: same fit on chr1, test on the confirmation chromosomes
For each non-control track (cell c, assay a) of a cell with RNA-seq and each of 4 regions (promoter, body, TES, ring 5-20 kb):
  m0   ridge over genes: cross-cell average of a (4 regions) + every training-role track of c with another assay (4 regions) + their cross-cell averages
  mE   m0 + measured expression of c (E, E^2) and the mean expression of the other cells (Em, Em^2)
  mP   m0 + expression proxy of c computed from its training-role tracks (P, P^2) + (Em, Em^2)      [needs no RNA of this cell]
  mM   m0 + the expression of a different cell in place of E (control: generic expression level)
  mEm  m0 + (Em, Em^2) only (control: gene-level mean expression)
R2 on the test genes; 'rel' is the reliability of the target from its two read halves (noise ceiling).
The unit of every summary is the cell type. Writes out/b_reverse[_conf].json.
"""
import sys
from multiprocessing import Pool
import numpy as np
import g4
from g4 import g3

TEST = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("chr8", "chr21")
CH = ("chr1",) + TEST
RS = [0, 1, 2, 7]; RN = [g4.REG[r] for r in RS]
IDX = g4.IDX
D = {}
for c in CH:
    gi, E, CELLS, EM = g4.expr_for(c)
    pz = np.load(g4.CACHE4 / f"proxy_{c}.npz"); assert np.array_equal(pz["gi"], gi)
    D[c] = {"gi": gi, "E": E, "P": pz["inp"],
            "X": g4.regions(np.asarray(g4.gs("base", c))[:, gi])[..., RS],
            "N": (g4.regions(np.asarray(g4.gs("pr1", c))[:, gi].astype(np.float32))[..., RS] - g4.regions(np.asarray(g4.gs("pr2", c))[:, gi].astype(np.float32))[..., RS]) / 2,
            "XS": {a: g4.regions(np.asarray(g4.gs("xsum", c)[k][gi]))[..., RS] for k, a in enumerate(g4.META["assays"])}}


def xm(c, a, i=None):
    xs = D[c]["XS"][a]
    if i is not None and IDX[i]["in_eic"] == "train":
        return (xs - D[c]["X"][i]) / max(g4.NTRAIN[a] - 1, 1)
    return xs / g4.NTRAIN[a]


def one(i):
    r = IDX[i]; cell, a = r["cell"], r["assay"]; k = CELLS.index(cell)
    inputs = [j for j in g4.rows_of(cell=cell, role="train") if j != i and IDX[j]["assay"] != a]
    km = (k + 7) % len(CELLS)

    def F(c, grp):
        cols = [xm(c, a, i)] + [D[c]["X"][j] for j in inputs] + [xm(c, IDX[j]["assay"], j) for j in inputs]
        E = D[c]["E"]; Em = (E.sum(1) - E[:, k]) / (E.shape[1] - 1)
        e = {"0": [], "E": [E[:, k], E[:, k] ** 2, Em, Em ** 2], "P": [D[c]["P"][k], D[c]["P"][k] ** 2, Em, Em ** 2],
             "M": [E[:, km], E[:, km] ** 2, Em, Em ** 2], "Em": [Em, Em ** 2]}[grp]
        return np.concatenate(cols + [np.stack(e, 1)] if e else cols, 1)
    out = {"row": i, "cell": cell, "assay": a, "class": r["assay_class"], "role": r["in_eic"], "n_inputs": len(inputs), "lab": r["lab"]}
    for ri, rn in enumerate(RN):
        y1 = D["chr1"]["X"][i][:, ri]; yt = np.concatenate([D[c]["X"][i][:, ri] for c in TEST])
        nt = np.concatenate([D[c]["N"][i][:, ri] for c in TEST])
        ok1 = np.isfinite(y1); okt = np.isfinite(yt)
        o = {"rel": float(1 - np.nanvar(nt[okt]) / np.var(yt[okt])), "r2_xmean": g4.r2(yt[okt], np.concatenate([xm(c, a, i)[:, ri] for c in TEST])[okt])}
        for grp in ("0", "E", "P", "M", "Em"):
            pred, lam = g4.ridge_fit(F("chr1", grp)[ok1], y1[ok1])
            p = pred(np.concatenate([F(c, grp) for c in TEST]))[okt]
            o["r2_" + grp] = g4.r2(yt[okt], p)
        out[rn] = o
    return out


if __name__ == "__main__":
    rows = [i for i, r in enumerate(IDX) if r["assay_class"] != "control" and r["cell"] in CELLS]
    with Pool(g4.NCPU) as p:
        res = p.map(one, rows, chunksize=4)
    summ = {}
    cls = sorted({r["class"] for r in res})
    groups = {"all": lambda r: True, **{c: (lambda r, c=c: r["class"] == c) for c in cls},
              "inputs<=3": lambda r: r["n_inputs"] <= 3, "inputs4-9": lambda r: 4 <= r["n_inputs"] <= 9, "inputs>=10": lambda r: r["n_inputs"] >= 10,
              "same donor": lambda r: EM[r["cell"]]["quality"] == "same donor", "same term only": lambda r: EM[r["cell"]]["quality"] != "same donor",
              "val": lambda r: r["role"] == "val"}
    for a in sorted({r["assay"] for r in res}):
        if sum(1 for r in res if r["assay"] == a) >= 4:
            groups["assay:" + a] = (lambda r, a=a: r["assay"] == a)
    for gn, f in groups.items():
        rr = [r for r in res if f(r)]
        if not rr:
            continue
        summ[gn] = {}
        for rn in RN:
            cells = [r["cell"] for r in rr]
            d = {"n_tracks": len(rr)}
            for k in ("rel", "r2_xmean", "r2_0", "r2_E", "r2_P", "r2_M", "r2_Em"):
                d[k] = g4.by_cell([r[rn][k] for r in rr], cells)
            for nm, x, y in (("dE", "r2_E", "r2_0"), ("dP", "r2_P", "r2_0"), ("dM", "r2_M", "r2_0"), ("dEm", "r2_Em", "r2_0"), ("E_minus_P", "r2_E", "r2_P"), ("E_minus_M", "r2_E", "r2_M")):
                d[nm] = g4.by_cell([r[rn][x] - r[rn][y] for r in rr], cells)
            d["dE_share_of_gap"] = g4.by_cell([(r[rn]["r2_E"] - r[rn]["r2_0"]) / max(r[rn]["rel"] - r[rn]["r2_0"], 1e-3) for r in rr], cells)
            summ[gn][rn] = d
    g4.dump("b_reverse%s.json" % ("_conf" if len(sys.argv) > 1 else ""), {"test": TEST, "tracks": res, "summary": summ})
    for gn in ("all", *cls, "inputs<=3", "inputs>=10"):
        for rn in RN:
            d = summ[gn][rn]
            print(gn, rn, "n", d["n_tracks"], d["dE"]["n_cells"], "rel %.2f r2_0 %.3f dE %.4f [%.4f %.4f] dP %.4f dM %.4f dEm %.4f" % (
                d["rel"]["median"], d["r2_0"]["median"], d["dE"]["median"], *d["dE"]["ci95"], d["dP"]["median"], d["dM"]["median"], d["dEm"]["median"]))
    print("DONE")
