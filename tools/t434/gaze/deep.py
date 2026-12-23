"""Stage 6 (deep dive): how far simple linear predictors go toward the noise ceiling at 25 bp.

For every validation track and every third training track (left out), predict the study
transform of the target from training tracks only, fitted on chr1 (every 4th valid bin) and
scored on chr8 + chr21 (every 2nd valid bin). Feature groups:
  mean   the mean of the same assay over the other cells
  xc     mean + 5 principal directions of the other cells (same assay)
  sa     the other assays of the same cell (its control included), same position
  sam    for each of those assays, its mean over the other cells
  sm     xc and sa smoothed with 125 bp and 1 kb boxes (context and denoised inputs)
  gx     products: (cross-cell mean at 1 kb) x (each same-cell assay at 1 kb), a gate term
Ladders: mean | xc | sa | xc+sa | xc+sa+sam | all. Also: the mean of the 5 nearest cells,
nearest by the target assay itself (oracle) or by the cell's OTHER assays (usable in practice).
Writes out/deep.json and cache/assay_sum.npy.
"""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np
from scipy.ndimage import uniform_filter1d

from . import common as C
from .xcell import fit, lin_eval

G = {}


def tracks():
    idx = [r for r in C.index("base") if not r["error"]]
    pick = {}
    for r in idx:
        if r["assay_class"] == "control" or not r["cell"]:
            continue
        k = r["eic_track"]
        if k not in pick or r["layer"] == "uniform":
            pick[k] = r
    ctl = {r["measurement_id"]: r for r in idx if r["assay_class"] == "control"
           and r["in_eic"] == "train"}
    return sorted(pick.values(), key=lambda r: r["eic_track"]), ctl


def t_of(row):
    return C.tr(np.asarray(C.mat("base")[int(row["row"])]), G["means"][int(row["row"])])


def one(ti):
    T, ctl, P, pfit = G["T"], G["ctl"], G["P"], G["pfit"]
    tgt = T[ti]
    v = G["valid"]
    fi, te = G["fi"], G["te"]
    a, c = tgt["assay"], tgt["cell"]
    train = [j for j, r in enumerate(T) if r["in_eic"] == "train" and j != ti]
    src = [j for j in train if T[j]["assay"] == a and T[j]["cell"] != c]
    sa = [j for j in train if T[j]["cell"] == c and T[j]["assay"] != a]
    rec = {"track": tgt["eic_track"], "row": int(tgt["row"]), "assay": a, "cell": c,
           "in_eic": tgt["in_eic"], "n_src": len(src), "n_sa": len(sa),
           "sa_assays": [T[j]["assay"] for j in sa]}
    if len(src) < 2:
        return rec
    y = t_of(tgt)
    feats, names = [], []

    def add(x, name, smooth):
        feats.append((x[fi], x[te]))
        names.append(name)
        s = None
        if smooth:
            for w in (5, 41):
                s = uniform_filter1d(x, w, mode="constant")
                feats.append((s[fi], s[te]))
                names.append(f"{name}~{w}")
        return s

    # same assay, other cells: mean and principal directions (cell weights from the 1 kb matrix)
    Ps = P[src][:, pfit]
    Pc = Ps - Ps.mean(0)
    ev, U = np.linalg.eigh(Pc @ Pc.T)
    U = U[:, ::-1][:, :min(5, len(src) - 1)]
    mean = np.zeros(v.size, np.float32)
    Z = np.zeros((U.shape[1], v.size), np.float32)
    # nearest cells: oracle (by the target assay) and transfer (by the cell's other assays)
    orc = [float(np.corrcoef(P[ti][pfit], P[j][pfit])[0, 1]) for j in src]
    trn = []
    for j in src:
        cs = T[j]["cell"]
        sims = []
        for k in sa:
            m = [q for q in train if T[q]["cell"] == cs and T[q]["assay"] == T[k]["assay"]]
            if m:
                sims.append(float(np.corrcoef(P[k][pfit], P[m[0]][pfit])[0, 1]))
        trn.append(np.mean(sims) if sims else -1.0)
    ko = set(np.argsort(orc)[::-1][:5].tolist())
    kt = set(np.argsort(trn)[::-1][:5].tolist())
    rec["knn_overlap"] = len(ko & kt)
    rec["n_cells_with_sim"] = int(sum(s > -1 for s in trn))
    mo = np.zeros(v.size, np.float32)
    mt = np.zeros(v.size, np.float32)
    for n_, j in enumerate(src):
        x = t_of(T[j])
        mean += x / len(src)
        for k in range(U.shape[1]):
            Z[k] += U[n_, k] * x
        if n_ in ko:
            mo += x / len(ko)
        if n_ in kt:
            mt += x / len(kt)
    mean41 = add(mean, "mean", True)
    for k in range(U.shape[1]):
        add(Z[k], f"pc{k}", True)
    del Z
    add(mo, "knn_oracle", False)
    add(mt, "knn_transfer", False)
    cm = tgt["control_measurement_id"]
    sa_rows = [T[j] for j in sa] + ([ctl[cm]] if cm in ctl else [])
    S, names_a, cnt = G["S"], G["assays"], G["cnt"]
    for r in sa_rows:
        x = t_of(r)
        s41 = add(x, "sa:" + r["assay"], True)
        # product of the cross-cell mean and the same-cell assay (both at 1 kb): a gate
        add(mean41 * s41, "gx:" + r["assay"], False)
        if r["assay"] in names_a and cnt[r["assay"]] > 1:
            ai = names_a.index(r["assay"])
            add((np.asarray(S[ai]) - x) / (cnt[r["assay"]] - 1), "sam:" + r["assay"], False)
    nf = len(feats)
    A = np.vstack([f[0] for f in feats] + [y[fi], np.ones(fi.size, np.float32)])
    Gf = (A @ A.T).astype(np.float64)
    A = np.vstack([f[1] for f in feats] + [y[te], np.ones(te.size, np.float32)])
    Gt = (A @ A.T).astype(np.float64)
    t = nf

    def ladder(sel):
        ix = [i for i, n in enumerate(names) if sel(n)]
        if not ix:
            return None
        F = np.zeros((len(ix) + 1, nf + 2))
        for q, i in enumerate(ix):
            F[q, i] = 1
        F[-1, -1] = 1
        cf = fit(Gf, F, t)
        w = cf[:-1].copy()
        w[t] = 0
        return lin_eval(Gt, w, cf[-1], t), cf

    raw = lambda n: "~" not in n
    isxc = lambda n: n.split("~")[0] == "mean" or n.startswith("pc")
    sets = {"mean": lambda n: n == "mean",
            "knn_oracle": lambda n: n == "knn_oracle",
            "knn_transfer": lambda n: n == "knn_transfer",
            "xc": lambda n: raw(n) and isxc(n),
            "sa": lambda n: raw(n) and n.startswith("sa:"),
            "sa_dnase_only": lambda n: n in ("sa:DNase-seq", "sa:ATAC-seq"),
            "xc+sa": lambda n: raw(n) and (isxc(n) or n.startswith("sa:")),
            "xc+sa+sam": lambda n: raw(n) and (isxc(n) or n[:3] in ("sa:", "sam")),
            "xc_smooth": lambda n: isxc(n),
            "sa_smooth": lambda n: n.startswith("sa:"),
            "all": lambda n: not n.startswith("knn") and not n.startswith("gx:"),
            "all+gate": lambda n: not n.startswith("knn")}
    yt = y[te]
    q99 = np.quantile(yt, 0.99)
    for k, sel in sets.items():
        r = ladder(sel)
        if r is None:
            continue
        (cr, ms), cf = r
        rec[f"corr_{k}"], rec[f"mse_{k}"] = cr, ms
        if k in ("mean", "xc+sa", "all", "all+gate"):
            pred = cf[:nf].astype(np.float32) @ A[:nf] + np.float32(cf[-1])
            se = (pred - yt) ** 2
            top = yt >= q99
            rec[f"mse_top1_{k}"] = float(se[top].mean())
            rec[f"mse_rest_{k}"] = float(se[~top].mean())
            rec[f"bias_top1_{k}"] = float((pred - yt)[top].mean())
    rec["var_y"] = float(yt.var())
    rec["n_feat"] = nf
    return rec


def main():
    T, ctl = tracks()
    v = C.valid()
    means = C.meta()["mean_valid"]["base"]
    B = C.mat("base")
    fitm, testm = C.fit_test_masks()
    nfit = C.segs()[0][2] // 40
    assays = sorted({r["assay"] for r in T})
    cnt = {a: sum(1 for r in T if r["assay"] == a and r["in_eic"] == "train") for a in assays}
    S = np.lib.format.open_memmap(C.CACHE / "assay_sum.npy", mode="w+", dtype=np.float32,
                                  shape=(len(assays), v.size))
    P = []
    ok = None
    for r in T:
        c = np.asarray(B[int(r["row"])])
        if r["in_eic"] == "train":
            S[assays.index(r["assay"])] += C.tr(c, means[int(r["row"])])
        s, ok = C.pool(c, v, 40)
        P.append(np.arcsinh(s / s[ok].mean()).astype(np.float32))
    S.flush()
    P = np.vstack(P)
    pfit = ok & (np.arange(ok.size) < nfit)
    G.update(T=T, ctl=ctl, P=P, pfit=pfit, valid=v, means=means, assays=assays, cnt=cnt,
             S=np.load(C.CACHE / "assay_sum.npy", mmap_mode="r"),
             fi=np.flatnonzero(fitm)[::4], te=np.flatnonzero(testm)[::2])
    tr_i = [i for i, r in enumerate(T) if r["in_eic"] == "train"]
    todo = [i for i, r in enumerate(T) if r["in_eic"] == "val"] + tr_i[::3]
    print(len(T), "tracks", len(todo), "targets", flush=True)
    with Pool(max(C.NCPU // 3, 1)) as p:      # fork: G is shared read-only
        res = []
        for n, r in enumerate(p.imap_unordered(one, todo)):
            res.append(r)
            if n % 10 == 0:
                print(n, r["track"], r.get("corr_mean"), r.get("corr_all"), flush=True)
                C.dump("deep.json", {"rows": res})
    C.dump("deep.json", {"rows": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
