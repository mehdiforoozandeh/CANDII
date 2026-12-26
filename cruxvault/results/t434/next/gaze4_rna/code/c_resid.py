"""gaze4 lens C (questions 2, 3, 5): the model's error at genes against expression, gene structure and strand.

    python c_resid.py                 chr8 + chr21      |     python c_resid.py chr12,chr17   (attack step only)
Two sources. 'ps': the 45 validation targets on predicted tiles, with the pilot model (p), the linear baseline (l) and the
cross-cell average (x). 'ls': every track with a linear baseline (validation + every third training track), all valid bins (l, x only).
Residual = prediction - truth, region means in transform units. dE = expression of the cell - mean of the other cells.
dP = the same for the expression proxy computed from the cell's training-role tracks (needs no RNA).
C1  correlation over genes of the signed residual with dE and with dP, per region.
C2  excess squared error (25 bp error - noise floor) in the top 20% most cell-specific genes against the rest, matched on predicted level.
C3  strand: oriented asymmetry around the TSS (mean of +0..2 kb minus mean of -2..0 kb) in the truth and the share each predictor reproduces.
C4  gene body: 3' minus 5' gradient (deciles 7-10 minus 2-4) in expressed genes, truth against predictors.
C5  evaluation: relative error difference pilot against linear baseline on all predicted bins, and on expressed / cell-specific genes.
C6  gene-structure classes (bidirectional, CpG island, long, dense, multi-TSS): excess error ratio at matched level.
Protein-coding genes; a region is used when at least 80% of its bins are covered. The unit of every summary is the cell type.
"""
import json, sys
import numpy as np
import g4
from g4 import g3

TEST = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("chr8", "chr21")
TAG = "_conf" if len(sys.argv) > 1 else ""
IDX = g4.IDX
GI, E, P, GT, PP, PN = [], [], [], [], [], []
for c in TEST:
    gi, e, CELLS, EM = g4.expr_for(c); pz = np.load(g4.CACHE4 / f"proxy_{c}.npz")
    GI.append(gi); E.append(e); P.append(pz["inp"].T); GT.append(g4.genes(c).iloc[gi]); PP.append(pz["inp_promonly"].T); PN.append(pz["inp_noprom"].T)
E = np.concatenate(E); P = np.concatenate(P); PP = np.concatenate(PP); PN = np.concatenate(PN)
dPP = PP - (PP.sum(1, keepdims=True) - PP) / (PP.shape[1] - 1); dPN = PN - (PN.sum(1, keepdims=True) - PN) / (PN.shape[1] - 1)


def partial(res, x, level, nb=10):
    """correlation of res with x after removing the mean of res and of x within deciles of the predicted level"""
    ok = np.isfinite(res) & np.isfinite(level) & np.isfinite(x)
    if ok.sum() < 50:
        return np.nan
    q = np.quantile(level[ok], np.linspace(0, 1, nb + 1)); b = np.clip(np.searchsorted(q, level, side="right") - 1, 0, nb - 1)
    r = res.copy(); xx = x.astype(float).copy()
    for k in range(nb):
        m = ok & (b == k)
        if m.sum():
            r[m] -= r[m].mean(); xx[m] -= xx[m].mean()
    return g4.pear(np.where(ok, r, np.nan), xx)
import pandas as pd
GT = pd.concat(GT).reset_index(drop=True)
dE = E - (E.sum(1, keepdims=True) - E) / (E.shape[1] - 1)
dP = P - (P.sum(1, keepdims=True) - P) / (P.shape[1] - 1)


def cat(prefix, name, sel):
    return np.concatenate([np.asarray(np.load(g4.CACHE4 / c / f"{prefix}_{name}.npy", mmap_mode="r")[sel])[:, gi] for c, gi in zip(TEST, GI)], 1)


def matched_ratio(val, level, grp, nb=8):
    """mean over level bins of mean(val | grp) / mean(val | not grp)"""
    ok = np.isfinite(val) & np.isfinite(level)
    if ok.sum() < 80 or grp[ok].sum() < 10:
        return np.nan
    q = np.quantile(level[ok], np.linspace(0, 1, nb + 1)); b = np.clip(np.searchsorted(q, level, side="right") - 1, 0, nb - 1)
    num, den = [], []
    for k in range(nb):
        m1 = ok & (b == k) & grp; m0 = ok & (b == k) & ~grp
        if m1.sum() >= 3 and m0.sum() >= 3:
            num.append(val[m1].mean()); den.append(val[m0].mean())
    return float(np.sum(num) / np.sum(den)) if den and np.sum(den) > 0 else np.nan


def analyse(src):
    if src == "ps":
        T = json.loads((g4.CACHE4 / "ps_targets.json").read_text()); rows = [t["row"] for t in T]; sel = list(range(len(T)))
        A = {n: cat("ps", n, sel) for n in ("y", "pilot", "lad", "xmean", "e2p", "e2l", "e2x", "nz", "cov")}
        preds = {"p": ("pilot", "e2p"), "l": ("lad", "e2l"), "x": ("xmean", "e2x")}
    else:
        rows = json.loads((g4.CACHE4 / "ls_rows.json").read_text()); sel = list(range(len(rows)))
        A = {n: cat("ls", n, sel) for n in ("lad", "xmean", "e2l", "e2x", "nz")}
        A["y"] = np.concatenate([np.asarray(g4.gs("base", c))[rows][:, gi] for c, gi in zip(TEST, GI)], 1)
        A["cov"] = np.concatenate([np.broadcast_to(np.asarray(g4.gs("nvalid", c))[gi], (len(rows), len(gi), 96)) for c, gi in zip(TEST, GI)], 1)
        preds = {"l": ("lad", "e2l"), "x": ("xmean", "e2x")}
    out = []
    for k, i in enumerate(rows):
        r = IDX[i]
        if r["cell"] not in CELLS:
            continue
        ce = CELLS.index(r["cell"]); o = {"row": i, "cell": r["cell"], "assay": r["assay"], "class": r["assay_class"], "role": r["in_eic"], "lab": r["lab"]}
        R = {n: g4.regions(A[n][k]) for n in A}                      # genes x 9
        okr = R["cov"] >= 0.8
        de, dp, ee = dE[:, ce], dP[:, ce], E[:, ce]
        spec = np.abs(de) >= np.quantile(np.abs(de), 0.8); specp = np.abs(dp) >= np.quantile(np.abs(dp), 0.8)
        expd = ee > np.median(ee)
        for ri, rn in ((0, "prom"), (1, "body"), (2, "tes")):
            ok = okr[:, ri]; d = {"n_genes": int(ok.sum())}
            for pn, (mn, en) in preds.items():
                res = (R[mn][:, ri] - R["y"][:, ri]); res = np.where(ok, res, np.nan)
                d[f"r_res{pn}_dE"] = g4.pear(res, de); d[f"r_res{pn}_dP"] = g4.pear(res, dp); d[f"r_res{pn}_E"] = g4.pear(res, ee)
                d[f"r_res{pn}_dPprom"] = g4.pear(res, dPP[:, ce]); d[f"r_res{pn}_dPnoprom"] = g4.pear(res, dPN[:, ce])
                d[f"pr_res{pn}_dE"] = partial(res, de, R[mn][:, ri]); d[f"pr_res{pn}_dP"] = partial(res, dp, R[mn][:, ri])
                d[f"pr_res{pn}_dPnoprom"] = partial(res, dPN[:, ce], R[mn][:, ri]); d[f"pr_res{pn}_dPprom"] = partial(res, dPP[:, ce], R[mn][:, ri])
                d[f"slope_{pn}"] = float(np.polyfit(R[mn][ok, ri] - R["xmean"][ok, ri], R["y"][ok, ri] - R["xmean"][ok, ri], 1)[0]) if pn != "x" and ok.sum() > 50 else np.nan
                ex = np.where(ok, R[en][:, ri] - R["nz"][:, ri], np.nan); lvl = R[mn][:, ri]
                d[f"excess_ratio_spec_{pn}"] = matched_ratio(ex, lvl, spec); d[f"excess_ratio_specP_{pn}"] = matched_ratio(ex, lvl, specp)
                d[f"excess_ratio_expr_{pn}"] = matched_ratio(ex, lvl, expd)
                d[f"excess_share_spec_{pn}"] = float(np.nansum(ex[spec]) / np.nansum(ex)) if np.nansum(ex) > 0 else np.nan
                d[f"mse_all_{pn}"] = float(np.nanmean(np.where(ok, R[en][:, ri], np.nan))); d[f"mse_spec_{pn}"] = float(np.nanmean(np.where(ok & spec, R[en][:, ri], np.nan)))
                d[f"mse_specP_{pn}"] = float(np.nanmean(np.where(ok & specp, R[en][:, ri], np.nan))); d[f"mse_expr_{pn}"] = float(np.nanmean(np.where(ok & expd, R[en][:, ri], np.nan)))
                if rn == "prom":
                    for cn, grp in (("bidir", GT.bidir.values == 1), ("cgi", GT.cgi.values == 1), ("long", GT.len.values >= np.quantile(GT.len.values, 0.75)),
                                    ("dense", GT.dens_1mb.values >= np.quantile(GT.dens_1mb.values, 0.75)), ("multitss", GT.n_tss.values > 1)):
                        d[f"excess_ratio_{cn}_{pn}"] = matched_ratio(ex, lvl, grp)
            d["noise_mean"] = float(np.nanmean(np.where(ok, R["nz"][:, ri], np.nan)))
            o[rn] = d
        # C3 strand asymmetry around the TSS; C4 body gradient.  Top third of genes by proxy (no RNA needed) and by expression.
        cov = A["cov"][k]
        for gn, gsel in (("all", np.ones(len(de), bool)), ("topP", P[:, ce] >= np.quantile(P[:, ce], 2 / 3)), ("topE", ee >= np.quantile(ee, 2 / 3)),
                         ("lowP", P[:, ce] < np.quantile(P[:, ce], 1 / 3)), ("topP_unidir", (P[:, ce] >= np.quantile(P[:, ce], 2 / 3)) & (GT.bidir.values == 0))):
            okg = gsel & (cov[:, 12:28].min(1) >= 0.8); okb = gsel & (cov[:, 81:90].min(1) >= 0.8) & (GT.len.values >= 10_000)
            s = {"n_tss": int(okg.sum()), "n_body": int(okb.sum())}
            for nm in ("y",) + tuple(v[0] for v in preds.values()):
                X = A[nm][k]
                s[f"asym_{nm}"] = float(np.nanmean(X[okg][:, 20:28].mean(1) - X[okg][:, 12:20].mean(1))) if okg.sum() >= 10 else np.nan
                s[f"grad_{nm}"] = float(np.nanmean(X[okb][:, 86:90].mean(1) - X[okb][:, 81:84].mean(1))) if okb.sum() >= 10 else np.nan
                if gn in ("topP", "all", "lowP"):
                    s[f"tssprof_{nm}"] = np.nanmean(X[okg][:, :40], 0).tolist() if okg.sum() >= 10 else None
                    s[f"bodyprof_{nm}"] = np.nanmean(X[okb][:, 80:90], 0).tolist() if okb.sum() >= 10 else None
            # per-gene asymmetry: correlation of predicted with true asymmetry, and slope
            ya = (A["y"][k][:, 20:28].mean(1) - A["y"][k][:, 12:20].mean(1))
            for nm in tuple(v[0] for v in preds.values()):
                pa = (A[nm][k][:, 20:28].mean(1) - A[nm][k][:, 12:20].mean(1))
                s[f"r_asym_{nm}"] = g4.pear(np.where(okg, pa, np.nan), ya)
            o["shape_" + gn] = s
        out.append(o)
    return out


def summarize(res, src):
    S = {}
    cls = sorted({r["class"] for r in res})
    groups = {"all": lambda r: True, **{c: (lambda r, c=c: r["class"] == c) for c in cls}, "same donor": lambda r: EM[r["cell"]]["quality"] == "same donor"}
    for a in ("H3K4me3", "H3K27ac", "H3K36me3", "H3K79me2", "H3K27me3", "H3K4me1", "H3K9ac", "H3K9me3", "DNase-seq", "H2AFZ", "H4K20me1"):
        groups["assay:" + a] = (lambda r, a=a: r["assay"] == a)
    for gn, f in groups.items():
        rr = [r for r in res if f(r)]
        if len(rr) < 3:
            continue
        cells = [r["cell"] for r in rr]; s = {"n_tracks": len(rr)}
        for rn in ("prom", "body", "tes"):
            s[rn] = {k: g4.by_cell([r[rn][k] for r in rr], cells) for k in rr[0][rn] if k != "n_genes"}
            if src == "ps":
                for k in ("all", "spec", "specP", "expr"):
                    rel = [(r[rn][f"mse_{k}_p"] - r[rn][f"mse_{k}_l"]) / r[rn][f"mse_{k}_l"] for r in rr]
                    s[rn][f"rel_p_vs_l_{k}"] = g4.by_cell(rel, cells)
                    s[rn][f"n_pilot_better_{k}"] = int(sum(1 for x in rel if x < 0)); 
                rel_a = np.array([(r[rn]["mse_all_p"] - r[rn]["mse_all_l"]) / r[rn]["mse_all_l"] for r in rr])
                for k in ("spec", "specP", "expr"):
                    rel_k = np.array([(r[rn][f"mse_{k}_p"] - r[rn][f"mse_{k}_l"]) / r[rn][f"mse_{k}_l"] for r in rr])
                    ok = np.isfinite(rel_a) & np.isfinite(rel_k)
                    s[rn][f"n_winner_flips_{k}"] = int((np.sign(rel_a[ok]) != np.sign(rel_k[ok])).sum())
                    s[rn][f"spearman_rel_all_vs_{k}"] = float(pd.Series(rel_a[ok]).corr(pd.Series(rel_k[ok]), method="spearman")) if ok.sum() > 3 else None
                    s[rn][f"rel_shift_{k}"] = g4.by_cell(rel_k - rel_a, cells)
        for gsn in ("all", "topP", "topE", "lowP", "topP_unidir"):
            d = {}
            keys = [k for k in rr[0]["shape_" + gsn] if k.startswith(("asym_", "grad_", "r_asym_"))]
            for k in keys:
                d[k] = g4.by_cell([r["shape_" + gsn][k] for r in rr], cells)
            for nm in ("pilot", "lad", "xmean"):
                if f"asym_{nm}" in rr[0]["shape_" + gsn]:
                    d[f"asym_gap_{nm}"] = g4.by_cell([r["shape_" + gsn][f"asym_{nm}"] - r["shape_" + gsn]["asym_y"] for r in rr], cells)
                    d[f"grad_gap_{nm}"] = g4.by_cell([r["shape_" + gsn][f"grad_{nm}"] - r["shape_" + gsn]["grad_y"] for r in rr], cells)
                    d[f"asym_share_{nm}"] = g4.by_cell([r["shape_" + gsn][f"asym_{nm}"] / r["shape_" + gsn]["asym_y"] for r in rr if abs(r["shape_" + gsn]["asym_y"]) > 0.02],
                                                       [r["cell"] for r in rr if abs(r["shape_" + gsn]["asym_y"]) > 0.02])
                    d[f"grad_share_{nm}"] = g4.by_cell([r["shape_" + gsn][f"grad_{nm}"] / r["shape_" + gsn]["grad_y"] for r in rr if abs(r["shape_" + gsn]["grad_y"]) > 0.02],
                                                       [r["cell"] for r in rr if abs(r["shape_" + gsn]["grad_y"]) > 0.02])
            for pk in ("tssprof", "bodyprof"):
                for nm in ("y", "pilot", "lad", "xmean"):
                    v = [r["shape_" + gsn].get(f"{pk}_{nm}") for r in rr]; v = [x for x in v if x is not None]
                    if v:
                        d[f"{pk}_{nm}"] = np.nanmean(np.array(v, float), 0).tolist()
            s["shape_" + gsn] = d
        S[gn] = s
    return S


if __name__ == "__main__":
    out = {}
    for src in ("ps", "ls"):
        if src == "ps" and not (g4.CACHE4 / TEST[0] / "ps_y.npy").exists():
            continue
        if src == "ls" and not (g4.CACHE4 / TEST[0] / "ls_lad.npy").exists():
            continue
        res = analyse(src); out[src] = {"tracks": res, "summary": summarize(res, src)}
        print(src, len(res), "tracks")
    g4.dump(f"c_resid{TAG}.json", out)
    print("DONE")
