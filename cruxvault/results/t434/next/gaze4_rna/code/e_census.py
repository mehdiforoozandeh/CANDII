"""gaze4 census: what is boring in the expression matrix and the match (discovery chromosomes only).   python e_census.py"""
import json
import numpy as np
import g4
from g4 import g3

E, R = [], []
for c in g4.DISC:
    gi, e, CELLS, EM = g4.expr_for(c); r, fc = g4.expr_reps(c, gi); E.append(e); R.append(r)
E = np.concatenate(E); R = np.concatenate(R); fc = np.array(fc)
IDX = g4.IDX
out = {"n_pc_genes_disc": int(len(E)), "n_cells_with_rna": len(CELLS), "n_cells_eic": len({r["cell"] for r in IDX}),
       "quality": {q: sum(1 for m in EM.values() if m["quality"] == q) for q in ("same donor", "same term only")},
       "assay_title": {q: sum(1 for m in EM.values() if m["assay_title"] == q) for q in ("total RNA-seq", "polyA plus RNA-seq")},
       "rna_lab": {}, "treated": [c for c, m in EM.items() if m["treated_or_modified"]],
       "n_replicated_cells": sum(1 for m in EM.values() if m["n_files"] > 1)}
for m in EM.values():
    out["rna_lab"][m["lab"]] = out["rna_lab"].get(m["lab"], 0) + 1
nc = [r for r in IDX if r["assay_class"] != "control"]
out["tracks_in_rna_cells"] = {"all": sum(1 for r in nc if r["cell"] in CELLS), "train": sum(1 for r in nc if r["cell"] in CELLS and r["in_eic"] == "train"),
                              "val": sum(1 for r in nc if r["cell"] in CELLS and r["in_eic"] == "val"), "total_tracks": len(nc),
                              "val_total": sum(1 for r in nc if r["in_eic"] == "val"),
                              "val_cells_with_rna": len({r["cell"] for r in nc if r["cell"] in CELLS and r["in_eic"] == "val"}),
                              "assays_in_rna_cells": len({r["assay"] for r in nc if r["cell"] in CELLS})}
dE = E - (E.sum(1, keepdims=True) - E) / (E.shape[1] - 1)
nv = []
for c in CELLS:
    j = np.flatnonzero(fc == c)
    if len(j) > 1:
        nv.append(float(np.var(R[:, j[0]] - R[:, j[1]]) / 2 / len(j) * 2 / 2))   # variance of the mean of the files (2 files: var(diff)/4)
        if len(j) == 2:
            nv[-1] = float(np.var(R[:, j[0]] - R[:, j[1]]) / 4)
out["expr"] = {"var_total_median_cell": float(np.median(E.var(0))), "var_specific_median_cell": float(np.median(dE.var(0))),
               "r2_other_cells_mean_median": float(np.median([g4.r2(E[:, k], E[:, k] - dE[:, k]) for k in range(len(CELLS))])),
               "replicate_noise_var_median": float(np.median(nv)), "n_cells_with_replicates": len(nv),
               "reliability_of_specific_part_median": float(1 - np.median(nv) / np.median(dE.var(0))),
               "frac_genes_tpm_gt1_median": float(np.median((E > 1).mean(0)))}
# confound: does expression similarity follow the RNA-seq lab or subtype?
Ec = E[E.max(1) > 1]; Ec = Ec - Ec.mean(1, keepdims=True); Z = Ec / np.sqrt((Ec ** 2).sum(0, keepdims=True)); S = Z.T @ Z
iu = np.triu_indices(len(CELLS), 1); rng = np.random.default_rng(0)
for nm, key in (("rna_lab", "lab"), ("rna_subtype", "assay_title"), ("match_quality", "quality")):
    lab = np.array([EM[c][key] for c in CELLS]); same = (lab[:, None] == lab[None])[iu]
    obs = float(S[iu][same].mean() - S[iu][~same].mean()); null = []
    for _ in range(2000):
        pm = rng.permutation(len(CELLS)); sm = (lab[pm][:, None] == lab[pm][None])[iu]; null.append(S[iu][sm].mean() - S[iu][~sm].mean())
    out["similarity_same_minus_diff_" + nm] = {"obs": obs, "p_perm": float((np.sum(np.array(null) >= obs) + 1) / 2001), "n_same_pairs": int(same.sum())}
# gene table census
gt = {}
for c in g4.DISC:
    g = g4.genes(c); pc = g[g.gtype == "protein_coding"]
    gt[c] = {"n_genes": int(len(g)), "n_pc": int(len(pc)), "median_len": float(pc.len.median()), "frac_cgi": float(pc.cgi.mean()), "frac_bidir": float(pc.bidir.mean()),
             "frac_multi_tss": float((pc.n_tss > 1).mean()), "frac_tss_not_5prime": float((pc.tss != pc.tss_5prime).mean())}
out["genes"] = gt
g4.dump("census.json", out)
print(json.dumps(out, indent=1)[:3000])
