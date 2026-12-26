"""t434 level line: the enrichment level of every EIC experiment and three copies of the tables. Exploration only.

    python tools/t434/level_prep.py --tables <pt_tr>/tables/eic --out /project/compbio-lab/mfa76/explore/level

Level of an experiment = the slope, over the protein-coding promoters of chr1 (the training chromosome; TSS +-1 kb),
of the track's signal arcsinh(count / track mean) on the cross-cell average of its assay over the training experiments
(the experiment itself left out). lg = log(max(slope, 0.05)); z = (lg - mean) / sd over the training experiments, clipped to +-3.
Inputs: the gene summaries of the fourth data gaze (/project/compbio-lab/mfa76/gaze4_rna/cache/chr1, read only).

Fair prediction for a validation experiment (no read of the experiment): the mean lg of the cell type's training experiments.
A fitted rule with the assay's leave-one-out mean as a second term was tried and dropped: a leave-one-out group mean is
anti-correlated with the left-out value by construction, so the fitted weight was an artifact (-0.73) and the rule was worse
on the validation experiments (r 0.41 against 0.57). Controls and blind experiments have no level (empty cell = unknown).

Writes level.tsv, level_prep.json and pt_{oracle,fair,unknown}/tables/eic: a side file level_z.tsv (measurement_id, level_z)
(training rows: the true z in all three; validation rows: true z | predicted z | empty), every other file copied.
"""
import argparse, csv, json, os, shutil, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/project/compbio-lab/mfa76/gaze4_rna/code")
import g4  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--tables", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); T, O = Path(a.tables), Path(a.out)
IDX = g4.IDX; CH = "chr1"
g = g4.genes(CH); pc = np.flatnonzero(g.gtype.values == "protein_coding")
XB = np.nanmean(np.asarray(g4.gs("base", CH))[:, pc][..., g4.PROM], -1)                      # [tracks, genes]
XS = {x: np.nanmean(np.asarray(g4.gs("xsum", CH)[k][pc])[..., g4.PROM], -1) for k, x in enumerate(g4.META["assays"])}


def lg_of(j):
    r = IDX[j]; n = g4.NTRAIN.get(r["assay"], 0) - (r["in_eic"] == "train")
    if r["assay_class"] == "control" or n < 2:
        return np.nan
    xm = (XS[r["assay"]] - (XB[j] if r["in_eic"] == "train" else 0)) / n
    ok = np.isfinite(xm) & np.isfinite(XB[j])
    return float(np.log(max(np.polyfit(xm[ok], XB[j][ok], 1)[0], 0.05))) if ok.sum() > 50 else np.nan


LG = np.array([lg_of(j) for j in range(len(IDX))])
tr = np.array([r["in_eic"] == "train" for r in IDX]) & np.isfinite(LG)
va = np.array([r["in_eic"] == "val" for r in IDX]) & np.isfinite(LG)
mu, sd = float(LG[tr].mean()), float(LG[tr].std())


def feats(j):
    """(mean lg of the cell type's other training experiments, mean lg of the assay's other training experiments, n mates)"""
    r = IDX[j]
    m = [k for k in np.flatnonzero(tr) if k != j and IDX[k]["cell"] == r["cell"]]
    s = [k for k in np.flatnonzero(tr) if k != j and IDX[k]["assay"] == r["assay"]]
    return (LG[m].mean() if m else mu), (LG[s].mean() if s else mu), len(m)


F = {j: feats(j) for j in np.flatnonzero(tr | va)}
pred = {j: float(F[j][0]) for j in F}                 # the mean of the cell type's other training experiments
fit = [j for j in np.flatnonzero(tr) if F[j][2] > 0]
loco = np.array([(LG[j], pred[j]) for j in fit]); vj = np.flatnonzero(va)
vt, vp = LG[vj], np.array([pred[j] for j in vj])
z = lambda x: float(np.clip((x - mu) / sd, -3, 3))
info = {"n_tracks": len(IDX), "n_train_with_level": int(tr.sum()), "n_val_with_level": int(va.sum()), "mean_lg_train": mu, "sd_lg_train": sd,
        "train_each_from_its_cell_mates": {"n": len(fit), "pearson": float(np.corrcoef(loco[:, 0], loco[:, 1])[0, 1]), "mae_lg": float(np.abs(loco[:, 0] - loco[:, 1]).mean()),
                                           "mae_lg_of_the_mean": float(np.abs(loco[:, 0] - mu).mean())},
        "val_analysis_only": {"pearson_mates_mean": float(np.corrcoef(vt, vp)[0, 1]), "mae_lg_mates_mean": float(np.abs(vt - vp).mean()),
                              "mae_lg_of_the_mean": float(np.abs(vt - mu).mean()), "mae_z_mates_mean": float(np.abs(vt - vp).mean() / sd),
                              "sd_z_true": float(vt.std() / sd), "sd_z_mates_mean": float(vp.std() / sd), "mean_z_true": float((vt.mean() - mu) / sd),
                              "mean_z_mates_mean": float((vp.mean() - mu) / sd), "n_val_without_mates": int(sum(F[j][2] == 0 for j in vj))}}
O.mkdir(parents=True, exist_ok=True)
lev = {}
with open(O / "level.tsv", "w") as f:
    f.write("experiment\tcell\tassay\tin_eic\tlab\tlg\tz_true\tz_fair\tn_mates\n")
    for j, r in enumerate(IDX):
        if np.isfinite(LG[j]):
            zf = z(pred[j]) if j in pred else float("nan")
            lev[r["experiment"]] = (r["in_eic"], z(LG[j]), zf)
            f.write(f"{r['experiment']}\t{r['cell']}\t{r['assay']}\t{r['in_eic']}\t{r['lab']}\t{LG[j]:.4f}\t{z(LG[j]):.4f}\t{zf:.4f}\t{F[j][2] if j in F else ''}\n")
with open(T / "measurements.tsv", newline="") as f:
    rd = csv.DictReader(f, delimiter="\t"); rows = list(rd); cols = rd.fieldnames + ["level_z"]
cnt = {}
for kind in ("oracle", "fair", "unknown"):
    D = O / f"pt_{kind}" / "tables" / "eic"; D.mkdir(parents=True, exist_ok=True)
    for p in T.iterdir():
        if p.is_file():
            shutil.copy2(p, D / p.name)
    if not (O / f"pt_{kind}" / "genome").exists():
        os.symlink(os.path.realpath(T.parent.parent / "genome"), O / f"pt_{kind}" / "genome")
    n = {"train_known": 0, "val_known": 0, "empty": 0}
    out = []
    for r in rows:
        r = dict(r); e = lev.get(r["experiment"]); v = ""
        if e and e[0] == "train" and r["in_eic"] == "train":
            v = f"{e[1]:.4f}"; n["train_known"] += 1
        elif e and e[0] == "val" and r["in_eic"] == "val" and kind != "unknown":
            v = f"{e[1] if kind == 'oracle' else e[2]:.4f}"; n["val_known"] += 1
        else:
            n["empty"] += 1
        r["level_z"] = v; out.append(r)
    with open(D / "level_z.tsv", "w", newline="") as f:       # a side file: the pinned columns of measurements.tsv stay as they are
        f.write("measurement_id\tlevel_z\n")
        for r in out:
            f.write(f"{r['measurement_id']}\t{r['level_z']}\n")
    cnt[kind] = n
info["rows"] = cnt; info["in_eic_values"] = sorted({r["in_eic"] for r in rows})
(O / "level_prep.json").write_text(json.dumps(info, indent=1)); print(json.dumps(info, indent=1))
