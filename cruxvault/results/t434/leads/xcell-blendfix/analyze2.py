"""Blend-fix lead, stage 2: forms without the defective library, at the recorded and the capped depth;
the left-out training libraries, the validation experiments, and the projected validation board.
Run from the repo root:  python cruxvault/results/t434/leads/xcell-blendfix/analyze2.py"""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, "cruxvault/results/t434/leads/xcell-blendfix")
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import analyze as A  # noqa: E402
import board_analysis as BA  # noqa: E402

H = A.H
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 500)
F6 = ["model", "ridge", "blend_0.25", "qmap_blend_0.25", "meanfix_blend_0.25", "coreridge_blend_0.25"]
F5 = [f for f in F6 if f != "ridge"]
# training libraries whose stored ridge may have read the defective library (fit rows name its cell type, or the
# assay is H3K4me3) and that were not refitted
AFF = set("C03M20 C10M18 C12M03 C13M18 C18M03 C24M32 C29M17 C34M25 C46M03 C07M22 C13M22 C34M22 C46M22 C47M22".split())

T1 = A.load("train_pilot"); T1["depth"] = "recorded"
T2 = A.load("train_pilotnd")
V = A.load("val_pilotnd")
# the paired-end H3K4me1 training library: its recorded-depth rows keep the stored ridge (stage 1)
fit = {"recorded": T1[T1.form.isin(F6)], "capped": T2}
out = []

def show(P, tracks, ref, label, forms):
    s = A.summary(P[P.form.isin(forms)], tracks, ref, label)
    out.append(s)
    c = ["set", "form", "n", "r", "d_r", "se_r", "height", "slope", "nmse", "d_nmse", "se_nmse", "nmse_rho1", "d_nmse_rho1", "se_nmse_rho1", "rank", "d_rank", "se_rank", "n_r_better", "n_nmse_better"]
    print(s[c].round(3).to_string(index=False))

# ---- 1. training libraries
PT = {}
for dep in ("recorded", "capped"):
    S = fit[dep]
    P = A.per_library(S, S, field=F5); P["depth"] = dep; PT[dep] = P
    clean = sorted(set(P[(P.run_type == "single-ended") & (P.form == "blend_0.25")].track) - AFF)
    print(f"\n==== TRAINING libraries, {dep} depth: {len(clean)} single-ended libraries with a ridge that never read the defective library ====")
    for ref in ("model", "blend_0.25"):
        print(f"-- differences to {ref}")
        show(P, clean, ref, f"train {dep} clean single-ended", F5)
    print("-- paired-end left-out training libraries")
    print(P[P.track.isin(["C48M02", "C31M20"]) & P.form.isin(F5)][["track", "assay", "form", "r", "height", "slope", "rho", "nmse", "nmse_rho1", "rank"]].round(3).to_string(index=False))
pd.concat(PT.values()).round(5).to_csv(H + "tables/train_stage2_per_library.tsv", sep="\t", index=False)

# ---- 2. validation experiments (factor of each form from the training libraries at the same depth)
PV = {}
for dep in ("recorded", "capped"):
    S = V[V.depth == dep]
    S = S if dep == "recorded" else S[S.form != "ridge"]
    P = A.per_library(S, fit[dep], field=F6 if dep == "recorded" else F5); P["depth"] = dep; PV[dep] = P
    al = sorted(P.track.unique()); se = sorted(P[P.run_type == "single-ended"].track.unique())
    print(f"\n==== VALIDATION, {dep} depth, pilot chromosomes, three-seed model ====")
    print("factors:", P.groupby(["form", "group"]).rho.mean().round(3).unstack().to_string())
    for ref in ("blend_0.25", "model"):
        print(f"-- differences to {ref}")
        show(P, se, ref, f"val {dep} single-ended", F6)
        for g in sorted(P.group.unique()):
            show(P, sorted(set(se) & set(P[P.group == g].track)), ref, f"val {dep} single-ended: {g}", F6)
    print("-- the paired-end (H3K9ac) and the mixed (H3K4me2) experiment")
    print(P[P.run_type != "single-ended"][["track", "assay", "run_type", "form", "r", "spearman", "height", "slope", "rho", "nmse", "nmse_rho1", "rank", "rank_rho1"]].round(3).to_string(index=False))
PVA = pd.concat(PV.values()); PVA.round(5).to_csv(H + "tables/val_stage2_per_library.tsv", sep="\t", index=False)
pd.concat(out).round(4).to_csv(H + "tables/stage2_summary.tsv", sep="\t", index=False)

# ---- 3. projected genome-wide validation board (rule of ../../xcell_attn/analyze.py)
GW = {"model": "miniCANDI:w1.0_model_only", "blend_0.25": "miniCANDI:w0.25", "ridge": "miniCANDI:w0.0"}
try:
    g0 = pd.read_csv("cruxvault/results/t434/xcell_attn/gw_w0.tsv", sep="\t"); g0 = g0[g0.chrom_set.str.startswith("boot")]
    for e, d in g0.groupby("experiment"):
        d = d.set_index("chrom_set")
        for m in A.M8:
            BA.arr[(e, GW["ridge"], m)] = np.array([float(d.loc[f"boot{i}", m]) for i in range(10)])
except FileNotFoundError:
    pass

def val_at(P, t, f, m, shrink):
    r = P[(P.track == t) & (P.form == f)]
    if not len(r):
        return None
    r = r.iloc[0]
    return r[m] if m in BA.HIB else (r[m] if shrink else r[m + "_rho1"])

def field_score(key):
    Fd = BA.field(key)
    return Fd[Fd.entry == key].set_index("experiment").squashed

def project(dep, form, shrink, anchor=("recorded", "blend_0.25"), fallback=None):
    key = f"proj:{dep}:{form}:{shrink}"
    Pa, Pf = PV[anchor[0]], PV[dep]
    tr = set(Pf.track)
    for e in BA.exps:
        for m in A.M8:
            base = BA.arr[(e, GW[anchor[1]], m)]
            x = val_at(Pf, e, form, m, shrink) if e in tr else None
            if x is None and fallback and e in tr:
                x = val_at(Pf, e, fallback, m, shrink)
            if x is None:
                BA.arr[(e, key, m)] = base; continue
            y = val_at(Pa, e, anchor[1], m, shrink)
            BA.arr[(e, key, m)] = base + (x - y) if m in BA.HIB else base * (x / y)
    return field_score(key)

true = {k: field_score(v) for k, v in GW.items()}
print("\n==== BOARD (45 experiments, lower is better). True boards:", {k: round(v.mean(), 4) for k, v in true.items()})
grp = pd.Series({e: BA.group(e) for e in BA.exps})
rt = PV["recorded"].drop_duplicates("track").set_index("track").run_type
rows = []
for shrink in (True, False):
    for dep in ("recorded", "capped"):
        for f in F6:
            if f == "ridge" and dep == "capped":
                continue
            sc = project(dep, f, shrink, fallback="blend_0.25" if f.startswith("coreridge") else None)
            r = dict(shrinkage="training-fitted factor" if shrink else "none", depth=dep, form=f, board=sc.mean())
            for g in sorted(grp.unique()):
                r[g] = sc[grp.index[grp == g]].mean()
            r["single-ended (41)"] = sc[[e for e in sc.index if rt.get(e) == "single-ended"]].mean()
            r["paired-end H3K9ac"] = sc["C25M26"]; r["mixed H3K4me2"] = sc["C25M21"]
            if f in true:
                r["true_board_recorded_depth"] = true[f].mean()
            rows.append(r)
BT = pd.DataFrame(rows)
print(BT.round(4).to_string(index=False))
BT.round(5).to_csv(H + "tables/board_projected.tsv", sep="\t", index=False)
# coreridge on its 35 experiments only against the blend on the same 35
have = sorted(set(PVA[PVA.form == "coreridge_blend_0.25"].track))
for dep in ("recorded", "capped"):
    a = project(dep, "coreridge_blend_0.25", True, fallback="blend_0.25"); b = project(dep, "blend_0.25", True)
    d = (a - b)[have]
    print(f"core-space ridge blend minus blend, {dep}, board value over its {len(have)} experiments: {d.mean():+.4f} (SE {d.std(ddof=1) / np.sqrt(len(d)):.4f}); better {int((d < 0).sum())}, worse {int((d > 0).sum())}")
for dep in ("recorded", "capped"):
    for f in ("qmap_blend_0.25", "meanfix_blend_0.25", "model"):
        d = project(dep, f, True) - project(dep, "blend_0.25", True)
        d = d[[e for e in d.index if e in set(PVA.track)]]
        print(f"{f} minus blend_0.25, {dep}: {d.mean():+.4f} (SE {d.std(ddof=1) / np.sqrt(len(d)):.4f}); better {int((d < 0).sum())}, worse {int((d > 0).sum())}")

# blend only for broad active and repressive marks; the model alone elsewhere
for dep in ("recorded", "capped"):
    a, b = project(dep, "blend_0.25", True), project(dep, "model", True)
    use = grp.isin(["broad active", "repressive"])
    d2 = a.where(use.reindex(a.index), b)
    print(f"blend only for broad active and repressive marks, {dep}: board {d2.mean():.4f} (blend {a.mean():.4f}, model {b.mean():.4f}); groups n: {grp.value_counts().to_dict()}")
# second route: the scorer's correlation against the plain moments
for nm, S_ in (("train", T2), ("val", V)):
    S1 = S_[S_.rho == 1.0]
    r2 = S1.cov_xy / np.sqrt(S1.var_x * S1.var_y)
    print(f"check {nm}: largest |scorer correlation - correlation from moments| = {np.abs(r2 - S1.gwcorr).max():.2e} over {len(S1)} rows")
import json, glob
for t in ("C25M26",):
    j = json.load(open(H + f"scores/val_pilotnd/{t}.diag.json"))
    print(t, j["ridge_source"], "model", {k: round(v, 3) for k, v in j["core_model"].items()}, "ridge", {k: round(v, 3) for k, v in j["core_ridge"].items() if isinstance(v, float)}, "coreridge", {k: round(v, 3) for k, v in j["core_coreridge"].items() if isinstance(v, float)})
    print(j["core_ridge"]["bands_of_model_core"]); print(j["rendered"])
mm = []
for f in glob.glob(H + "scores/val_pilotnd/*.diag.json") + glob.glob(H + "scores/train_pilotnd/*.diag.json"):
    j = json.load(open(f))
    if "core_ridge" in j:
        mm.append((j["set"], j["track"], j["core_model"]["mean"], j["core_ridge"]["mean"], j.get("core_coreridge", {}).get("mean", np.nan), j["processing"]["run_type"]))
M = pd.DataFrame(mm, columns=["set", "track", "model_mean", "ridge_mean", "coreridge_mean", "run"])
M["ratio"] = M.ridge_mean / M.model_mean; M["cratio"] = M.coreridge_mean / M.model_mean
print(M.groupby(["set", "run"])[["model_mean", "ridge_mean", "coreridge_mean", "ratio", "cratio"]].agg(["median", "min", "max", "count"]).round(3).to_string())
M.round(4).to_csv(H + "tables/core_means.tsv", sep="\t", index=False)
