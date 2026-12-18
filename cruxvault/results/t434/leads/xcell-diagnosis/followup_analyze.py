"""Cross-cell diagnosis, follow-up: which rendering term makes tracks too tall, and the tag-cap fix.
Run from the repo root after terms/*.json and ladder_fits.tsv were pulled:
    python cruxvault/results/t434/leads/xcell-diagnosis/followup_analyze.py
Writes terms.tsv (one row per library and arm), terms_summary.tsv, fix_validation.tsv, fix_board.tsv."""
import json, glob, math, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon, rankdata
T = "cruxvault/results/t434/"; O = T + "leads/xcell-diagnosis/"
sys.path.insert(0, ".")
from tools.t406 import recipe as T6
loco = json.load(open(T + "valboard/fits/loco_late.json"))["by_cell"]
rho_all = json.load(open(T + "recipe/recipe_v1.json"))["height"]["rho"]
lib = pd.read_csv(O + "inputs/libraries.tsv", sep="\t").set_index("track")
lad = pd.read_csv(O + "ladder_fits.tsv", sep="\t").set_index("track")
lad["ok"] = np.isfinite(lad.d_peak_ratio) & (lad.d_step > 60)
def fin(s):
    n, sx, sy, sxx, syy, sxy = s
    mx, my = sx / n, sy / n
    return dict(n=n, mx=mx, my=my, vx=sxx / n - mx * mx, vy=syy / n - my * my, cxy=sxy / n - mx * my, sx=sx, sy=sy, sxx=sxx, syy=syy, sxy=sxy)
rows = []
for f in sorted(glob.glob(O + "terms/*.json")):
    j = json.load(open(f)); t = j["track"]; grp = T6.mark_group(j["assay"], j["assay_class"])
    rho = float(loco[j["cell"]]["rho"][grp]) if j["mode"] == "val" else float(rho_all[grp])
    for arm in sorted({k.split("|")[0] for k in j["moments"]}):
        a = fin(j["moments"][arm + "|all"]); q = fin(j["moments"][arm + "|top1"]); c = j["counts"][arm]
        if not (a["vx"] > 0):
            continue
        r = a["cxy"] / math.sqrt(a["vx"] * a["vy"]); s = math.sqrt(a["vx"] / a["vy"]); m = a["mx"]; vy = a["vy"]
        c0 = m * (1 - rho)
        sse1 = rho ** 2 * q["sxx"] + q["syy"] + q["n"] * c0 ** 2 - 2 * rho * q["sxy"] + 2 * rho * c0 * q["sx"] - 2 * c0 * q["sy"]
        rows.append(dict(set=j["mode"], track=t, arm=arm, assay=j["assay"], cell=j["cell"], group=grp, run_type=j["run_type_recorded"],
                         depth_M=j["processing"]["tags"] / 1e6, frag_len=j["processing"]["frag_len"], rho=rho, r=r, height=s, best_slope=a["cxy"] / a["vx"],
                         mean_ratio=a["mx"] / a["my"], nmse=(a["mx"] - a["my"]) ** 2 / vy + (rho * s - r) ** 2 + 1 - r * r,
                         top1_err=sse1 / (a["n"] * vy), count_mean=c[0] / c[3], count_top1=c[1] / c[2], truth_max=j["truth_max"]))
D = pd.DataFrame(rows); D.round(5).to_csv(O + "terms.tsv", sep="\t", index=False)
W = D.pivot_table(index=["set", "track"], columns="arm", values="height")
R = D.pivot_table(index=["set", "track"], columns="arm", values="r")
N = D.pivot_table(index=["set", "track"], columns="arm", values="nmse")
C1 = D.pivot_table(index=["set", "track"], columns="arm", values="count_top1")
CM = D.pivot_table(index=["set", "track"], columns="arm", values="count_mean")
meta = D[D.arm == "model_recorded"].set_index(["set", "track"])
print("libraries:", W.groupby("set").size().to_dict(), "arms:", list(W.columns))
lg = np.log(W)
out = []
def line(name, x, sub=None):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2: return
    out.append(dict(quantity=name, n=len(x), mean=x.mean(), se=x.std(ddof=1) / math.sqrt(len(x)), sd=x.std(ddof=1), median=np.median(x),
                    n_pos=int((x > 0).sum()), wilcoxon_p=wilcoxon(x)[1] if np.any(x != 0) else 1.0))
for st in ("val", "fold"):
    L = lg.loc[st]; mt = meta.loc[st]
    se = (mt.run_type == "single-ended")
    line(f"{st}: log height, model at recorded processing", L.model_recorded)
    line(f"{st}: log height, OBSERVED counts at recorded processing (formula and metadata)", L.observed_recorded)
    line(f"{st}: core part = model minus observed, log height", L.model_recorded - L.observed_recorded)
    line(f"{st}: log count ratio model / observed, top 1 % bins", np.log(C1.loc[st].model_recorded / C1.loc[st].observed_recorded))
    line(f"{st}: log count ratio model / observed, all bins", np.log(CM.loc[st].model_recorded / CM.loc[st].observed_recorded))
    line(f"{st}: tag term = observed recorded minus observed at the cap, log height", L.observed_recorded - L.observed_cap)
    line(f"{st}: after the cap, observed counts, log height", L.observed_cap)
    line(f"{st}: observed counts at the track's own depth and fragment length (diagnostic), log height", L.observed_truthN)
    line(f"{st}: deduplication term = model recorded minus model with no kept share, log height", L.model_recorded - L.model_nodedup)
    line(f"{st}: background term = recorded control minus formula background only, model, log height", L.model_recorded - L.model_bg_only)
    line(f"{st}: background term, observed counts, log height", L.observed_recorded - L.observed_bg_only)
    line(f"{st}: log height, model at the cap (the fix)", L.model_cap)
    line(f"{st}: |log height| model recorded minus |log height| model at the cap", L.model_recorded.abs() - L.model_cap.abs())
    line(f"{st}: squared error over variance, model recorded minus model at the cap", N.loc[st].model_recorded - N.loc[st].model_cap)
    line(f"{st}: log squared error over variance, recorded over cap", np.log(N.loc[st].model_recorded / N.loc[st].model_cap))
    line(f"{st}: correlation, model at the cap minus recorded", R.loc[st].model_cap - R.loc[st].model_recorded)
    for a, b, na, nb in ((np.log(mt.depth_M), L.model_recorded, "log depth", "log height model recorded"),
                         (np.log(mt.depth_M), L.observed_recorded, "log depth", "log height observed recorded"),
                         (np.log(mt.depth_M), L.model_recorded - L.observed_recorded, "log depth", "core part"),
                         (np.log(mt.depth_M), L.model_cap, "log depth", "log height model at cap"),
                         (mt.frag_len, L.model_recorded, "fragment length", "log height model recorded"),
                         (mt.frag_len, L.observed_recorded, "fragment length", "log height observed recorded"),
                         (mt.frag_len, L.model_cap, "fragment length", "log height model at cap"),
                         (L.observed_recorded, L.model_recorded, "log height observed", "log height model")):
        ok = np.isfinite(a.values) & np.isfinite(b.reindex(a.index).values)
        rs = spearmanr(a.values[ok], b.reindex(a.index).values[ok])
        sl = np.polyfit(a.values[ok], b.reindex(a.index).values[ok], 1)[0]
        out.append(dict(quantity=f"{st}: Spearman {na} vs {nb} (OLS slope {sl:+.2f})", n=int(ok.sum()), mean=rs[0], wilcoxon_p=rs[1]))
    print(st, "too tall by 2x (model recorded):", int((W.loc[st].model_recorded > 2).sum()), "| at cap:", int((W.loc[st].model_cap > 2).sum()),
          "| too short by 2x recorded:", int((W.loc[st].model_recorded < 0.5).sum()), "| at cap:", int((W.loc[st].model_cap < 0.5).sum()))
S = pd.DataFrame(out); S.round(4).to_csv(O + "terms_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 110); pd.set_option("display.max_rows", 500)
print(S.round(3).to_string())
# non-single-end libraries, every arm
ns = meta[meta.run_type != "single-ended"].index
print(D[D.set.astype(str).add("|").add(D.track).isin([f"{a}|{b}" for a, b in ns])][["set", "track", "assay", "run_type", "arm", "depth_M", "r", "height", "best_slope", "nmse", "count_mean", "count_top1"]].round(3).to_string())
print(lad.loc[[t for _, t in ns if t in lad.index], ["lambda_bg", "n_rungs", "d_step", "d_peak_ratio", "N_step", "N_known", "ok"]].to_string())
# the fix on validation: five failures and the other 38
five = ["C25M21", "C31M25", "C46M21", "C34M32", "C18M21"]
V = pd.DataFrame({"assay": meta.loc["val"].assay, "cell": meta.loc["val"].cell, "depth_M": meta.loc["val"].depth_M, "run_type": meta.loc["val"].run_type,
                  "height_recorded": W.loc["val"].model_recorded, "height_cap": W.loc["val"].model_cap, "height_observed_recorded": W.loc["val"].observed_recorded,
                  "height_observed_cap": W.loc["val"].observed_cap, "r_recorded": R.loc["val"].model_recorded, "r_cap": R.loc["val"].model_cap,
                  "nmse_recorded": N.loc["val"].model_recorded, "nmse_cap": N.loc["val"].model_cap})
for extra in ("model_parts", "model_parts_cap", "model_cap_as_single", "model_truthN"):
    if extra in W.columns:
        V["height_" + extra] = W.loc["val"][extra]; V["nmse_" + extra] = N.loc["val"][extra]
V["N_truth_M"] = (lad.N_step.where(lad.ok) / 1e6).reindex(V.index); V["d_truth"] = lad.d_step.where(lad.ok).reindex(V.index)
V["five"] = V.index.isin(five)
V.round(4).to_csv(O + "fix_validation.tsv", sep="\t")
print(V.sort_values("depth_M").round(3).to_string())
def ms(x):
    x = np.asarray(x, float); return f"{x.mean():+.4f} (SE {x.std(ddof=1) / math.sqrt(len(x)):.4f}, n {len(x)}, better in {(x > 0).sum()})"
for nm, s in (("five failures", V[V.five]), ("other 38", V[~V.five]), ("all 43", V), ("recorded depth above the cap", V[V.depth_M > 30]), ("recorded depth at or below 30 M", V[V.depth_M <= 30])):
    print(f"FIX {nm}: squared error over variance recorded {s.nmse_recorded.mean():.3f} -> cap {s.nmse_cap.mean():.3f}; gain {ms(s.nmse_recorded - s.nmse_cap)}; log gain {ms(np.log(s.nmse_recorded / s.nmse_cap))}; r change {ms(s.r_cap - s.r_recorded)}; height {np.exp(np.log(s.height_recorded).mean()):.2f} -> {np.exp(np.log(s.height_cap).mean()):.2f}")
# projected board: scale the genome-wide bootstrap values of the model alone by the pilot ratios
Lg = pd.read_csv(T + "room_diag/long.tsv.gz", sep="\t"); Lg = Lg[Lg.entry != "entry"]
M8 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]; HIB = {"gwcorr", "gwspear"}
pub = sorted(e for e in Lg.entry.unique() if not e.startswith("miniCANDI")); Bc = [f"b{i}" for i in range(10)]
arr = {(r.experiment, r.entry, r.measure): r[Bc].to_numpy(float) for _, r in Lg.iterrows()}
exps = sorted(Lg.experiment.unique()); OURS = "miniCANDI:w1.0_model_only"
T1 = D.pivot_table(index=["set", "track"], columns="arm", values="top1_err").loc["val"]
def board(arm, only=None):
    res = {}
    for e in exps:
        ent = pub + [OURS]; n = len(ent); tot = np.zeros((n, 10))
        for m in M8:
            v = np.stack([arr[(e, t, m)] for t in ent]).copy()
            if arm and e in V.index and (only is None or e in only):
                ra = N.loc["val"][arm][e] / N.loc["val"].model_recorded[e]; rt = T1[arm][e] / T1.model_recorded[e]
                if m == "gwcorr": v[-1] = v[-1] + (R.loc["val"][arm][e] - R.loc["val"].model_recorded[e])
                elif m == "mse1obs": v[-1] = v[-1] * rt
                elif m != "gwspear": v[-1] = v[-1] * ra
            rk = np.stack([rankdata(-v[:, b] if m in HIB else v[:, b]) for b in range(10)], 1); tot += np.log(rk / (n + 1))
        cr = np.stack([rankdata(tot[:, b]) for b in range(10)], 1); sq = np.minimum(0.5, cr / (n + 1))
        res[e] = {t: sq[i] for i, t in enumerate(ent)}
    return res
fb = []
base = board(None)
def summ(name, b):
    mine = np.mean([b[e][OURS] for e in exps], 0); avo = np.mean([b[e]["Avocado_p0"] for e in exps], 0)
    pe = pd.Series({e: b[e][OURS].mean() - base[e][OURS].mean() for e in exps})
    fb.append(dict(rendering=name, board_mean=mine.mean(), sd_boot=mine.std(), avocado=avo.mean(), gap_to_avocado=mine.mean() - avo.mean(),
                   change_vs_recorded=pe.mean(), se_over_experiments=pe.std(ddof=1) / math.sqrt(len(pe)), n_better=int((pe < -1e-9).sum()), n_worse=int((pe > 1e-9).sum()),
                   change_five=pe[five].mean(), change_other38=pe[[e for e in V.index if e not in five]].mean()))
summ("recorded (baseline, recomputed)", base)
summ("tag cap, projected", board("model_cap"))
summ("tag cap only where recorded depth is above the cap, projected", board("model_cap", set(V.index[V.depth_M > 30])))
FB = pd.DataFrame(fb); FB.round(4).to_csv(O + "fix_board.tsv", sep="\t", index=False); print(FB.round(4).to_string())
# by mark group
G = V.assign(group=meta.loc["val"].group, gain=V.nmse_recorded - V.nmse_cap, lh0=np.log(V.height_recorded), lh1=np.log(V.height_cap))
print(G.groupby("group").agg(n=("gain", "size"), nmse_recorded=("nmse_recorded", "mean"), nmse_cap=("nmse_cap", "mean"), gain=("gain", "mean"), gain_se=("gain", lambda x: x.std(ddof=1) / math.sqrt(len(x)) if len(x) > 1 else np.nan),
                             log_height_recorded=("lh0", "mean"), log_height_cap=("lh1", "mean")).round(3).to_string())
