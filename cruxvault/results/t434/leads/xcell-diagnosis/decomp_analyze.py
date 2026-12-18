"""Cross-cell diagnosis, part 2: track-level decomposition from the Fir job (fir/decomp.py).
Run from the repo root after per_experiment.tsv exists and decomp/*.json were pulled:
    python cruxvault/results/t434/leads/xcell-diagnosis/decomp_analyze.py
Writes decomp.tsv (one row per experiment and model share), decomp_tests.tsv, check.tsv."""
import json, glob, math, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
T = "cruxvault/results/t434/"; O = T + "leads/xcell-diagnosis/"
sys.path.insert(0, ".")
from tools.t406 import recipe as T6
loco = json.load(open(T + "valboard/fits/loco_late.json"))["by_cell"]
pe = pd.read_csv(O + "per_experiment.tsv", sep="\t", index_col=0)
def fin(s):
    n, sx, sy, sxx, syy, sxy = s
    mx, my = sx / n, sy / n
    return dict(n=n, mx=mx, my=my, vx=sxx / n - mx * mx, vy=syy / n - my * my, cxy=sxy / n - mx * my, sxx=sxx, syy=syy, sxy=sxy, sx=sx, sy=sy)
rows = []
for f in sorted(glob.glob(O + "decomp/*.json")):
    j = json.load(open(f)); t = j["track"]
    rho = float(loco[j["cell"]]["rho"][T6.mark_group(j["assay"], j["assay_class"])])
    A = fin(j["moments"]["1.0|all"]); vy = A["vy"]
    acx = {lag: fin(j["moments"][f"acx|{lag}"]) for lag in (1, 4, 40)}
    acy = {lag: fin(j["moments"][f"acy|{lag}"]) for lag in (1, 4, 40)}
    for w in ("1.0", "0.625", "0.25", "0.0"):
        if f"{w}|all" not in j["moments"]:
            continue
        a = fin(j["moments"][f"{w}|all"]); m = a["mx"]
        r = a["cxy"] / math.sqrt(a["vx"] * a["vy"]); s = math.sqrt(a["vx"] / a["vy"])
        row = dict(track=t, share=float(w), rho=rho, r=r, s_raw=s, slope_best=a["cxy"] / a["vx"], mean_x=m, mean_y=a["my"], var_y=vy,
                   run_type=j["processing"]["run_type"], tags_M=j["processing"]["tags"] / 1e6, d=j["d"])
        def nm(rh):   # squared error over variance after shrinkage rh, and its three parts
            off = (a["mx"] - a["my"]) ** 2 / vy
            return off + (rh * s - r) ** 2 + (1 - r * r), off, (rh * s - r) ** 2, 1 - r * r
        row["nmse"], row["part_offset"], row["part_slope"], row["part_shape"] = nm(rho)
        row["nmse_noshrink"] = nm(1.0)[0]
        row["nmse_bestslope"] = nm(r / s)[0]                      # the least error an affine map with the same mean can reach
        for st in ("top1", "mid9", "bot90"):                       # error of the shrunk track by truth stratum, as a share of var_y x n_all
            q = fin(j["moments"][f"{w}|{st}"])
            # sum over the stratum of (m + rho (x - m) - y)^2
            c0 = m * (1 - rho)
            sse = (rho ** 2) * q["sxx"] + q["syy"] + q["n"] * c0 ** 2 - 2 * rho * q["sxy"] + 2 * rho * c0 * q["sx"] - 2 * c0 * q["sy"]
            row[f"err_{st}"] = sse / (a["n"] * vy)
            row[f"bias_{st}"] = (c0 + rho * q["mx"] - q["my"])     # mean signed error in the stratum (track units)
            row[f"truthmean_{st}"] = q["my"]
            row[f"r_{st}"] = q["cxy"] / math.sqrt(q["vx"] * q["vy"]) if q["vx"] > 0 and q["vy"] > 0 else np.nan
        p = fin(j["moments"][f"{w}|pool1kb"]); row["r_1kb"] = p["cxy"] / math.sqrt(p["vx"] * p["vy"])
        if w == "1.0":
            for lag in (1, 4, 40):
                row[f"ac_pred_{lag}"] = acx[lag]["cxy"] / math.sqrt(acx[lag]["vx"] * acx[lag]["vy"])
                row[f"ac_truth_{lag}"] = acy[lag]["cxy"] / math.sqrt(acy[lag]["vx"] * acy[lag]["vy"])
        c = j["core"]
        for st in ("all", "top1", "mid9", "bot90"):
            n_, vm, vr, mu0, mu = c[st]
            row[f"core_ridge_over_model_{st}"] = vr / vm if vm > 0 else np.nan
            row[f"kept_share_{st}"] = mu / mu0 if mu0 > 0 else np.nan
        rows.append(row)
D = pd.DataFrame(rows); D.round(5).to_csv(O + "decomp.tsv", sep="\t", index=False)
print("experiments:", D.track.nunique(), "rows:", len(D))
# second route: the job's values against the stored boards
B = {}
for w, name in ((1.0, "1.0"), (0.25, "0.25"), (0.0, "0.0"), (0.625, "0.625")):
    b = pd.read_csv(T + f"capsweep/boards_w/w_{name}.tsv", sep="\t")
    B[w] = b.pivot_table(index="experiment", columns="measure", values="value")
ck = []
for _, x in D.iterrows():
    b = B[x.share].loc[x.track]
    ck.append(dict(track=x.track, share=x.share, r_job=x.r, r_board=b.gwcorr, nmse_job=x.nmse, nmse_board=b.nmse,
                   top1_job=x.err_top1 * x.var_y / 0.01, mse1obs_board=b.mse1obs))
ck = pd.DataFrame(ck); ck["d_r"] = ck.r_job - ck.r_board; ck["rel_nmse"] = ck.nmse_job / ck.nmse_board - 1; ck["rel_top1"] = ck.top1_job / ck.mse1obs_board - 1
ck.round(5).to_csv(O + "check.tsv", sep="\t", index=False)
print("CHECK max |r job - board|:", ck.d_r.abs().max(), "| median, max |rel nmse|:", ck.rel_nmse.abs().median(), ck.rel_nmse.abs().max(), "| median, max |rel top1 err|:", ck.rel_top1.abs().median(), ck.rel_top1.abs().max())
print(ck.reindex(ck.rel_nmse.abs().sort_values(ascending=False).index).head(6).round(4).to_string())
M = D[D.share == 1.0].set_index("track"); R0 = D[D.share == 0.0].set_index("track"); B25 = D[D.share == 0.25].set_index("track")
idx = [t for t in pe.index if t in M.index]
pe = pe.loc[idx]; M = M.loc[idx]
out = []
def line(name, x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    out.append(dict(quantity=name, n=len(x), mean=x.mean(), se=x.std(ddof=1) / math.sqrt(len(x)), median=np.median(x), n_pos=int((x > 0).sum()), wilcoxon_p=wilcoxon(x)[1] if np.any(x != 0) else 1))
# model alone: parts of squared error over variance
for k in ("nmse", "part_shape", "part_slope", "part_offset", "err_top1", "err_mid9", "err_bot90", "nmse_bestslope", "nmse_noshrink"):
    line(f"model alone: {k}", M[k])
line("model alone: height ratio before shrinkage (sd rendering / sd truth)", M.s_raw)
line("model alone: best slope", M.slope_best)
line("model alone: shrinkage in use minus best slope (positive = too tall)", M.rho - M.slope_best)
line("model alone: height error part with best slope instead (lower bound 0)", M.part_slope)
# Avocado against the model alone: the same parts, from board files (per_experiment.tsv)
av_shape = 1 - pe.avocado_gwcorr ** 2; av_nmse = pe.avocado_mse / M.var_y
av_height = av_nmse - av_shape; av_top1 = 0.01 * pe.avocado_mse1obs / M.var_y; av_rest = av_nmse - av_top1
line("Avocado: nmse", av_nmse); line("Avocado: shape part", av_shape); line("Avocado: height part (slope + offset)", av_height)
line("gap model - Avocado: nmse", M.nmse - av_nmse)
line("gap model - Avocado: shape part", M.part_shape - av_shape)
line("gap model - Avocado: height part", M.part_slope + M.part_offset - av_height)
line("gap model - Avocado: error in top 1 % bins by truth", M.err_top1 - av_top1)
line("gap model - Avocado: error in other 99 % bins", M.err_mid9 + M.err_bot90 - av_rest)
line("gap model(best slope) - Avocado: nmse", M.nmse_bestslope - av_nmse)
line("gap log nmse model / Avocado", np.log(M.nmse / av_nmse))
line("gap log nmse model(best slope) / Avocado", np.log(M.nmse_bestslope / av_nmse))
line("model alone: bias in bottom 90 % bins over truth mean there", M.bias_bot90 / M.truthmean_bot90)
line("model alone: bias in top 1 % bins over truth mean there", M.bias_top1 / M.truthmean_top1)
line("model alone: r at 1 kb minus r at 25 bp", M.r_1kb - M.r)
for lag in (1, 4, 40):
    line(f"autocorrelation lag {lag} bins: rendering minus truth", M[f"ac_pred_{lag}"] - M[f"ac_truth_{lag}"])
# ridge against model
r0 = R0.reindex(idx); b25 = B25.reindex(idx)
line("ridge alone - model: r", r0.r - M.r); line("ridge alone / model: height ratio (log)", np.log(r0.s_raw / M.s_raw))
line("blend 0.25 / model: height ratio (log)", np.log(b25.s_raw / M.s_raw))
line("ridge alone - model: best slope", r0.slope_best - M.slope_best)
line("core: ridge over model, top 1 % bins", M.core_ridge_over_model_top1); line("core: ridge over model, all bins", M.core_ridge_over_model_all)
line("core: ridge over model, bottom 90 %", M.core_ridge_over_model_bot90)
line("kept share after single-end deduplication, top 1 % bins", M.kept_share_top1)
line("blend 0.25 - model: nmse", b25.nmse - M.nmse); line("blend 0.25 - model: shape part", b25.part_shape - M.part_shape)
line("blend 0.25 - model: height part", b25.part_slope + b25.part_offset - M.part_slope - M.part_offset)
line("blend 0.25 - Avocado: nmse", b25.nmse - av_nmse); line("blend 0.25 - Avocado: shape", b25.part_shape - av_shape)
line("blend 0.25 - Avocado: height part", b25.part_slope + b25.part_offset - av_height)
line("blend 0.25(best slope) - Avocado: nmse", b25.nmse_bestslope - av_nmse)
pd.DataFrame(out).round(4).to_csv(O + "decomp_tests.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(pd.DataFrame(out).round(4).to_string())
# relations
for a, b, na, nb in ((M.s_raw * M.rho - M.r, pe.gap_avocado_height, "model too tall (rho s - r)", "Avocado height lead"),
                     (M.slope_best, np.log(r0.s_raw / M.s_raw), "model best slope", "ridge height change"),
                     (M.tags_M, M.slope_best, "depth", "model best slope"),
                     (pe.n_train_cells_with_assay, r0.r - M.r, "training cells with assay", "ridge r gain"),
                     (pe.n_train_assays_in_cell, r0.r - M.r, "training assays in cell", "ridge r gain"),
                     (pe.gap_avocado_gwcorr, r0.r - M.r, "Avocado r lead", "ridge r gain")):
    ok = ~(np.isnan(a.values) | np.isnan(b.values)); print(f"spearman {na} vs {nb}: {spearmanr(a.values[ok], b.values[ok])[0]:+.2f} p={spearmanr(a.values[ok], b.values[ok])[1]:.3f} n={ok.sum()}")
# the two non-single-end experiments against the single-end ones
cols = ["run_type", "tags_M", "d", "r", "s_raw", "slope_best", "rho", "nmse", "core_ridge_over_model_top1", "core_ridge_over_model_bot90", "kept_share_top1"]
X = M[cols].copy(); X["assay"] = pe.assay; X["cell"] = pe.cell
X["ridge_r"] = r0.r; X["ridge_s"] = r0.s_raw; X["ridge_slope"] = r0.slope_best; X["b25_r"] = b25.r; X["b25_s"] = b25.s_raw; X["b25_nmse"] = b25.nmse
X["avocado_r"] = pe.avocado_gwcorr; X["avocado_nmse"] = av_nmse
print(X.round(3).to_string())
se = X[X.run_type == "single"]
print("single-end: n", len(se), "| ridge r - model r: mean %.3f sd %.3f min %.3f | log height change: mean %.3f sd %.3f" % ((se.ridge_r - se.r).mean(), (se.ridge_r - se.r).std(), (se.ridge_r - se.r).min(), np.log(se.ridge_s / se.s_raw).mean(), np.log(se.ridge_s / se.s_raw).std()))
print("single-end model best slope: median %.2f, n below 1: %d of %d" % (se.slope_best.median(), (se.slope_best < 1).sum(), len(se)))
g = pe.group
G = pd.DataFrame({"group": g, "nmse": M.nmse, "shape": M.part_shape, "slope": M.part_slope, "offset": M.part_offset, "top1": M.err_top1, "rest": M.err_mid9 + M.err_bot90,
                  "avo_nmse": av_nmse, "avo_shape": av_shape, "avo_height": av_height, "avo_top1": av_top1, "avo_rest": av_rest, "best_slope": M.slope_best, "rho": M.rho,
                  "b25_nmse": b25.nmse, "b25_shape": b25.part_shape, "ridge_core_top1": M.core_ridge_over_model_top1})
gm = G.groupby("group").median().round(3); gm["n"] = G.groupby("group").size(); print(gm.to_string()); gm.to_csv(O + "decomp_group_median.tsv", sep="\t")
