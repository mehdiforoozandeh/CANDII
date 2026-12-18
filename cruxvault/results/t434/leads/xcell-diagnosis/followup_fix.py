"""Cross-cell diagnosis, follow-up part 2: the tag-cap rendering with three height rules, chosen on
the left-out TRAINING libraries of the fold model, then reported on validation; depth regressions;
the cap read off TRAINING tracks. Run from the repo root after followup_analyze.py.
Writes cap_evidence.tsv, regress.tsv, fix_rules.tsv, fix_rules_validation.tsv, fix_rules_board.tsv."""
import json, glob, math, sys
import numpy as np, pandas as pd
from scipy.stats import rankdata, wilcoxon
T = "cruxvault/results/t434/"; O = T + "leads/xcell-diagnosis/"
sys.path.insert(0, ".")
from tools.t406 import recipe as T6
loco = json.load(open(T + "valboard/fits/loco_late.json"))["by_cell"]
rho_all = json.load(open(T + "recipe/recipe_v1.json"))["height"]["rho"]
ACC = ("DNase-seq", "ATAC-seq")
# ---- 1. the cap, from training tracks only
lad = pd.read_csv(O + "ladder_fits.tsv", sep="\t")
lst = pd.read_csv(O + "fir/ladder_list.tsv", sep="\t", header=None, names=["set", "track", "path", "d", "n"])
lib = pd.read_csv(O + "inputs/libraries.tsv", sep="\t").set_index("track")
meas = None
lad["ok"] = np.isfinite(lad.d_peak_ratio) & (lad.d_step > 60)
lad["acc"] = lad.track.str.endswith("M02") | lad.track.str.endswith("M01")
ev = []
for st, name in ((("fold", "train"), "training tracks"), (("val",), "validation tracks")):
    for acc in (False, True):
        s = lad[lad.set.isin(st) & (lad.acc == acc)]; g = s[s.ok]; cap = 5e7 if acc else 3e7
        deep = g[g.N_known > cap * 1.005]; sh = g[g.N_known <= cap * 1.005]
        ev.append(dict(tracks=name, assay="DNase-seq and ATAC-seq" if acc else "ChIP-seq", n=len(s), n_read=len(g), cap_M=cap / 1e6,
                       n_recorded_above_cap=len(deep), of_those_track_at_cap=int((abs(deep.N_step / cap - 1) < 0.005).sum()),
                       of_those_track_below_cap=int((deep.N_step < cap * 0.995).sum()), of_those_track_above_cap=int((deep.N_step > cap * 1.005).sum()),
                       max_track_depth_M=g.N_step.max() / 1e6, n_recorded_below_cap=len(sh),
                       median_track_over_recorded_below_cap=(sh.N_step / sh.N_known).median() if len(sh) else np.nan,
                       median_track_over_recorded_above_cap=(deep.N_step / deep.N_known).median() if len(deep) else np.nan))
E = pd.DataFrame(ev); E.round(3).to_csv(O + "cap_evidence.tsv", sep="\t", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_rows", 300); pd.set_option("display.max_colwidth", 90)
print(E.round(3).T.to_string())
# ---- moments
J = {}
for f in sorted(glob.glob(O + "terms/*.json")):
    j = json.load(open(f)); J[(j["mode"], j["track"])] = j
def mom(j, arm, part="all"):
    n, sx, sy, sxx, syy, sxy = j["moments"][f"{arm}|{part}"]; return n, sx, sy, sxx, syy, sxy
def metrics(j, arm, rho):
    n, sx, sy, sxx, syy, sxy = mom(j, arm); mx, my = sx / n, sy / n; vx = sxx / n - mx * mx; vy = syy / n - my * my; c = sxy / n - mx * my
    r = c / math.sqrt(vx * vy); s = math.sqrt(vx / vy)
    q = mom(j, arm, "top1"); c0 = mx * (1 - rho)
    sse1 = rho ** 2 * q[3] + q[4] + q[0] * c0 ** 2 - 2 * rho * q[5] + 2 * rho * c0 * q[1] - 2 * c0 * q[2]
    return dict(r=r, s=s, slope=c / vx, nmse=(mx - my) ** 2 / vy + (rho * s - r) ** 2 + 1 - r * r, top1=sse1 / (n * vy))
def grp(j): return T6.mark_group(j["assay"], j["assay_class"])
def rho_recipe(k):
    j = J[k]; return float(loco[j["cell"]]["rho"][grp(j)]) if k[0] == "val" else float(rho_all[grp(j)])
fold = [k for k in J if k[0] == "fold"]; val = [k for k in J if k[0] == "val"]
# ---- 2. regressions of log best slope and log height on depth, run type, fragment length
reg = []
for st, keys in (("fold (47 left-out training libraries)", fold), ("validation (43)", val)):
    for arm in ("model_recorded", "model_cap", "observed_recorded", "observed_cap"):
        rows = []
        for k in keys:
            j = J[k]; m = metrics(j, arm, 1.0)
            rows.append((math.log(j["processing"]["tags"] / 3e7), float(j["run_type_recorded"] != "single-ended"), (j["processing"]["frag_len"] - 200) / 100, m["s"], m["slope"]))
        A = np.array(rows); Xm = np.column_stack([np.ones(len(A)), A[:, 0], A[:, 1], A[:, 2]])
        for nm, y, ok in (("log height (rendering SD over official SD, before shrinkage)", np.log(A[:, 3]), np.ones(len(A), bool)),
                          ("log best slope (official on rendering)", np.log(np.where(A[:, 4] > 0, A[:, 4], np.nan)), A[:, 4] > 0)):
            b, res, rk, sv = np.linalg.lstsq(Xm[ok], y[ok], rcond=None); e = y[ok] - Xm[ok] @ b; dof = ok.sum() - 4
            cov = (e @ e / dof) * np.linalg.inv(Xm[ok].T @ Xm[ok]); se = np.sqrt(np.diag(cov))
            reg.append(dict(libraries=st, rendering=arm, outcome=nm, n=int(ok.sum()), intercept_at_30M_single_200bp=b[0], se0=se[0], per_log_depth=b[1], se1=se[1],
                            not_single_end=b[2], se2=se[2], per_100bp_fragment=b[3], se3=se[3], resid_sd=math.sqrt(e @ e / dof)))
Rg = pd.DataFrame(reg); Rg.round(3).to_csv(O + "regress.tsv", sep="\t", index=False); print(Rg.round(2).to_string())
# ---- 3. height rules, chosen on the fold libraries
def slope_rule(keys, arm, leave=None):
    """per mark group: median over libraries of the best slope clipped to [0, 1.5] (training libraries only)."""
    d = {}
    for k in keys:
        if k == leave: continue
        d.setdefault(grp(J[k]), []).append(min(1.5, max(0.0, metrics(J[k], arm, 1.0)["slope"])))
    return {g: float(np.median(v)) for g, v in d.items()}
SR = {arm: slope_rule(fold, arm) for arm in ("model_recorded", "model_cap")}
print("slope rule fitted on the 47 fold libraries:", {a: {g: round(v, 2) for g, v in d.items()} for a, d in SR.items()}, "n per group", pd.Series([grp(J[k]) for k in fold]).value_counts().to_dict())
def rho_of(k, arm, rule):
    if rule == "recipe shrinkage": return rho_recipe(k)
    if rule == "no shrinkage": return 1.0
    if k[0] == "fold":   # leave the library itself out of its own fit
        d = slope_rule(fold, arm, leave=k); return d.get(grp(J[k]), 1.0)
    return SR[arm].get(grp(J[k]), 1.0)
RULES = ("recipe shrinkage", "no shrinkage", "slope from left-out training libraries")
five = ["C25M21", "C31M25", "C46M21", "C34M32", "C18M21"]
tab = {}; out = []
for arm in ("model_recorded", "model_cap"):
    for rule in RULES:
        for k in J:
            tab[(arm, rule, k)] = metrics(J[k], arm, rho_of(k, arm, rule)) | {"rho": rho_of(k, arm, rule)}
base = ("model_recorded", "recipe shrinkage")
def cmp(keys, a, name, st):
    x = np.array([tab[a + (k,)]["nmse"] for k in keys]); b = np.array([tab[base + (k,)]["nmse"] for k in keys]); g = b - x; lg = np.log(b / x)
    h = np.array([math.log(tab[a + (k,)]["rho"] * tab[a + (k,)]["s"] / max(tab[a + (k,)]["r"], 1e-3)) for k in keys])
    out.append(dict(libraries=st, subset=name, depth="recorded" if a[0] == "model_recorded" else "capped", height_rule=a[1], n=len(keys), mean_sq_err_over_var=x.mean(), median=np.median(x),
                    gain_vs_frozen=g.mean(), gain_se=g.std(ddof=1) / math.sqrt(len(g)), log_gain=lg.mean(), log_gain_se=lg.std(ddof=1) / math.sqrt(len(g)),
                    n_better=int((g > 1e-9).sum()), n_worse=int((g < -1e-9).sum()), wilcoxon_p=(wilcoxon(g)[1] if np.any(np.abs(g) > 1e-12) else 1.0),
                    mean_log_height_over_ideal=h.mean(), sd_log_height_over_ideal=h.std(ddof=1), n_over_2x=int((h > math.log(2)).sum())))
for a in [(arm, rule) for arm in ("model_recorded", "model_cap") for rule in RULES]:
    cmp(fold, a, "all", "fold"); cmp(val, a, "all", "validation")
    cmp([k for k in val if k[1] in five], a, "five failures", "validation"); cmp([k for k in val if k[1] not in five], a, "other 38", "validation")
    cmp([k for k in fold if J[k]["processing"]["tags"] > (5e7 if J[k]["assay"] in ACC else 3e7)], a, "recorded depth above the cap", "fold")
    cmp([k for k in val if J[k]["processing"]["tags"] > (5e7 if J[k]["assay"] in ACC else 3e7)], a, "recorded depth above the cap", "validation")
F = pd.DataFrame(out).sort_values(["libraries", "subset", "depth", "height_rule"]); F.round(4).to_csv(O + "fix_rules.tsv", sep="\t", index=False)
print(F.round(3).to_string())
pv = pd.DataFrame([dict(track=k[1], assay=J[k]["assay"], cell=J[k]["cell"], depth_M=J[k]["processing"]["tags"] / 1e6, run_type=J[k]["run_type_recorded"], five=k[1] in five,
                        **{f"{'rec' if a == 'model_recorded' else 'cap'}|{ru}|{m}": tab[(a, ru, k)][m] for a in ("model_recorded", "model_cap") for ru in RULES for m in ("rho", "nmse")},
                        r_rec=tab[base + (k,)]["r"], r_cap=tab[("model_cap", "no shrinkage", k)]["r"], s_rec=tab[base + (k,)]["s"], s_cap=tab[("model_cap", "no shrinkage", k)]["s"]) for k in val])
pv.round(4).to_csv(O + "fix_rules_validation.tsv", sep="\t", index=False)
# ---- 4. projected board
Lg = pd.read_csv(T + "room_diag/long.tsv.gz", sep="\t"); Lg = Lg[Lg.entry != "entry"]
M8 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]; HIB = {"gwcorr", "gwspear"}
pub = sorted(e for e in Lg.entry.unique() if not e.startswith("miniCANDI")); Bc = [f"b{i}" for i in range(10)]
arr = {(r.experiment, r.entry, r.measure): r[Bc].to_numpy(float) for _, r in Lg.iterrows()}
exps = sorted(Lg.experiment.unique()); OURS = "miniCANDI:w1.0_model_only"; vt = {k[1] for k in val}
def board(a):
    res = {}
    for e in exps:
        ent = pub + [OURS]; n = len(ent); tot = np.zeros((n, 10))
        for m in M8:
            v = np.stack([arr[(e, t, m)] for t in ent]).copy()
            if a and e in vt:
                x = tab[a + (("val", e),)]; b = tab[base + (("val", e),)]
                if m == "gwcorr": v[-1] = v[-1] + (x["r"] - b["r"])
                elif m == "mse1obs": v[-1] = v[-1] * x["top1"] / b["top1"]
                elif m != "gwspear": v[-1] = v[-1] * x["nmse"] / b["nmse"]
            rk = np.stack([rankdata(-v[:, bb] if m in HIB else v[:, bb]) for bb in range(10)], 1); tot += np.log(rk / (n + 1))
        cr = np.stack([rankdata(tot[:, bb]) for bb in range(10)], 1); sq = np.minimum(0.5, cr / (n + 1))
        res[e] = {t: sq[i].mean() for i, t in enumerate(ent)}
    return res
b0 = board(None); fb = []
for a in [None] + [(arm, rule) for arm in ("model_recorded", "model_cap") for rule in RULES]:
    b = board(a); S = pd.DataFrame(b).T; me = S.mean(); riv = me.drop(OURS)
    pe = S[OURS] - pd.DataFrame(b0).T[OURS]
    oth = [e for e in vt if e not in five]
    fb.append(dict(depth="stored board" if a is None else ("recorded" if a[0] == "model_recorded" else "capped"), height_rule="frozen" if a is None else a[1], ours=me[OURS], avocado=me["Avocado_p0"],
                   gap_to_avocado=me[OURS] - me["Avocado_p0"], best_rival=riv.idxmin(), best_rival_value=riv.min(), position=int((me < me[OURS]).sum()) + 1,
                   change=pe.mean(), change_se=pe.std(ddof=1) / math.sqrt(len(pe)), n_better=int((pe < -1e-9).sum()), n_worse=int((pe > 1e-9).sum()),
                   change_five=pe[five].mean(), change_other38=pe[oth].mean(), change_other38_se=pe[oth].std(ddof=1) / math.sqrt(len(oth))))
FB = pd.DataFrame(fb); FB.round(4).to_csv(O + "fix_rules_board.tsv", sep="\t", index=False); print(FB.round(4).to_string())
