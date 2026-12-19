"""Blend-fix lead, stage 3: the genome-wide validation board of the mean-matched blend (frozen scorer's
per-experiment score files, ranked among the 10 published entries as ../../room_diag/board_analysis.py), and
the pilot result of the mean match with the core-space ridge. Run from the repo root."""
import glob, sys
import numpy as np
import pandas as pd
sys.path.insert(0, "cruxvault/results/t434/leads/xcell-blendfix")
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import analyze as A  # noqa: E402
import board_analysis as BA  # noqa: E402
H = A.H
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 500)
M8 = BA.M8
FILLS = ("C34M02", "C50M02")
ARMS = [("model alone, recorded depth, frozen factors (diagnosis lead)", "gw_diag/rec_frozen"),
        ("model alone, uniform cap, frozen factors (diagnosis lead)", "gw_diag/cap_frozen"),
        ("model alone, uniform cap, training-fitted factors (diagnosis lead)", "gw_diag/cap_train"),
        ("model alone, uniform cap, no shrinkage (diagnosis lead)", "gw_diag/cap_none"),
        ("plain blend 0.25, recorded depth, training-fitted", "gw/plain_0.25_rec"),
        ("mean-matched 0.25, recorded depth, training-fitted", "gw/mm_0.25_rec"),
        ("mean-matched 0.625, recorded depth, training-fitted", "gw/mm_0.625_rec"),
        ("plain blend 0.25, run-type cap, training-fitted", "gw/plain_0.25_cap"),
        ("mean-matched 0.25, run-type cap, training-fitted", "gw/mm_0.25_cap"),
        ("mean-matched 0.375, run-type cap, training-fitted", "gw/mm_0.375_cap"),
        ("mean-matched 0.625, run-type cap, training-fitted", "gw/mm_0.625_cap"),
        ("plain blend 0.25, run-type cap, no shrinkage", "gw/plainnone_0.25_cap"),
        ("mean-matched 0.25, run-type cap, no shrinkage", "gw/mmnone_0.25_cap")]
REF = {"gw/mm_0.25_rec": "gw/plain_0.25_rec", "gw/mm_0.625_rec": "gw/plain_0.25_rec", "gw/mm_0.25_cap": "gw/plain_0.25_cap",
       "gw/mm_0.375_cap": "gw/plain_0.25_cap", "gw/mm_0.625_cap": "gw/plain_0.25_cap", "gw/mmnone_0.25_cap": "gw/plainnone_0.25_cap",
       "gw/plain_0.25_cap": "gw/plain_0.25_rec", "gw/plainnone_0.25_cap": "gw/plain_0.25_cap"}
grp = pd.Series({e: BA.group(e) for e in BA.exps})
res, sq = [], {}
for label, d in ARMS:
    key = "arm:" + d
    n = 0
    for f in sorted(glob.glob(H + d + "/scores/validation_*.tsv")):
        t = pd.read_csv(f, sep="\t")
        e = t.experiment.iloc[0]
        if e in FILLS:
            continue
        t = t.set_index("chrom_set")
        for m in M8:
            BA.arr[(e, key, m)] = np.array([float(t.loc[f"boot{i}", m]) for i in range(10)])
        n += 1
    for e in FILLS:                                    # the two Average fills, as every stored miniCANDI board
        for m in M8:
            BA.arr[(e, key, m)] = BA.arr[(e, "miniCANDI:w0.25", m)]
    F = BA.field(key)
    s = F.groupby("entry").squashed.mean().sort_values()
    ours = F[F.entry == key].set_index("experiment").squashed
    sq[d] = ours
    riv = s.drop(key)
    r = dict(arm=label, n_scored=n, board=s[key], rank=list(s.index).index(key) + 1, best_rival=riv.idxmin(), rival=riv.min(), gap_to_best_rival=s[key] - riv.min())
    for g in sorted(grp.unique()):
        r[g] = ours[grp.index[grp == g]].mean()
    r["paired-end H3K9ac"] = ours["C25M26"]; r["mixed H3K4me2"] = ours["C25M21"]
    res.append(r)
R = pd.DataFrame(res)
for d, ref in REF.items():
    dd = (sq[d] - sq[ref]).drop(list(FILLS))
    i = [k for k, (_, x) in enumerate(ARMS) if x == d][0]
    R.loc[i, "vs"] = [l for l, x in ARMS if x == ref][0]
    R.loc[i, "diff"] = dd.mean() * 43 / 45; R.loc[i, "se"] = dd.std(ddof=1) / np.sqrt(len(dd)) * 43 / 45
    R.loc[i, "better"] = int((dd < 0).sum()); R.loc[i, "worse"] = int((dd > 0).sum())
print(R.round(4).to_string(index=False))
R.round(5).to_csv(H + "tables/gw_board.tsv", sep="\t", index=False)
pd.DataFrame(sq).round(5).to_csv(H + "tables/gw_board_per_experiment.tsv", sep="\t")
chk = BA.field("miniCANDI:w0.25"); print("check: stored plain blend board recomputed here:", round(chk[chk.entry == "miniCANDI:w0.25"].squashed.mean(), 4),
      "; stored model-alone board:", round(BA.field("miniCANDI:w1.0_model_only").pipe(lambda x: x[x.entry == "miniCANDI:w1.0_model_only"]).squashed.mean(), 4))
# per-experiment measures of the two key experiments, capped arms
for e in ("C25M26", "C25M21"):
    rows = []
    for label, d in ARMS:
        t = pd.read_csv(H + d + f"/scores/validation_{e}.tsv", sep="\t").set_index("chrom_set").loc["all23"]
        rows.append(dict(arm=label, mse=float(t.mse), gwcorr=float(t.gwcorr), gwspear=float(t.gwspear), mse1obs=float(t.mse1obs), board_value=sq[d][e]))
    print(e); print(pd.DataFrame(rows).round(4).to_string(index=False))
# run type: single-ended mean
rt = A.load("val_pilotnd").drop_duplicates("track").set_index("track").run_type
se = [e for e in rt.index if rt[e] == "single-ended"]
print("single-ended (41) board value:", {d: round(sq[d][se].mean(), 4) for _, d in ARMS})

# ---- pilot: mean match with the core-space ridge; and the share on training libraries
T2 = A.load("train_pilotnd"); T3 = A.load("train_pilotnd_s3"); V2 = A.load("val_pilotnd"); V3 = A.load("val_pilotnd_s3")
AFF = set("C03M20 C10M18 C12M03 C13M18 C18M03 C24M32 C29M17 C34M25 C46M03 C07M22 C13M22 C34M22 C46M22 C47M22".split())
FM = ["blend_0.25", "meanfix_blend_0.25", "meanfix_blend_0.375", "meanfix_blend_0.625", "meanfix_coreridge_blend_0.25", "model"]
for dep in ("capped", "recorded"):
    tr = pd.concat([T2[T2.depth == dep] if dep == "capped" else A.load("train_pilot").assign(depth="recorded"), T3[T3.depth == dep]])
    tr = tr[tr.form.isin(FM)]
    va = pd.concat([V2[V2.depth == dep], V3[V3.depth == dep]]); va = va[va.form.isin(FM)]
    PT = A.per_library(tr, tr, field=["meanfix_blend_0.25", "meanfix_blend_0.375", "meanfix_blend_0.625"])
    PV = A.per_library(va, tr, field=["meanfix_blend_0.25", "meanfix_blend_0.375", "meanfix_blend_0.625"])
    clean = sorted(set(PT[(PT.run_type == "single-ended") & (PT.form == "blend_0.25")].track) - AFF)
    c = ["set", "form", "n", "r", "d_r", "se_r", "height", "nmse", "d_nmse", "se_nmse", "nmse_rho1", "d_nmse_rho1", "se_nmse_rho1", "rank", "d_rank", "se_rank", "n_r_better", "n_nmse_better"]
    print(f"\n== pilot, {dep} depth (uniform cap): differences to the mean-matched blend at share 0.25 ==")
    s1 = A.summary(PT, clean, "meanfix_blend_0.25", f"train clean single-ended {dep}")
    s2 = A.summary(PV, sorted(PV[PV.run_type == "single-ended"].track.unique()), "meanfix_blend_0.25", f"val single-ended {dep}")
    S_ = pd.concat([s1, s2]); print(S_[c].round(3).to_string(index=False))
    S_.round(4).to_csv(H + f"tables/s3_pilot_{dep}.tsv", sep="\t", index=False)
    print(PV[PV.track.isin(["C25M26", "C25M21"]) & PV.form.isin(["meanfix_blend_0.25", "meanfix_coreridge_blend_0.25", "meanfix_blend_0.625"])][["track", "form", "r", "height", "slope", "nmse", "nmse_rho1"]].round(3).to_string(index=False))
    print(PT[PT.track.isin(["C48M02", "C31M20"]) & PT.form.isin(["meanfix_blend_0.25", "meanfix_coreridge_blend_0.25", "meanfix_blend_0.625"])][["track", "form", "r", "height", "slope", "nmse", "nmse_rho1"]].round(3).to_string(index=False))
