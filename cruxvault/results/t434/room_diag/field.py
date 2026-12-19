"""Field view: mean rank per measure for all 11 entries; chromosome-bootstrap noise of the board mean; value ratios
miniCANDI / Avocado per mark group; oracle choice between model share values."""
import numpy as np, pandas as pd, sys
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA
H = BA.H; M8 = BA.M8; pd.set_option("display.width", 250)
for v in ("noceil_w0.625", "w1.0_model_only"):
    F = BA.field("miniCANDI:" + v)
    print("\n==", v); print(F.groupby("entry")[["squashed", "combined"] + ["rank_" + m for m in M8]].mean().sort_values("squashed").round(2).to_string())
# chromosome-bootstrap noise: per-bootstrap board mean
def per_boot(ours):
    from scipy.stats import rankdata
    out = {}
    for e in BA.exps:
        ent = BA.pub + [ours]; tot = np.zeros((11, 10))
        for m in M8:
            x = np.stack([BA.arr[(e, t, m)] for t in ent])
            tot += np.log(np.stack([rankdata(-x[:, b] if m in BA.HIB else x[:, b]) for b in range(10)], 1) / 12)
        sq = np.minimum(0.5, np.stack([rankdata(tot[:, b]) for b in range(10)], 1) / 12)
        for i, t in enumerate(ent): out.setdefault(t, []).append(sq[i])
    return {t: np.mean(v, 0) for t, v in out.items()}
pb = {v: per_boot("miniCANDI:" + v) for v in ("noceil_w0.625", "w1.0_model_only", "w0.25")}
for v, d in pb.items():
    me = d["miniCANDI:" + v]; a = d["Avocado_p0"]
    print(f"{v}: miniCANDI board mean {me.mean():.4f} (SD over 10 chromosome bootstraps {me.std(ddof=1):.4f}); Avocado {a.mean():.4f} ({a.std(ddof=1):.4f}); difference {np.mean(me-a):+.4f} (SD {np.std(me-a, ddof=1):.4f}); miniCANDI ahead in {int((me<a).sum())} of 10")
d = pb["w1.0_model_only"]["miniCANDI:w1.0_model_only"] - pb["noceil_w0.625"]["miniCANDI:noceil_w0.625"]
print(f"model-only minus share 0.625: {d.mean():+.4f} SD over bootstraps {d.std(ddof=1):.4f}")
# value ratios vs Avocado per group (model-only and blend)
for v in ("w1.0_model_only", "noceil_w0.625"):
    rows = []
    for e in BA.exps:
        r = dict(group=BA.group(e))
        for m in M8:
            a = BA.arr[(e, "miniCANDI:" + v, m)].mean(); b = BA.arr[(e, "Avocado_p0", m)].mean()
            r[m] = (a - b) if m in BA.HIB else np.log2(a / b)
        rows.append(r)
    R = pd.DataFrame(rows); print(f"\n{v}: median over experiments of log2(miniCANDI / Avocado) for error measures (negative = miniCANDI better), difference for correlations (positive = miniCANDI better)")
    g = R.groupby("group").median(); g.loc["ALL"] = R.drop(columns="group").median(); print(g.round(3).to_string())
# oracle over model share per experiment
V = ["w1.0_model_only", "w0.8", "noceil_w0.625", "w0.45", "w0.25"]
S = pd.DataFrame({v: (lambda f: f[f.entry.str.startswith("mini")].set_index("experiment").squashed)(BA.field("miniCANDI:" + v)) for v in V})
print("\nboard mean by share:", S.mean().round(4).to_dict(), "| per-experiment best share (oracle, not attainable):", round(S.min(1).mean(), 4), "| best of {model only, 0.25}:", round(S[["w1.0_model_only", "w0.25"]].min(1).mean(), 4))
