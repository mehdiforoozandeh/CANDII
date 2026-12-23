"""miniCANDI versus Avocado and the field: tables for ROOM.md. Reads field_*.tsv and long.tsv."""
import numpy as np, pandas as pd, sys
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA
H = BA.H; M8 = BA.M8; pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
AV = "Avocado_p0"
def tab(variant):
    F = pd.read_csv(H + f"field_{variant}.tsv", sep="\t")
    me = F[F.entry.str.startswith("mini")].set_index("experiment"); av = F[F.entry == AV].set_index("experiment")
    return F, me, av
for variant in ("noceil_w0.625", "w1.0_model_only"):
    F, me, av = tab(variant)
    print(f"\n=== {variant}: mean rank per measure (of 11), miniCANDI vs Avocado, and head-to-head wins")
    rows = []
    for m in M8:
        a = np.stack([BA.arr[(e, "miniCANDI:" + variant, m)] for e in me.index]); b = np.stack([BA.arr[(e, AV, m)] for e in me.index])
        better = (a > b) if m in BA.HIB else (a < b)
        frac = better.mean(1)
        ratio = np.median(a.mean(1) / b.mean(1)) if m not in BA.HIB else np.median(a.mean(1) - b.mean(1))
        rows.append(dict(measure=m, mini_rank=me["rank_" + m].mean(), avo_rank=av.loc[me.index, "rank_" + m].mean(),
                         mini_wins_all10boot=int((frac == 1).sum()), avo_wins_all10boot=int((frac == 0).sum()), mixed=int(((frac > 0) & (frac < 1)).sum()),
                         median_ratio_or_diff=ratio))
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print("combined rank mean: mini %.2f avocado %.2f ; squashed mean: mini %.4f avocado %.4f" % (me.combined.mean(), av.combined.mean(), me.squashed.mean(), av.squashed.mean()))
    d = pd.DataFrame(dict(group=me.group, assay=me.assay, cell=me.cell, mini=me.combined, avo=av.combined, mini_sq=me.squashed, avo_sq=av.squashed,
                          **{"mini_" + m: me["rank_" + m] for m in M8}, **{"avo_" + m: av["rank_" + m] for m in M8}))
    g = d.groupby("group").agg(n=("mini", "size"), mini=("mini", "mean"), avo=("avo", "mean"), mini_sq=("mini_sq", "mean"), avo_sq=("avo_sq", "mean"),
                               mini_gwcorr=("mini_gwcorr", "mean"), avo_gwcorr=("avo_gwcorr", "mean"), mini_mse=("mini_mse", "mean"), avo_mse=("avo_mse", "mean"),
                               mini_1obs=("mini_mse1obs", "mean"), avo_1obs=("avo_mse1obs", "mean"), mini_1imp=("mini_mse1imp", "mean"), avo_1imp=("avo_mse1imp", "mean"),
                               mini_spear=("mini_gwspear", "mean"), avo_spear=("avo_gwspear", "mean"))
    g["excess_sq_sum"] = d.assign(x=d.mini_sq - d.avo_sq).groupby("group").x.sum()
    print(g.round(2).to_string())
    a = d.groupby("assay").agg(n=("mini", "size"), group=("group", "first"), mini=("mini", "mean"), avo=("avo", "mean"), mini_sq=("mini_sq", "mean"), avo_sq=("avo_sq", "mean"),
                               mini_1imp=("mini_mse1imp", "mean"), avo_1imp=("avo_mse1imp", "mean")).sort_values("mini")
    print(a.round(2).to_string())
    d.round(3).to_csv(H + f"per_experiment_{variant}.tsv", sep="\t")
    # room: sum of squashed score if lifted to rank 1 per group
    d["room"] = d.mini_sq - 1 / 12
    print("room (squashed units; total /45 = score points):", (d.groupby("group").room.sum() / 45).round(4).to_dict(), "total", round(d.room.sum() / 45, 4))
    print("experiments at the squash ceiling (combined rank >= 6):", (d.mini >= 6).sum(), sorted(d.index[d.mini >= 6]))
