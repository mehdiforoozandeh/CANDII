"""Loss curves of the 4 M model (seed 0) and the unchanged model (seeds 0, 1, 2) on one axis.
Run from the repo root:

    python cruxvault/results/t434/leads/bigger-model/curves.py

Inputs (this folder): curves_reference.tsv (the log.jsonl of the base runs and of the earlier
scale runs, one row per logged step) and curves_big.tsv (the same columns from
/scratch/mforooz/t434/leads/bigger-model/runs/big_p4x/seed0/log.jsonl on Fir, made by
`curves.py --from-log log.jsonl big_p4x 0 > curves_big.tsv`).
Outputs: curves_heldout.tsv (held-out loss at every 1,000 steps, one column per run),
curves_train_binned.tsv (training loss, mean over each 1,000-step bin), curves_tail.tsv (the trend
of the last quarter of training), curves.svg (both panels; no plotting library is needed).
"""
import json
import sys

import numpy as np
import pandas as pd

H = "cruxvault/results/t434/leads/bigger-model/"
COLS = ["run", "seed", "step", "windows_seen", "train_loss", "heldout_loss", "lr", "wall_seconds"]

if len(sys.argv) > 1 and sys.argv[1] == "--from-log":
    log, run, seed = sys.argv[2:5]
    print("\t".join(COLS))
    for line in open(log):
        r = json.loads(line)
        if "step" not in r or "loss" not in r:
            continue
        print("\t".join(str(x) for x in [run, seed, r["step"], r["windows_seen"], r["loss"],
                                         r.get("heldout_loss", ""), r["lr"], r["wall_seconds"]]))
    sys.exit(0)

R = pd.read_csv(H + "curves_reference.tsv", sep="\t")
B = pd.read_csv(H + "curves_big.tsv", sep="\t")
D = pd.concat([R[R.run == "base_mm_nd_trainonly"], B])
D["name"] = np.where(D.run == "base_mm_nd_trainonly", "1 M, seed ", "4 M, seed ") + D.seed.astype(str)
names = ["1 M, seed 0", "1 M, seed 1", "1 M, seed 2", "4 M, seed 0"]

held = D.dropna(subset=["heldout_loss"]).pivot(index="step", columns="name", values="heldout_loss")[names]
held.round(5).to_csv(H + "curves_heldout.tsv", sep="\t")
D["bin"] = ((D.step - 1) // 1000 + 1) * 1000
train = D.groupby(["bin", "name"]).train_loss.mean().unstack()[names]
train.round(5).to_csv(H + "curves_train_binned.tsv", sep="\t")
print("== held-out loss ==")
print(held.round(4).to_string())
print("\n== training loss, mean per 1,000 steps ==")
print(train.round(4).to_string())

# trend of the last quarter: slope of the loss on the step, per 1,000 steps
rows = []
for n in names:
    h = held[n].dropna()
    t = train[n].dropna()
    last = h.index.max()
    hq, tq = h[h.index > 0.75 * last], t[t.index > 0.75 * last]
    rows.append({"run": n, "last_step": last,
                 "heldout_last": h.iloc[-1], "heldout_min": h.min(), "heldout_min_step": h.idxmin(),
                 "heldout_mean_last_quarter": hq.mean(),
                 "heldout_slope_last_quarter_per_1000_steps": np.polyfit(hq.index / 1000, hq, 1)[0],
                 "train_mean_last_quarter": tq.mean(),
                 "train_slope_last_quarter_per_1000_steps": np.polyfit(tq.index / 1000, tq, 1)[0],
                 "train_minus_heldout_last_quarter": tq.mean() - hq.mean()})
T = pd.DataFrame(rows)
T.round(5).to_csv(H + "curves_tail.tsv", sep="\t", index=False)
print("\n== tail ==")
print(T.round(4).to_string(index=False))

# ---- SVG: two panels, shared step axis
COLOR = {"1 M, seed 0": "#1f77b4", "1 M, seed 1": "#7fb2d9", "1 M, seed 2": "#b5d3ea", "4 M, seed 0": "#d62728"}
W, PH, ML, MT, GAP = 760, 250, 70, 30, 60
PW = W - ML - 150


def panel(df, y0, title):
    lo, hi = np.nanmin(df.to_numpy()), np.nanmax(df.to_numpy())
    pad = 0.05 * (hi - lo)
    lo, hi = lo - pad, hi + pad
    xm = df.index.max()
    X = lambda s: ML + PW * s / xm
    Y = lambda v: y0 + PH * (hi - v) / (hi - lo)
    out = [f'<rect x="{ML}" y="{y0}" width="{PW}" height="{PH}" fill="none" stroke="#444"/>',
           f'<text x="{ML}" y="{y0 - 8}" font-size="13">{title}</text>']
    for v in np.linspace(lo + pad, hi - pad, 5):
        out.append(f'<line x1="{ML}" x2="{ML + PW}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="#ddd"/>')
        out.append(f'<text x="{ML - 6}" y="{Y(v) + 4:.1f}" font-size="11" text-anchor="end">{v:.3f}</text>')
    for s in range(0, int(xm) + 1, 5000):
        out.append(f'<text x="{X(s):.1f}" y="{y0 + PH + 15}" font-size="11" text-anchor="middle">{s}</text>')
    for n in names:
        c = df[n].dropna()
        pts = " ".join(f"{X(s):.1f},{Y(v):.1f}" for s, v in c.items())
        out.append(f'<polyline points="{pts}" fill="none" stroke="{COLOR[n]}" '
                   f'stroke-width="{2.2 if n.startswith("4") else 1.5}"/>')
    return out


svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{2 * PH + GAP + MT + 40}" '
       f'font-family="Helvetica,Arial,sans-serif"><rect width="100%" height="100%" fill="white"/>']
svg += panel(train, MT, "Training loss (mean over each 1,000 steps)")
svg += panel(held, MT + PH + GAP, "Held-out loss (fixed windows, every 1,000 steps)")
svg.append(f'<text x="{ML + PW / 2}" y="{2 * PH + GAP + MT + 32}" font-size="12" text-anchor="middle">training step (8 windows per step)</text>')
for i, n in enumerate(names):
    y = MT + 14 + 18 * i
    svg.append(f'<line x1="{ML + PW + 12}" x2="{ML + PW + 36}" y1="{y}" y2="{y}" stroke="{COLOR[n]}" stroke-width="2.2"/>')
    svg.append(f'<text x="{ML + PW + 42}" y="{y + 4}" font-size="12">{n}</text>')
svg.append("</svg>")
open(H + "curves.svg", "w").write("\n".join(svg))
print("\nwrote curves.svg")
