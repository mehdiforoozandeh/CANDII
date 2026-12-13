import json, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = sys.argv[1]; OUT = sys.argv[2]
res = json.load(open(f"{D}/ext_vs_overlap.json")); z = np.load(f"{D}/ext_vs_overlap.npz")
A = list(res); OLD, NEW, INK, MUT = "#eb6834", "#2a78d6", "#1f1f1e", "#8a8a85"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUT, "axes.labelcolor": INK, "xtick.color": MUT,
                     "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False})
q = np.linspace(0, 1, 2001)
fig, ax = plt.subplots(4, len(A), figsize=(2.3 * len(A), 9.2))
for j, a in enumerate(A):
    r = res[a]; o, e = z[f"{a}|q_old"], z[f"{a}|q_new"]
    t = f"{a}\n{r['run_type']} {r['read_length']} bp, ext {r['extsize']} bp"
    # A: CDF of raw counts (log1p x)
    x = ax[0, j]; x.plot(np.log1p(o), q, c=OLD, lw=2, label="overlap (eic_v1_2)"); x.plot(np.log1p(e), q, c=NEW, lw=2, label="ENCODE extension (eic_v1_3)")
    x.set_title(t, fontsize=8, color=INK); x.set_xlabel("log(1 + count) per 25 bp bin")
    if j == 0: x.set_ylabel("A  CDF, raw counts"); x.legend(frameon=False, fontsize=7, loc="lower right")
    # B: CDF of count / track mean (scale-free)
    x = ax[1, j]; x.plot(np.log1p(o / r["mean_old"]), q, c=OLD, lw=2); x.plot(np.log1p(e / r["mean_new"]), q, c=NEW, lw=2)
    x.set_xlabel("log(1 + count / track mean)")
    if j == 0: x.set_ylabel("B  CDF, mean-scaled")
    # C: per-bin scatter
    x = ax[2, j]; so, se = z[f"{a}|sc_old"], z[f"{a}|sc_new"]
    x.scatter(np.log1p(so) + np.random.default_rng(0).uniform(-.15, .15, so.size), np.log1p(se), s=1, c=NEW, alpha=.08, lw=0)
    m = max(np.log1p(so).max(), np.log1p(se).max()); x.plot([0, m], [0, m], c=MUT, lw=1, ls="--")
    x.set_xlabel("log(1 + overlap count)"); x.text(.03, .95, f"r = {r['pearson']:.2f}\nsum ratio {r['sum_new']/r['sum_old']:.2f}x", transform=x.transAxes, va="top", fontsize=7, color=INK)
    if j == 0: x.set_ylabel("C  log(1 + extended count)")
    # D: 10 kb track at the strongest locus
    x = ax[3, j]; s0 = r["win_start_bin"]; pos = (s0 + np.arange(400)) * 25 / 1e6
    x.step(pos, z[f"{a}|win_old"], c=OLD, lw=1.2, where="post"); x.step(pos, z[f"{a}|win_new"], c=NEW, lw=1.2, where="post")
    x.set_xlabel(f"chr19 kb from {pos[0]*1e3:,.0f} kb"); x.lines[0].set_xdata(x.lines[0].get_xdata()); x.set_xticks(np.linspace(pos[0], pos[-1], 3)); x.set_xticklabels(["0", "5", "10"])
    if j == 0: x.set_ylabel("D  count, 10 kb at peak")
fig.suptitle("Read counts per 25 bp bin on chr19: overlap rule (orange) vs ENCODE fragment extension (blue), one base view per assay", fontsize=10, color=INK, x=.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, .97)); fig.savefig(OUT, dpi=150)
print("\t".join(["assay", "sum_ratio", "zero_old", "zero_new", "ac1_old", "ac1_new", "pearson"]))
for a in A:
    r = res[a]; print(a, f"{r['sum_new']/r['sum_old']:.2f}", f"{r['zero_old']:.2f}", f"{r['zero_new']:.2f}", f"{r['ac1_old']:.2f}", f"{r['ac1_new']:.2f}", f"{r['pearson']:.2f}", sep="\t")
