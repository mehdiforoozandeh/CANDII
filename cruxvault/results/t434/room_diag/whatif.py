"""What-if sizing on the board mean (mean squashed combined rank; lower is better): replace miniCANDI's value on one
measure by a reference entry's value where the reference is better, and recompute. Also the masking arithmetic."""
import numpy as np, pandas as pd, sys
from scipy.stats import rankdata
from scipy import integrate
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA
M8 = BA.M8
def board(ours, sub=None, exps=None):
    tot_s = []
    for e in (exps or BA.exps):
        ent = BA.pub + [ours]; tot = np.zeros((11, 10))
        for m in M8:
            x = np.stack([BA.arr[(e, t, m)] for t in ent])
            if sub and m in sub[0]:
                ref = x[ent.index(sub[1])] if sub[1] != "best" else (x[:10].max(0) if m in BA.HIB else x[:10].min(0))
                x[10] = np.maximum(x[10], ref) if m in BA.HIB else np.minimum(x[10], ref)
            tot += np.log(np.stack([rankdata(-x[:, b] if m in BA.HIB else x[:, b]) for b in range(10)], 1) / 12)
        tot_s.append(np.minimum(0.5, np.stack([rankdata(tot[:, b]) for b in range(10)], 1)[10] / 12).mean())
    return float(np.mean(tot_s))
for v in ("w1.0_model_only", "noceil_w0.625", "w0.25"):
    o = "miniCANDI:" + v; base = board(o); print(f"\n{v}: board mean {base:.4f}")
    for name, ms in [(m, [m]) for m in M8] + [("the 3 region errors", ["mseprom", "msegene", "mseenh"]), ("both top-1% errors", ["mse1obs", "mse1imp"]), ("all 6 error measures", [m for m in M8 if m.startswith("mse")])]:
        a = board(o, (ms, "Avocado_p0")); b = board(o, (ms, "best"))
        print(f"  match Avocado where it is better on {name:22s}: {a:.4f} ({a-base:+.4f}) | match the best published entry: {b:.4f} ({b-base:+.4f})")
# masking arithmetic: P(at most k of n other tracks masked) with p ~ U(0.2, 0.8), each track masked independently
from scipy.stats import binom
for n in (3, 6, 12, 18, 22, 25):
    for k in (0, 1, 2):
        pr = integrate.quad(lambda p: binom.cdf(k, n, p), 0.2, 0.8)[0] / 0.6
        print(f"cell with {n} tracks: P(at most {k} masked in a training window) = {pr:.4f}", end=" ; ")
    print("mean visible = %.1f" % (n * 0.5))
