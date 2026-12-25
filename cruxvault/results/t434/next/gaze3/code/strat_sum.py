"""gaze3: summarize strat.py output across targets (the unit of replication is the experiment).

    python strat_sum.py <strat dir> <base.index.tsv> <out.tsv>

Per predictor, target group, lens and class: bin share, mean truth, bias (truth - prediction),
its t statistic and sign count across experiments, MSE, noise (validation targets), and the
enrichment of the excess squared error (share of sum(residual^2 - noise) over share of bins).
"""
import csv, json, sys
from pathlib import Path
import numpy as np

D, IDXF, OUTF = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
IDX = list(csv.DictReader(open(IDXF), delimiter="\t"))
LAB = json.loads((D / "labels.json").read_text())
LONG = ("H3K9me3", "H3K27me3", "H3K36me3", "H3K79me1", "H3K79me2", "H4K20me1")


def groups(r):
    g = ["all:" + r["in_eic"]]
    a = r["assay"]
    g.append(("long_domain:" if a in LONG else "accessibility:" if "access" in r["assay_class"] else "narrow_marks:") + r["in_eic"])
    g.append(a + ":" + r["in_eic"])
    return g


acc = {}
for f in sorted(D.glob("*.npz")):
    i = int(f.stem); r = IDX[i]; z = np.load(f)
    for key in z.files:
        pred, ln = key.split("|"); a = z[key]
        n, sy, sp, sr, sr2, sn = a
        tot = n.sum(); has_noise = np.isfinite(sn).all()
        ex = sr2 - (sn if has_noise else 0)
        for k, lab in enumerate(LAB[ln]):
            if n[k] < 200:
                continue
            row = dict(bin_share=n[k] / tot, truth=sy[k] / n[k], pred=sp[k] / n[k], bias=sr[k] / n[k], mse=sr2[k] / n[k],
                       noise=sn[k] / n[k] if has_noise else np.nan, se_share=sr2[k] / sr2.sum(),
                       excess_enrich=(ex[k] / ex.sum()) / (n[k] / tot) if has_noise and ex.sum() > 0 else np.nan,
                       bias_rel=(sr[k] / n[k]) - sr.sum() / tot, truth_rel=sy[k] / n[k] - sy.sum() / tot)
            for g in groups(r):
                acc.setdefault((pred, g, ln, lab), []).append(row)
with open(OUTF, "w") as fh:
    cols = ["bin_share", "truth", "truth_rel", "pred", "bias", "mse", "noise", "se_share", "excess_enrich"]
    fh.write("\t".join(["pred", "group", "lens", "class", "n_exp"] + cols + ["bias_t", "bias_frac_pos", "bias_lo", "bias_hi"]) + "\n")
    rng = np.random.default_rng(0)
    for (pred, g, ln, lab), rows in sorted(acc.items()):
        if len(rows) < 3:
            continue
        m = {c: np.nanmean([r[c] for r in rows]) for c in cols}
        b = np.array([r["bias"] for r in rows])
        t = b.mean() / (b.std(ddof=1) / np.sqrt(len(b)) + 1e-12)
        bs = b[rng.integers(0, len(b), (1000, len(b)))].mean(1)
        fh.write("\t".join([pred, g, ln, lab, str(len(rows))] + ["%.5g" % m[c] for c in cols] +
                           ["%.2f" % t, "%.2f" % (b > 0).mean(), "%.4f" % np.quantile(bs, 0.025), "%.4f" % np.quantile(bs, 0.975)]) + "\n")
