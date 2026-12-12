"""Does the validation spread ratio s (mean render) follow the truth experiment's enrichment quality?
Inputs: ../moderender/val_per_target.tsv (fair arm), ../recipe/cov_{sparse,pefold}_requested.tsv, and
r_{sparse,pefold}.tsv (replicate rows of the truth experiments: id, track, depth, nsc, rsc, nrf, pbc1, pbc2, frip;
pulled from Fir measurements.tsv of eic_v1_3 and eic_v1_3_2_pf0 by runall.sh). Writes spread_quality.tsv, stats.tsv."""
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, pearsonr
H = Path(__file__).parent
pt = pd.read_csv(H / "../moderender/val_per_target.tsv", sep="\t")
pt = pt[pt.arm == "fair"][["set", "track", "cell", "assay_class", "r", "s", "offset", "r2_raw"]]
rows = []
for s in ["sparse", "pefold"]:
    r = pd.read_csv(H / f"r_{s}.tsv", sep="\t", header=None).iloc[:, :8]
    r.columns = ["mid", "track", "depth", "nsc", "rsc", "nrf", "pbc1", "pbc2"]
    g = r.groupby("track")[["nsc", "rsc", "nrf", "pbc1"]].mean().reset_index(); g["set"] = s
    cv = pd.read_csv(H / f"../recipe/cov_{s}_requested.tsv", sep="\t")[["track", "depth_reads", "read_length"]]
    rows.append(g.merge(cv, on="track"))
d = pt.merge(pd.concat(rows), on=["set", "track"]); d["mark"] = d.track.str[3:]
d["ls"] = np.log(d.s); d["lnsc"] = np.log(d.nsc - 1 + 1e-3)
out = [("all", "n", len(d), ""), ("all", "n_unmatched", 57 - len(d), "")]
for v in ["nsc", "rsc", "nrf", "pbc1", "depth_reads", "read_length"]:
    rho, p = spearmanr(d[v], d.s); out.append(("all", f"spearman_s_{v}", round(rho, 3), round(p, 4)))
for c, g in d.groupby("assay_class"):
    if len(g) >= 5:
        for v in ["nsc", "rsc", "depth_reads"]:
            rho, p = spearmanr(g[v], g.s); out.append((c, f"spearman_s_{v}", round(rho, 3), round(p, 4)))
m = d.groupby("mark").filter(lambda g: len(g) >= 2)
m = m.assign(rs=m.ls - m.groupby("mark").ls.transform("mean"), rn=m.lnsc - m.groupby("mark").lnsc.transform("mean"))
rho, p = spearmanr(m.rn, m.rs); out.append(("within_mark", "spearman_logs_lognsc1", round(rho, 3), round(p, 4)))
rho, p = pearsonr(m.rn, m.rs); out.append(("within_mark", "pearson_logs_lognsc1", round(rho, 3), round(p, 4)))
out.append(("within_mark", "n_targets", len(m), "")); out.append(("within_mark", "n_marks", m.mark.nunique(), ""))
out.append(("within_mark", "slope_logs_per_lognsc1", round(float(np.polyfit(m.rn, m.rs, 1)[0]), 3), ""))
d.drop(columns=["ls", "lnsc"]).to_csv(H / "spread_quality.tsv", sep="\t", index=False)
pd.DataFrame(out, columns=["scope", "stat", "value", "p"]).to_csv(H / "stats.tsv", sep="\t", index=False)
