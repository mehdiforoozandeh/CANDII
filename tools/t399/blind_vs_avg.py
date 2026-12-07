"""t399: copied unchanged from cruxvault/results/t390/blind_diag/cause/sparse_inputs/blind_vs_avg.py
(branch implementation/t390-eic-blind-scoring), so the h99 measures of both models use the t390 code.
How the existing blind predictions relate to the model's own Average input (issue 72, aspect
sparse_inputs). CPU only, no prediction.

python blind_vs_avg.py <kit> <run_dir> <tables_blind> <cov_blind.tsv> <blind_targets.tsv> <pred_counts_dir> <out.tsv>

Per blind target and chromosome (chr21, chr9): the predicted mu (tv_blindavg counts), the observed
counts, and the Average input exactly as the model read it (`OnionDataset.average` under the blind
run's config, i.e. the leave-one-cell-out rate per million reads from eic_v1_2_blind_average.h5),
expressed as counts at the target's depth (rate x depth_reads / 1e6).
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np
import torch

KIT, RUN, TABLES, COV, BT, PRED, OUT = sys.argv[1:8]
sys.path.insert(0, str(Path(KIT) / "tools"))
from minicandi import contract as C  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

cfg = dict(torch.load(Path(RUN) / "ckpt.pt", map_location="cpu", weights_only=False)["config"])
cfg.pop("chroms", None)
cfg["allow_blind"] = True
print("average_h5", cfg["average_h5"], flush=True)
ds = OnionDataset(TABLES, "blind", cfg, seed=0)
cov = {r["track"]: r for r in csv.DictReader(open(COV), delimiter="\t")}
bt = {r["target_track"]: r for r in csv.DictReader(open(BT), delimiter="\t")}


def pearson(a, b):
    a = a - a.mean(); b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


cols = ["track", "assay", "cell", "n_inputs", "input_assays", "depth_reads", "read_length", "chrom",
        "pred_sum", "obs_sum", "avg_sum", "pred_over_obs", "pred_over_avg", "obs_over_avg",
        "top1obs_pred_over_obs", "top1obs_avg_over_obs", "top01obs_pred_over_obs",
        "top01obs_avg_over_obs", "top1avg_pred_over_avg", "top1avg_obs_over_avg",
        "r_pred_obs", "r_avg_obs", "r_pred_avg", "rlog_pred_obs", "rlog_avg_obs", "rlog_pred_avg",
        "slope_logpred_on_logavg"]
with open(OUT, "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for tt in sorted(bt):
        r = bt[tt]
        pf = Path(PRED) / f"{tt}.h5"
        if not pf.exists():
            print("no prediction", tt); continue
        mid = r["t_measurement_id"]
        row = ds.rows[mid]
        t = C.TRACK_INDEX[row["assay"]]
        obs_path = cov[tt]["observed_counts"] if tt in cov else row["counts_path"].split("h5:", 1)[1]
        depth = float(row["depth_reads"])
        for ch in ("chr21", "chr9"):
            with h5py.File(pf) as fp, h5py.File(obs_path) as fob:
                mu = fp["mu"][ch][()].astype(np.float64)
                y = fob[ch][()].astype(np.float64)
            n = min(len(mu), len(y), ds.n_bins[ch])
            mu, y = mu[:n], y[:n]
            a = ds.average(row["cell"], ch, 0, n)[:, t].astype(np.float64) * depth / 1e6
            d = {"track": tt, "assay": row["assay"], "cell": row["cell"], "n_inputs": r["n_inputs"],
                 "input_assays": r["input_assays"], "depth_reads": depth,
                 "read_length": row["read_length"], "chrom": ch,
                 "pred_sum": mu.sum(), "obs_sum": y.sum(), "avg_sum": a.sum(),
                 "pred_over_obs": mu.sum() / y.sum(), "pred_over_avg": mu.sum() / a.sum(),
                 "obs_over_avg": y.sum() / a.sum()}
            for q, nm in ((0.01, "top1"), (0.001, "top01")):
                k = max(1, int(round(q * n)))
                it = np.argpartition(y, -k)[-k:]
                d[f"{nm}obs_pred_over_obs"] = mu[it].mean() / y[it].mean()
                d[f"{nm}obs_avg_over_obs"] = a[it].mean() / y[it].mean()
            k = max(1, int(round(0.01 * n)))
            ia = np.argpartition(a, -k)[-k:]
            d["top1avg_pred_over_avg"] = mu[ia].mean() / a[ia].mean()
            d["top1avg_obs_over_avg"] = y[ia].mean() / a[ia].mean()
            d["r_pred_obs"], d["r_avg_obs"], d["r_pred_avg"] = pearson(mu, y), pearson(a, y), pearson(mu, a)
            lm, ly, la = np.log1p(mu), np.log1p(y), np.log1p(a)
            d["rlog_pred_obs"], d["rlog_avg_obs"], d["rlog_pred_avg"] = pearson(lm, ly), pearson(la, ly), pearson(lm, la)
            sel = a > np.quantile(a, 0.5)            # slope of log pred on log avg, upper half of avg
            d["slope_logpred_on_logavg"] = float(np.polyfit(np.log(a[sel] + 1e-3), np.log(mu[sel] + 1e-3), 1)[0])
            fo.write("\t".join(f"{d[c]:.6g}" if isinstance(d[c], float) else str(d[c]) for c in cols) + "\n")
            fo.flush()
        print(tt, "done", flush=True)
