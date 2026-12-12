"""Aspect 2 of the deep blind diagnosis: chr21 track shape of miniCANDI vs published entrants.

For each experiment given: truth (MOESM2 score cache, blacklist deleted), miniCANDI's scored raw
track (score_raw/raw/<exp>/<exp>.npy), the Average and Avocado baselines, and the two entrants
with the highest all23 gwcorr on that experiment (sprint 04 pe score files). All on chr21, 25 bp.
Per track: quantiles, mean ratio to truth, lag-1 autocorrelation, Pearson and Spearman with truth,
Pearson after clipping at the track's own 99.9 % quantile, Pearson of log1p values, the share of
the squared error carried by the track's own top 0.1 % bins, and nMSE (mse / var(truth)).
Writes <out>/tracks_chr21.tsv. Runs on Nibi (numpy, the scorer's own loaders).
"""
import csv, json, sys
from pathlib import Path
import numpy as np

CODE = "/scratch/mforooz/eicx_blind/entry/code/tools"
sys.path.insert(0, CODE)
sys.path.insert(0, CODE.replace("/tools", "/src"))
from onion_eval import eic_score as E  # noqa: E402

OUT = Path(sys.argv[1])
EXPS = sys.argv[2].split(",")
C = "chr21"
CACHE = Path("/scratch/mforooz/eicx/moesm2/score_cache/pe")
MINE = Path("/scratch/mforooz/eicx_blind/score_raw/raw")
PE = Path("/project/def-maxwl/maxwl/epi_imputation/s04/scores/pe")
import re  # noqa: E402
SLUG2DIR = {re.sub(r"[^A-Za-z0-9_.-]", "_", n): p for _, n, p in E.TEAMS}
bl = E.load_blacklist_bins(E.asset_dir())


def top_gwcorr(exp, k=2):
    v = {}
    for d in PE.iterdir():
        f = d / f"{exp}.csv"
        if d.name.startswith("candi.") or not f.exists():
            continue
        for r in csv.DictReader(open(f)):
            if r["chrom_set"] == "all23":
                v[d.name] = float(r["gwcorr"])
    return sorted(v, key=v.get, reverse=True)[:k]


def rankdata(x):
    return E.rank_average(x.astype(np.float64))


def stats(name, x, t):
    x = x.astype(np.float64)
    q = np.quantile(x, [0.5, 0.9, 0.99, 0.999])
    xc = np.minimum(x, q[3])
    err = (x - t) ** 2
    top = x >= np.quantile(x, 0.999)
    return dict(track=name, mean=x.mean(), q50=q[0], q90=q[1], q99=q[2], q999=q[3], max=x.max(),
                mean_ratio=x.mean() / t.mean(), q999_ratio=q[3] / np.quantile(t, 0.999),
                lag1=np.corrcoef(x[:-1], x[1:])[0, 1],
                pearson=np.corrcoef(x, t)[0, 1],
                spearman=np.corrcoef(rankdata(x), rankdata(t))[0, 1],
                pearson_clip999=np.corrcoef(xc, t)[0, 1],
                pearson_log1p=np.corrcoef(np.log1p(np.maximum(x, 0)), np.log1p(t))[0, 1],
                sqerr_share_top01=err[top].sum() / err.sum(),
                nmse=err.mean() / t.var())


rows = []
for exp in EXPS:
    t = np.load(CACHE / "truth" / exp / f"{C}.npy").astype(np.float64)
    tracks = {"truth": t}
    tracks["miniCANDI"] = E.load_prediction(str(MINE / exp / f"{exp}.npy"), [C], bl)[C]
    for s in ["Average", "Avocado"] + [s for s in top_gwcorr(exp) if s not in ("Average", "Avocado")]:
        tracks[s] = E.load_prediction(f"{SLUG2DIR[s]}/{exp}.bigwig", [C], bl)[C]
    for name, x in tracks.items():
        assert x.shape == t.shape, (exp, name, x.shape, t.shape)
        d = stats(name, x, t)
        d["experiment"] = exp
        rows.append(d)
        print(exp, name, json.dumps({k: round(v, 4) if isinstance(v, float) else v
                                     for k, v in d.items()}), flush=True)
    # do miniCANDI and the top entrant err at the same bins? overlap of top 0.1 % bins
    x = tracks["miniCANDI"]
    for name in tracks:
        if name in ("truth", "miniCANDI"):
            continue
        a = x >= np.quantile(x, 0.999)
        b = tracks[name] >= np.quantile(tracks[name], 0.999)
        tt = t >= np.quantile(t, 0.999)
        print(exp, "top0.1%_overlap", name, "with_miniCANDI", int((a & b).sum()), "of", int(a.sum()),
              "| miniCANDI_top_in_truth_top", int((a & tt).sum()), name, "_top_in_truth_top",
              int((b & tt).sum()), flush=True)
keys = ["experiment", "track", "mean", "q50", "q90", "q99", "q999", "max", "mean_ratio", "q999_ratio",
        "lag1", "pearson", "spearman", "pearson_clip999", "pearson_log1p", "sqerr_share_top01", "nmse"]
with open(OUT / "tracks_chr21.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(keys)
    for d in rows:
        w.writerow([d[k] if isinstance(d[k], str) else f"{d[k]:.5g}" for k in keys])
