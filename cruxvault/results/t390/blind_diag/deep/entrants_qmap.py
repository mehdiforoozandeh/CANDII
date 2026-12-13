"""Check of aspect 2: is miniCANDI's Pearson gap a value-distribution (marginal) problem?

chr21, same tracks as entrants_tracks.py. Quantile-map miniCANDI's scored track (rank-preserving,
so Spearman is unchanged) onto (a) the Average baseline's own chr21 marginal (deployable: no
truth used) and (b) the truth's chr21 marginal (oracle). Report Pearson and nMSE before and after,
and the same for the Average mapped onto the truth's marginal. Writes <out>/qmap_chr21.tsv.
"""
import csv, re, sys
from pathlib import Path
import numpy as np
CODE = "/scratch/mforooz/eicx_blind/entry/code/tools"
sys.path.insert(0, CODE); sys.path.insert(0, CODE.replace("/tools", "/src"))
from onion_eval import eic_score as E  # noqa: E402
OUT = Path(sys.argv[1]); EXPS = sys.argv[2].split(","); C = "chr21"
CACHE = Path("/scratch/mforooz/eicx/moesm2/score_cache/pe")
MINE = Path("/scratch/mforooz/eicx_blind/score_raw/raw")
DIR = {re.sub(r"[^A-Za-z0-9_.-]", "_", n): p for _, n, p in E.TEAMS}
bl = E.load_blacklist_bins(E.asset_dir())

def qmap(x, ref):
    r = E.rank_average(x.astype(np.float64))            # 1..n, ties averaged
    s = np.sort(ref.astype(np.float64))
    return np.interp((r - 1) / (len(x) - 1), np.linspace(0, 1, len(s)), s)

def st(x, t):
    return np.corrcoef(x, t)[0, 1], ((x - t) ** 2).mean() / t.var()

rows = []
for exp in EXPS:
    t = np.load(CACHE / "truth" / exp / f"{C}.npy").astype(np.float64)
    m = E.load_prediction(str(MINE / exp / f"{exp}.npy"), [C], bl)[C].astype(np.float64)
    a = E.load_prediction(f"{DIR['Average']}/{exp}.bigwig", [C], bl)[C].astype(np.float64)
    for name, x in [("miniCANDI", m), ("miniCANDI_qmap_to_Average", qmap(m, a)),
                    ("miniCANDI_qmap_to_truth", qmap(m, t)), ("Average", a),
                    ("Average_qmap_to_truth", qmap(a, t))]:
        r, n = st(x, t)
        rows.append([exp, name, f"{r:.4f}", f"{n:.4f}"]); print(rows[-1], flush=True)
with open(OUT / "qmap_chr21.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "track", "pearson", "nmse"]); w.writerows(rows)
