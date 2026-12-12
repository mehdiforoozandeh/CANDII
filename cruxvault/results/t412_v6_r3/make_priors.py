"""Build tools/t412/priors_v6_r3.json (t412 plan v6, round 3, C24r3): priors_v6_r2.json plus
the GC residual repair: gc.average_residual = 1 and gc_resid.<assay> = gc_avg_fit.json
assays.<assay>.gc_resid (median real gc_slope - the Average's own gc_slope, chr21, fold-free;
Solar job 513468). Every other key is unchanged.
  python3 cruxvault/results/t412_v6_r3/make_priors.py     (worktree as cwd)
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r2.json"
fit = HERE / "gc_avg_fit.json"
P = json.loads(src.read_text())
F = json.loads(fit.read_text())
P["gc.average_residual"] = 1.0
for a, r in sorted(F["assays"].items()):
    P[f"gc_resid.{a}"] = round(float(r["gc_resid"]), 6)
v6 = dict(P["_v6"])
v6["round3"] = {
    "repair": "GC assay term over the Average: gc_resid.<assay> replaces gc_lin.<assay> "
              "(synthgen.gc_assay_term); gc_lin.<assay> was calibrated on planted biology and "
              "double-counts the GC response the Average already carries",
    "base": {"path": "tools/t412/priors_v6_r2.json",
             "sha256": hashlib.sha256(src.read_bytes()).hexdigest()},
    "gc_fit": {"path": "cruxvault/results/t412_v6_r3/gc_avg_fit.json",
               "sha256": hashlib.sha256(fit.read_bytes()).hexdigest(),
               "slurm_job_ids": [513468], "chroms": F["chroms"]}}
P["_v6"] = v6
(ROOT / "tools/t412/priors_v6_r3.json").write_text(json.dumps(P, indent=1, sort_keys=True) + "\n")
print("wrote tools/t412/priors_v6_r3.json", len(F["assays"]), "residuals")
