"""Collect shape/*.json into shape_long.tsv (one row per experiment and variant). usage: shape_summ.py <dir> <out.tsv>"""
import json, sys
from pathlib import Path
cols = ["track", "assay", "assay_class", "cell", "run_type", "depth_reads", "variant", "r", "height_ratio",
        "best_slope", "r2_raw", "core_mean", "core_top1pct_mean", "core_max", "core_r_log_with_model"]
out = ["\t".join(cols)]
for p in sorted(Path(sys.argv[1]).glob("*.json")):
    d = json.loads(p.read_text())
    if not d.get("have_ridge"):
        continue
    for v, m in d["moments"].items():
        c = d["core"][v]
        out.append("\t".join(str(x) for x in [
            d["track"], d["assay"], d["assay_class"], d["cell"], d["run_type"], d["depth_reads"], v,
            f"{m['r']:.5f}", f"{m['height_ratio']:.4f}", f"{m['best_slope']:.4f}", f"{m['r2_raw']:.5f}",
            f"{c['mean']:.4f}", f"{c['top1pct_mean']:.3f}", f"{c['max']:.2f}", f"{c['r_log_with_model']:.4f}"]))
Path(sys.argv[2]).write_text("\n".join(out) + "\n")
print(len(out) - 1, "rows")
