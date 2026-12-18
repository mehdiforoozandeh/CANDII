"""ptest/*.json -> ptest_long.tsv (one row per library). usage: ptest_summ.py <dir> <out.tsv>"""
import json, sys
from pathlib import Path
cols = ["experiment", "assay", "assay_class", "cell", "run_type", "depth_reads", "se_view_depth_reads", "status",
        "n_inputs", "n_inputs_not_single", "fit_cells", "fit_run_types",
        "base_r_pe", "base_r_se", "base_slope_pe", "base_slope_se", "base_height_pe", "base_height_se",
        "seinputs_r_pe", "seinputs_r_se", "seinputs_slope_pe", "seinputs_slope_se",
        "truth_r_pe_se", "truth_slope_pe_on_se"]
out = ["\t".join(cols)]
for p in sorted(Path(sys.argv[1]).glob("*.json")):
    d = json.loads(p.read_text())
    s = d["scores"]
    g = lambda k, m: (f"{s[k][m]:.5f}" if k in s else "")
    fit = d["fit"].get("base", {})
    inp = d["inputs"].get("base", [])
    out.append("\t".join(str(x) for x in [
        d["experiment"], d["assay"], d["assay_class"], d["cell"], d["run_type"], d["depth_reads"],
        d["se_view_depth_reads"], "no fit: " + fit["fail"] if "fail" in fit else "scored",
        len(inp), sum(not i[2].startswith("single") for i in inp),
        ",".join(fit.get("fit_cells", [])), ",".join(fit.get("fit_run_types", [])),
        g("base|pe", "r"), g("base|se", "r"), g("base|pe", "best_slope"), g("base|se", "best_slope"),
        g("base|pe", "height_ratio"), g("base|se", "height_ratio"),
        g("seinputs|pe", "r"), g("seinputs|se", "r"), g("seinputs|pe", "best_slope"), g("seinputs|se", "best_slope"),
        f"{d['truth_pe_on_truth_se']['r']:.5f}", f"{d['truth_pe_on_truth_se']['best_slope']:.5f}"]))
Path(sys.argv[2]).write_text("\n".join(out) + "\n")
print(len(out) - 1, "rows")
