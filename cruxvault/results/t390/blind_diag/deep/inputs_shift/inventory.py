"""Per-target input inventory of an eval set (stdlib only).
python3 inventory.py <tables dir> <evalset.json> <split> <out prefix>
Writes <out>_targets.tsv (one line per target) and <out>_inputs.tsv (one line per input)."""
import csv, json, sys
tables, evalset, split, out = sys.argv[1:5]
rows = {r["measurement_id"]: r for r in csv.DictReader(open(f"{tables}/measurements.tsv"), delimiter="\t")}
ev = json.load(open(evalset))
F = ["measurement_id", "experiment", "assay", "cell", "eic_track", "in_eic", "unit", "layer",
     "depth_reads", "depth_fragments", "run_type", "read_length", "lab", "pipeline",
     "control_measurement_id", "frag_len", "counts_path"]
ti = open(f"{out}_targets.tsv", "w"); ii = open(f"{out}_inputs.tsv", "w")
ti.write("\t".join(["split", "target_track", "n_inputs", "input_assays", "n_ctrl_in"] + ["t_" + f for f in F]) + "\n")
ii.write("\t".join(["split", "target_track", "target_cell"] + F) + "\n")
for t in ev["imputation_targets"]:
    if t["split"] != split or t.get("regime", "leave_one_assay_out") != "leave_one_assay_out":
        continue
    r = rows[t["target"]]
    track = r.get("eic_track") or t["target"]
    ins = [rows[m] for m in t["inputs"]]
    ti.write("\t".join([split, track, str(len(ins)), ",".join(sorted(x["assay"] for x in ins)),
                        str(sum(x["assay"] == "control" for x in ins))] + [r.get(f, "") for f in F]) + "\n")
    for x in ins:
        ii.write("\t".join([split, track, r["cell"]] + [x.get(f, "") for f in F]) + "\n")
print("done", out)
