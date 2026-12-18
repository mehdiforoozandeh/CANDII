"""Copy of the eval set with the two DNase-seq validation experiments added as targets.

The eval set builder (tools/onion_eval/evalset.py imputation_targets) takes only base views as
targets. OCI-LY7 DNase-seq and vagina DNase-seq have no base row in tables eic_v1_3 (their base
builds are listed in missing.tsv as "not built"); each has only a pooled single-end row
(arm_knob se). This script adds one leave-one-assay-out target per experiment, with the
target = that se row and the inputs chosen by the builder's own rule (input_pool over the
training rows of the same cell, every assay but the target's). Nothing else changes.

    python make_evalset.py <kit> <evalset.json in> <targets.tsv> <evalset.json out>
Runs on Fir (reads the tables); json only, no compute.
"""
import csv
import json
import sys

kit, ev_in, targets, ev_out = sys.argv[1:5]
sys.path.insert(0, f"{kit}/tools")
sys.path.insert(0, kit)
from onion_eval import evalset as EV   # noqa: E402

ev = json.load(open(ev_in))
rows = EV.read_tsv(f"{ev['tables_dir']}/measurements.tsv")
by_id = {r["measurement_id"]: r for r in rows}
pool = EV.input_pool(rows, ("train",), "val")
have = {t["target"] for t in ev["imputation_targets"]}
for t in csv.DictReader(open(targets), delimiter="\t"):
    r = by_id[t["measurement_id"]]
    assert r["in_eic"] == "val" and r["arm_knob"] == "se", r["measurement_id"]
    assert t["measurement_id"] not in have
    loao = sorted(x["measurement_id"] for (c, a), x in pool.items()
                  if c == r["cell"] and a != r["assay"])
    ev["imputation_targets"].append({"target": r["measurement_id"], "inputs": loao,
                                     "regime": "leave_one_assay_out", "split": "val",
                                     "assay": r["assay"], "cell": r["cell"],
                                     "has_halves": EV._halves(r)})
    print(t["track"], r["measurement_id"], len(loao), loao)
json.dump(ev, open(ev_out, "w"), indent=1)
print("wrote", ev_out)
