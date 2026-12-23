"""Size of our EIC dataset in cell types, assay types and measurements, from the tables.

    python size.py <tables dir> [evalset.json] > dataset_size.json   # run where the tables live (Fir)

A measurement is one row of measurements.tsv: one experiment's counts at one unit (pooled or
one biological replicate) and one arm (the base view, or a derived view such as a depth
subsample). Controls are counted separately and are not an assay type.

A primary view is a row whose id ends in `.base` (pooled or replicate) and that has a depth; the
reads are the sum of depth_reads over primary views. Both follow the rebuild's
`slurm/t434/eic_rebuild/report_delta.py`. Validation imputation targets come from the evaluation
set's `imputation_targets` list.
"""
import csv, hashlib, json, sys
from collections import defaultdict
from pathlib import Path

t = Path(sys.argv[1])
rows = list(csv.DictReader(open(t / "measurements.tsv"), delimiter="\t"))
out = {"tables": t.name, "measurements_sha256": hashlib.sha256((t / "measurements.tsv").read_bytes()).hexdigest(),
       "rows": len(rows), "by_split": {}}
for split in ("train", "val", "blind", "all"):
    rs = [r for r in rows if split == "all" or r["in_eic"] == split]
    nc = [r for r in rs if r["assay_class"] != "control"]
    ctl = [r for r in rs if r["assay_class"] == "control"]
    base = [r for r in nc if r["measurement_id"].endswith(".base") and not r["arm_knob"]]
    pooled = [r for r in base if r["unit"] == "pooled"]
    out["by_split"][split] = {
        "cell_types": len({r["cell"] for r in nc}),
        "assay_types": len({r["assay"] for r in nc}),
        "experiments": len({r["experiment"] for r in nc}),
        "challenge_tracks": len({r["eic_track"] for r in pooled if r["eic_track"]}),
        "measurements": len(nc),
        "measurements_pooled_base": len(pooled),
        "measurements_replicate_base": len(base) - len(pooled),
        "measurements_derived": len([r for r in nc if r["arm_knob"]]),
        "control_experiments": len({r["experiment"] for r in ctl}),
        "control_measurements": len(ctl),
    }
cls = defaultdict(set)
for r in rows:
    if r["assay_class"] != "control":
        cls[r["assay_class"]].add(r["assay"])
out["assay_types_by_class"] = {k: len(v) for k, v in sorted(cls.items())}
layers = defaultdict(int)
for r in rows:
    layers[r["layer"]] += 1
out["rows_by_layer"] = dict(sorted(layers.items()))
prim = [r for r in rows if r["measurement_id"].endswith(".base") and r["depth_reads"]]
out["primary_views"] = len(prim)
out["primary_view_reads"] = sum(int(r["depth_reads"]) for r in prim)
acc = {}
for assay in ("DNase-seq", "ATAC-seq"):
    for split in ("train", "val", "blind"):
        have = {r["experiment"] for r in rows if r["assay"] == assay and r["in_eic"] == split}
        pv = {r["experiment"] for r in rows if r["assay"] == assay and r["in_eic"] == split
              and r["measurement_id"].endswith(".base")}
        if have:
            acc[f"{assay} {split}"] = {"with_primary_view": len(pv), "experiments": len(have)}
out["accessibility_primary"] = acc
out["challenge_tracks_present"] = sorted({r["eic_track"] for r in rows if r["eic_track"]
                                         and r["unit"] == "pooled" and r["measurement_id"].endswith(".base")
                                         and r["assay_class"] != "control"})
if len(sys.argv) > 2:
    ev = json.load(open(sys.argv[2]))
    out["evalset"] = {"path": sys.argv[2], "sha256": hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest(),
                      **{k: len(ev[k]) for k in ("imputation_targets", "control_targets", "correction_pairs",
                                                  "replicate_pairs") if k in ev}}
print(json.dumps(out, indent=1))
