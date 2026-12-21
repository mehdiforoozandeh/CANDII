"""PI ruling D260: re-extend the uniform histone experiments whose ENCODE4 pooled fragment
length differs from ENCODE3's by more than 5 bp, with ENCODE3's published value.

    python3 encode3_ext.py <tables dir> <fraglen_vs_encode.tsv> <out dir>

Reads the tables' measurements.tsv and ext.tsv, and the processing audit's per-measurement
ENCODE3 / ENCODE4 values. Writes into <out dir>:
  side_encode3.tsv   one row per changed measurement, in the side-table schema
                     (measurement_id, frag_len_estimated, estimate_kind, ...) plus the old value
  ext_encode3.tsv    the tables' ext.tsv with only the changed rows rewritten; `run` reads it
  recount.txt        the measurement ids to recount
  experiments.txt    the affected experiments
  summary.json       counts by kind

Rules (logged in eic_verify/RECOUNT_ENCODE3.md):
  * affected experiment: a uniform-layer pooled base row with both published values and
    |ENCODE4 - ENCODE3| > 5 bp;
  * its pooled rows (base and the derived views that keep the base value): ENCODE3 pooled value;
  * its replicate rows: that replicate's ENCODE3 value, else the ENCODE3 pooled value; a published
    value of 0 (ENCSR347DAG rep1, a failed estimate) counts as no value;
  * an experiment whose rows are built from one replicate alone (ONE_REPLICATE, D263): its
    pooled rows take that replicate's ENCODE3 value, because the counts come from that
    replicate's alignment, and the organizers' pooled value is the mean over the replicates
    used; the controls' mean is recomputed with it;
  * the run arms crop36, crop50 and se keep their own estimate: they are separate pipeline runs
    on different reads, and no published value describes them;
  * controls: the documented rule, recomputed. A control row whose source is control_mean takes
    the rounded mean of the pooled base fraglen of the treatments its detail lists, with the new
    values substituted. The native layer and the testbed are untouched.
"""
import csv
import json
import sys
from pathlib import Path

TABLES, FVE, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)
RUN_ARMS_OWN = ("crop36", "crop50", "se")
# D263 (2026-12-21): C25M22 is replicate 1 alone, and its rows are built from replicate 1's reads
ONE_REPLICATE = {"ENCSR539TKY": 1}


def read(p):
    with open(p) as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


meas = {r["measurement_id"]: r for r in read(TABLES / "measurements.tsv")}
ext_rows = read(TABLES / "ext.tsv")
ext_cols = list(ext_rows[0].keys())
ext = {r["measurement_id"]: r for r in ext_rows}
fve = {r["measurement_id"]: r for r in read(FVE)}

e3_pooled, e3_rep = {}, {}
for mid, r in fve.items():
    if r["layer"] != "uniform":
        continue
    e3, e4 = f(r["encode3"]), f(r["encode4"])
    if r["unit"] == "pooled" and e3 is not None and e4 is not None and abs(e4 - e3) > 5:
        e3_pooled[r["experiment"]] = int(round(e3))
        if r["experiment"] in ONE_REPLICATE:
            reps = json.loads(r["encode3_reps"])
            e3_pooled[r["experiment"]] = int(round(reps[ONE_REPLICATE[r["experiment"]] - 1]))
for mid, r in fve.items():
    if r["layer"] == "uniform" and r["unit"].startswith("br") and r["experiment"] in e3_pooled:
        if f(r["encode3"]) is not None and f(r["encode3"]) > 0:  # a published 0 is a failed estimate
            e3_rep[(r["experiment"], r["unit"])] = int(round(f(r["encode3"])))

new, side = {}, []
for mid, m in meas.items():
    exp, arm = m["experiment"], mid.split(".")[-1]
    if exp not in e3_pooled or m.get("layer") != "uniform" or "histone" not in m["assay_class"]:
        continue
    if arm in RUN_ARMS_OWN:
        continue
    if m["unit"] == "pooled":
        v, kind = e3_pooled[exp], ("encode3_published_replicate_alone" if exp in ONE_REPLICATE
                                   else "encode3_published_pooled")
    else:
        unit = m["unit"].split(".")[0]
        v, kind = (e3_rep[(exp, unit)], "encode3_published_replicate") if (exp, unit) in e3_rep \
            else (e3_pooled[exp], "encode3_published_pooled_fallback")
    new[mid] = (v, kind)

# controls: recompute the documented mean with the new pooled base values
exp_fl = {}
for mid, r in ext.items():
    if r["unit"] == "pooled" and r["arm"] == "base" and "histone" in r["assay_class"]:
        exp_fl.setdefault(r["experiment"], int(r["extsize"]))
for mid, (v, kind) in new.items():
    if meas[mid]["unit"] == "pooled" and ext[mid]["arm"] == "base":
        exp_fl[meas[mid]["experiment"]] = v
for mid, r in ext.items():
    if r["source"] != "control_mean":
        continue
    users = r["detail"].split(":", 1)[1].strip().split(",")
    if not any(u in e3_pooled for u in users):
        continue
    v = int(round(sum(exp_fl[u] for u in users) / len(users)))
    if v != int(r["extsize"]):
        new[mid] = (v, "control_mean_encode3")

changed = {mid: (v, k) for mid, (v, k) in new.items() if v != int(ext[mid]["extsize"])}
for mid, (v, kind) in sorted(changed.items()):
    r = ext[mid]
    side.append({"measurement_id": mid, "experiment": r["experiment"], "unit": r["unit"],
                 "arm": r["arm"], "frag_len_estimated": v, "estimate_kind": kind,
                 "drop_reason": "", "extsize_before": r["extsize"],
                 "source_before": r["source"], "ratio_implied": round(v / int(r["extsize"]), 6)})

with open(OUT / "side_encode3.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(side[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(side)
with open(OUT / "ext_encode3.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, ext_cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in ext_rows:
        if r["measurement_id"] in changed:
            v, kind = changed[r["measurement_id"]]
            r = {**r, "extsize": str(v), "source": "side_table",
                 "detail": f"D260 {kind}; was {r['extsize']} ({r['source']})"}
        w.writerow(r)
(OUT / "recount.txt").write_text("".join(m + "\n" for m in sorted(changed)))
(OUT / "experiments.txt").write_text("".join(e + "\n" for e in sorted(e3_pooled)))
kinds = {}
for _, k in changed.values():
    kinds[k] = kinds.get(k, 0) + 1
unchanged_same = sum(1 for mid, (v, k) in new.items() if mid not in changed)
summary = {"experiments_affected": len(e3_pooled),
           "experiments_in_tables": len({meas[m]["experiment"] for m in new if m in meas}),
           "rows_changed": len(changed), "rows_already_equal": unchanged_same, "by_kind": kinds}
(OUT / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
print(json.dumps(summary, indent=1))
