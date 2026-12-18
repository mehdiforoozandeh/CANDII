import csv, json, collections, os
T="/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M"; EV="/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json"
print("tables exist", os.path.isdir(T), sorted(os.listdir(T)) if os.path.isdir(T) else "", "evalset exists", os.path.isfile(EV))
rd=lambda p: list(csv.DictReader(open(p,encoding="utf-8"),delimiter="\t"))
rows=rd(f"{T}/measurements.tsv")
bl=[r for r in rows if r["in_eic"]=="blind"]
isb=lambda r:(r.get("arm_knob") or "").strip() in ("","base")
tracks=collections.defaultdict(list)
for r in bl: tracks[(r["cell"],r["assay"],r.get("eic_track",""))].append(r)
base={(r["cell"],r["assay"]) for r in bl if isb(r)}
nob={k:v for k,v in tracks.items() if (k[0],k[1]) not in base}
print("blind rows",len(bl),"blind tracks",len(tracks),"with a base view",len(base),"without",len(nob))
for k,v in sorted(nob.items()): print("   NO BASE",k,sorted({(x["arm_knob"],x["unit"],x["layer"]) for x in v}))
print("assays of blind tracks", dict(collections.Counter(k[1] for k in tracks)))
if os.path.isfile(f"{T}/missing.tsv"):
    ms=rd(f"{T}/missing.tsv"); eb={r["experiment"] for r in bl}
    hit=sorted(m["measurement_id"] for m in ms if m["experiment"] in eb)
    print("missing.tsv rows",len(ms),"; rows of experiments that have a blind row:",len(hit),hit[:40])
else: print("no missing.tsv in the blind tables")
if os.path.isfile(EV):
    ev=json.load(open(EV)); it=[t for t in ev["imputation_targets"] if t["split"]=="blind" and t.get("regime","leave_one_assay_out")=="leave_one_assay_out"]
    by={r["measurement_id"]:r for r in rows}
    print("evalset blind leave-one-assay-out targets",len(it),"distinct (cell, assay)",len({(t["cell"],t["assay"]) for t in it}))
    print("targets by assay", dict(collections.Counter(t["assay"] for t in it)))
    print("targets with no inputs", [(t["cell"],t["assay"]) for t in it if not t["inputs"]])
    print("targets whose row is not a base view", [(t["cell"],t["assay"],by[t["target"]]["arm_knob"]) for t in it if t["target"] in by and not isb(by[t["target"]])])
