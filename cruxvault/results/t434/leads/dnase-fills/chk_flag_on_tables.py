import csv, json, sys, importlib.util, collections
S="/scratch/mforooz/t434/leads/dnase-fills"
spec=importlib.util.spec_from_file_location("ev_flag", f"{S}/evalset_with_flag.py"); E=importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
O="/project/def-maxwl/mforooz/ONION/tables"
plus=json.load(open(f"{S}/evalset_plus2.json"))
rows=E.read_tsv(f"{O}/eic_v1_3/measurements.tsv")
second=E.second_experiment_ids(__import__("pathlib").Path(f"{O}/eic_v1_3"))
rows=[r for r in rows if r["measurement_id"] not in second]
d=E.imputation_targets(rows,("val",)); f=E.imputation_targets(rows,("val",),se_fallback=True)
print("val default", len(d), "with flag", len(f), "default == first 63 of plus2:", d==plus["imputation_targets"][:len(d)])
new=[t for t in f if t not in d]; print("added", [t["target"] for t in new], "same items as plus2:", sorted(new,key=lambda t:t["target"])==sorted(plus["imputation_targets"][len(d):],key=lambda t:t["target"]))
for v in ("eic_v1_3","eic_v1_3_1","eic_v1_3_2"):
    rows=E.read_tsv(f"{O}/{v}/measurements.tsv")
    bl=[r for r in rows if r["in_eic"]=="blind"]
    tracks=collections.defaultdict(list)
    for r in bl: tracks[(r["cell"],r["assay"],r.get("eic_track",""))].append(r)
    base=E.base_views(rows,("blind",))
    nob={k:v2 for k,v2 in tracks.items() if (k[0],k[1]) not in base}
    print(v,"blind rows",len(bl),"blind tracks",len(tracks),"with base view",len(base),"without",len(nob))
    for k,v2 in sorted(nob.items()): print("   ",k,sorted({(x["arm_knob"],x["unit"],x["layer"]) for x in v2}))
    fb=E.se_fallback_views(rows,("blind",),base); print("    se fallback would add",len(fb))
    try:
        ms=E.read_tsv(f"{O}/{v}/missing.tsv"); ids={r["measurement_id"] for r in rows}
        exp_blind={r["experiment"] for r in bl}
        mb=[m for m in ms if m["measurement_id"].endswith(".base") and "pooled" in m["measurement_id"]]
        print("    missing.tsv pooled base rows:",len(mb),"; of experiments with a blind row:",sorted(m["measurement_id"] for m in mb if m["experiment"] in exp_blind))
    except Exception as e: print("    missing.tsv:",e)
