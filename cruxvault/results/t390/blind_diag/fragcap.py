import json,glob,math,statistics as st,csv,sys
O="/scratch/mforooz/eicx/val/depth_rule"
M={r["measurement_id"]:r for r in csv.DictReader(open(sys.argv[1]),delimiter="\t")}
cov={r["track"]:r for r in csv.DictReader(open("/scratch/mforooz/eicx/val/train_cov.tsv"),delimiter="\t")}
T=[json.load(open(p)) for p in sorted(glob.glob(f"{O}/train/depth/*.json"))]
T=[d for d in T if d["route"]=="chip"]
def nm(d,f):
    r=min(d["by_frac"],key=lambda r:abs(math.log(r["frac"])-math.log(f))); return r["nmse"]
rt={}
for d in T:
    m=M.get(cov[d["track"]]["measurement_id"],{}); rt[d["track"]]=(m.get("run_type","?"),float(m.get("depth_fragments") or d["depth_reads"]))
print("run types:",{k:sum(1 for v in rt.values() if v[0]==k) for k in set(v[0] for v in rt.values())})
for D in [10e6,12.5e6,15e6,20e6,25e6,30e6,40e6,1e12]:
    v=[nm(d,min(1,D/rt[d["track"]][1])) for d in T]
    pe=[nm(d,min(1,D/rt[d["track"]][1])) for d in T if rt[d["track"]][0]!="single-ended"]
    print("frag cap %6.1fM: train mean nMSE %.4f median %.4f | non-SE n=%d mean %.4f"%(D/1e6,st.mean(v),st.median(v),len(pe),st.mean(pe) if pe else float("nan")))
bd=[d["best_frac"]*rt[d["track"]][1] for d in T]
print("best fragments: median %.1fM"%(st.median(bd)/1e6))
bdpe=[d["best_frac"]*rt[d["track"]][1] for d in T if rt[d["track"]][0]!="single-ended"]
print("best fragments non-SE: n %d median %.1fM"%(len(bdpe),st.median(bdpe)/1e6 if bdpe else float('nan')))
