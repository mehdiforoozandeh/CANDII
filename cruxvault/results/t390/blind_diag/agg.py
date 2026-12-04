import json,glob,statistics as st,sys
rows=[json.load(open(p)) for p in sorted(glob.glob(sys.argv[1]+"/*.json"))]
print("track  depthM  | OBS orig: nmse@f1 best_f nmse@best r@best | PRED orig: nmse@f1 r@f1 spear@f1 best_f nmse@best | mu/obs total")
agg={}
for d in rows:
    def g(src,tr): return [r for r in d["by"] if r["src"]==src and r["truth"]==tr]
    o=g("observed","orig"); p=g("pred","orig")
    if not o: continue
    ob=min(o,key=lambda r:r["nmse"]); pb=min(p,key=lambda r:r["nmse"])
    print("%s %5.0f | %6.2f %6.4g %5.2f %.3f | %6.2f %.3f %.3f %6.4g %5.2f | %.2f"%(d["track"],d["depth_reads"]/1e6,o[0]["nmse"],ob["frac"],ob["nmse"],ob["r"],p[0]["nmse"],p[0]["r"],p[0]["spear"],pb["frac"],pb["nmse"],d["totals"]["mu_all"]/d["totals"]["obs_all"]))
    for k,v in [("obs_r",ob["r"]),("pred_r",p[0]["r"]),("obs_bestdepth",ob["frac"]*d["depth_reads"]/1e6),("obs_nmse1",o[0]["nmse"]),("obs_nmsebest",ob["nmse"]),("pred_nmse1",p[0]["nmse"]),("pred_nmsebest",pb["nmse"]),("mu_over_obs",d["totals"]["mu_all"]/d["totals"]["obs_all"])]:
        agg.setdefault(k,[]).append(v)
print({k:round(st.median(v),3) for k,v in agg.items()}, "n=",len(agg["obs_r"]))
