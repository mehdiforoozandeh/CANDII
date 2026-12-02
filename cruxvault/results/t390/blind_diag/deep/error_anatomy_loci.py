import glob,sys,collections,os
S=sys.argv[1]; board=sys.argv[2]; W=int(sys.argv[3]) if len(sys.argv)>3 else 10000
over=collections.defaultdict(set); under=collections.defaultdict(set); info=collections.defaultdict(list)
for f in sorted(glob.glob(f"{S}/*/{board}_*_toperr.tsv")):
    exp=os.path.basename(f).split('_')[1]
    for i,l in enumerate(open(f)):
        if i==0: continue
        c,s,p,t,e=l.split(); s=int(s); p=float(p); t=float(t)
        key=(c,s//W*W)
        (over if p>t else under)[key].add(exp); info[key].append((exp,p,t))
nexp=len(glob.glob(f"{S}/*/{board}_*_toperr.tsv"))
print(board,"experiments",nexp)
for name,d in (("OVER (pred>truth)",over),("UNDER (pred<truth)",under)):
    top=sorted(d.items(),key=lambda kv:-len(kv[1]))[:15]
    print("==",name)
    for k,v in top:
        if len(v)<2: break
        ps=[x for x in info[k] if (x[1]>x[2])==(name.startswith("OVER"))]
        mp=max(x[1] for x in ps); mt=max(x[2] for x in ps)
        print(f"{k[0]}:{k[1]}-{k[1]+W}", len(v), ",".join(sorted(v)), f"max pred {mp:.3g} max truth {mt:.3g}")
# share of over vs under among top-2000 bins per exp
for f in sorted(glob.glob(f"{S}/*/{board}_*_toperr.tsv")):
    L=[l.split() for l in open(f)][1:]
    o=sum(float(x[2])>float(x[3]) for x in L); se_o=sum(float(x[4]) for x in L if float(x[2])>float(x[3])); se=sum(float(x[4]) for x in L)
    print(os.path.basename(f), "over bins",o,"of",len(L),"over SSE frac %.2f"%(se_o/se))
