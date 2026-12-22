# gaze2 look 5: regression slope of truth on rendered prediction, per source; and squared error after the best affine map
import csv, gzip, sys, math, collections, statistics as st
rows=[r for r in csv.DictReader(gzip.open(sys.argv[1],'rt'),delimiter='\t') if r['ceiling']=='']
def S(r):
    n=float(r['n']); sx,sy,sxx,syy,sxy=(float(r[k]) for k in ('sx','sy','sxx','syy','sxy'))
    cov=sxy-sx*sy/n; vx=sxx-sx*sx/n; vy=syy-sy*sy/n
    return dict(r=cov/math.sqrt(vx*vy), mse=(sxx-2*sxy+syy)/n, vy=vy/n, slope=cov/vx, mx=sx/n,my=sy/n, top=float(r['x_top'])/float(r['y_top']))
T=collections.defaultdict(dict)
for r in rows: T[(r['source'],r['blend'])][r['track']]=(S(r),r['assay_class'])
ref=T[('ens','ridge5')]
for key in [('seed0','none'),('seed1','none'),('seed2','none'),('ens','none'),('ens','ridge5'),('ens','ridge5_only'),('ens','nf_only'),('ens','avg_only'),('ens','nf'),('ens','avg')]:
    if key not in T: print(key,'absent'); continue
    d=T[key]
    for cls in ('all','narrow_histone','broad_histone','accessibility_dnase'):
        tr=[t for t in d if t in ref and (cls=='all' or d[t][1]==cls)]
        g=lambda f: round(st.mean(f(d[t][0],ref[t][0]) for t in tr),4)
        med=lambda f: round(st.median(f(d[t][0],ref[t][0]) for t in tr),3)
        print(f"{key[0]:6s}{key[1]:12s}{cls:20s} n={len(tr):2d} r={g(lambda a,b:a['r'])} slope mean={g(lambda a,b:a['slope'])} median={med(lambda a,b:a['slope'])} top1%ratio median={med(lambda a,b:a['top'])} mean ratio pred/truth={med(lambda a,b:a['mx']/a['my'])} lmse_vs_blend={g(lambda a,b:math.log(a['mse']/b['mse']))} lmse_after_affine_vs_blend={g(lambda a,b:math.log((1-a['r']**2)*a['vy']/b['mse']))} FVE={g(lambda a,b:1-a['mse']/a['vy'])}")
d=T[('ens','none')]
print('n slope>1.2:',sum(v[0]['slope']>1.2 for v in d.values()),' n slope<0.8:',sum(v[0]['slope']<0.8 for v in d.values()),'of',len(d))
