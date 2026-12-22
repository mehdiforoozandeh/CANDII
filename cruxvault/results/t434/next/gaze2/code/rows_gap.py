# gaze2 look 4: per-experiment gap, model alone vs neighbour ridge alone vs blend, against availability
# input: rows_val.tsv.gz of origin/exp/t434-proto-render (sums per experiment), 45 validation experiments, chr1+chr8+chr21
import csv, gzip, sys, math, collections, statistics as st, json
rows=list(csv.DictReader(gzip.open(sys.argv[1],'rt'),delimiter='\t'))
print(collections.Counter((r['source'],r['blend'],r['ceiling']) for r in rows).most_common(40))
def stats(r,sfx=''):
    n=float(r['n' if not sfx else 'nt']); f=lambda k: float(r[k+sfx])
    sx,sy,sxx,syy,sxy=f('sx'),f('sy'),f('sxx'),f('syy'),f('sxy')
    cov=sxy-sx*sy/n; vx=sxx-sx*sx/n; vy=syy-sy*sy/n
    return dict(r=cov/math.sqrt(vx*vy), mse=(sxx-2*sxy+syy)/n, vy=vy/n, slope=cov/vx, mx=sx/n, my=sy/n)
T={}
for r in rows:
    if r['ceiling']!='' : continue
    T.setdefault(r['track'],{})[(r['source'],r['blend'])]=r
# availability from meta
avail=json.load(open(sys.argv[2])) if len(sys.argv)>2 else {}
out=[]
for t,d in sorted(T.items()):
    if ('ens','none') not in d or ('ens','ridge5') not in d: continue
    m=stats(d[('ens','none')]); b=stats(d[('ens','ridge5')]); o=stats(d[('ens','ridge5_only')]) if ('ens','ridge5_only') in d else None
    mt=stats(d[('ens','none')],'_t'); 
    r0=d[('ens','none')]
    rec=dict(track=t,cell=r0['cell'],assay=r0['assay'],cls=r0['assay_class'],run=r0['run_type'],tags=float(r0['tags']),avg_n=r0['avg_n'],
        r_model=m['r'],r_blend=b['r'],r_ridge=o['r'] if o else float('nan'),
        lmse_model_vs_blend=math.log(m['mse']/b['mse']), lmse_ridge_vs_blend=math.log(o['mse']/b['mse']) if o else float('nan'),
        slope_model=m['slope'], top_ratio=float(r0['x_top'])/float(r0['y_top']), fve_model=1-m['mse']/m['vy'], fve_blend=1-b['mse']/b['vy'],
        mse_top_share=(float(r0['sxx_t'])-2*float(r0['sxy_t'])+float(r0['syy_t']))/(float(r0['sxx'])-2*float(r0['sxy'])+float(r0['syy'])))
    out.append(rec)
w=csv.DictWriter(open('rows_gap.tsv','w'),fieldnames=list(out[0]),delimiter='\t'); w.writeheader()
for r in out: w.writerow({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()})
def summ(name,S):
    if not S: return
    g=lambda k: round(st.mean(r[k] for r in S if r[k]==r[k]),4)
    print(f"{name:34s} n={len(S):2d} r_model={g('r_model')} r_ridge={g('r_ridge')} r_blend={g('r_blend')} lmse(model/blend)={g('lmse_model_vs_blend')} lmse(ridge/blend)={g('lmse_ridge_vs_blend')} slope_model={g('slope_model')} top_ratio={g('top_ratio')} top1%_mse_share={g('mse_top_share')}")
summ('all',out)
for c in sorted(set(r['cls'] for r in out)): summ(c,[r for r in out if r['cls']==c])
for a,n in collections.Counter(r['assay'] for r in out).most_common(): summ(a,[r for r in out if r['assay']==a])
# avg_n = number of training cells with the assay
for lo,hi in ((0,6),(6,12),(12,25),(25,99)): summ(f'train cells with assay {lo}-{hi}',[r for r in out if r['avg_n'] and lo<=float(r['avg_n'])<hi])
# rank correlation helper
def spearman(x,y):
    rk=lambda v:[sorted(v).index(a) for a in v]
    a,b=rk(x),rk(y); ma,mb=st.mean(a),st.mean(b)
    return sum((i-ma)*(j-mb) for i,j in zip(a,b))/math.sqrt(sum((i-ma)**2 for i in a)*sum((j-mb)**2 for j in b))
gap=[r['r_blend']-r['r_model'] for r in out]
for k in ('avg_n','tags','slope_model','top_ratio','r_model'):
    v=[float(r[k]) if r[k]!='' else 0 for r in out]; print('spearman(gap r_blend-r_model,',k,')=',round(spearman(gap,v),3))
print('experiments where model alone beats blend on mse:',sum(r['lmse_model_vs_blend']<0 for r in out),'of',len(out))
print('experiments where ridge alone beats model alone on r:',sum(r['r_ridge']>r['r_model'] for r in out))
