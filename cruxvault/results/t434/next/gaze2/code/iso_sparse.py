# gaze2 look 14: thinned-input validation (t406, cruxvault/results/t406/sparse/sparse_vs_dense_val.tsv) against the isolation of the target cell type
import csv, json, statistics as st, math, sys
iso=json.load(open('cellsim.json'))['iso']
rows=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
av={r['track']:r for r in csv.DictReader(open('avail.tsv'),delimiter='\t')}
R=[dict(r,cell=r['track'][:3],assay=av[r['track']]['assay']) for r in rows if r['track'] in av and r['track'][:3] in iso and av[r['track']]['assay']!='DNase-seq']
print('thinned validation tracks with a DNase-seq track of the cell:',len(R),'cells',len(set(r['cell'] for r in R)))
def sp(x,y):
    rk=lambda v:[sorted(v).index(a) for a in v]; a,b=rk(x),rk(y); ma,mb=st.mean(a),st.mean(b)
    return sum((i-ma)*(j-mb) for i,j in zip(a,b))/math.sqrt(sum((i-ma)**2 for i in a)*sum((j-mb)**2 for j in b))
for key in ('gwcorr_dense','gwcorr_sparse','delta'):
    print(key,'spearman with nearest-cell DNase r:',round(sp([iso[r['cell']] for r in R],[float(r[key]) for r in R]),3))
by={}
for r in R: by.setdefault(r['assay'],[]).append(r)
for key in ('gwcorr_dense','gwcorr_sparse','delta'):
    xs=[];ys=[]
    for a,S in by.items():
        if len(S)<2: continue
        mx=st.mean(iso[r['cell']] for r in S); my=st.mean(float(r[key]) for r in S)
        xs+=[iso[r['cell']]-mx for r in S]; ys+=[float(r[key])-my for r in S]
    pr=sum(a*b for a,b in zip(xs,ys))/math.sqrt(sum(a*a for a in xs)*sum(b*b for b in ys)); sl=sum(a*b for a,b in zip(xs,ys))/sum(a*a for a in xs)
    # permutation p (within-assay shuffles of x), two-sided
    import random; random.seed(0); cnt=0; N=20000
    groups=[]; 
    for a,S in by.items():
        if len(S)>=2: groups.append(len(S))
    for _ in range(N):
        xp=[]; i=0
        for g in groups:
            seg=xs[i:i+g]; random.shuffle(seg); xp+=seg; i+=g
        if abs(sum(a*b for a,b in zip(xp,ys)))>=abs(sum(a*b for a,b in zip(xs,ys))): cnt+=1
    print(key,'within-assay centred: n',len(xs),'pearson',round(pr,3),'slope',round(sl,3),'permutation p',round(cnt/N,4))
lo=[r for r in R if iso[r['cell']]<0.75]; hi=[r for r in R if iso[r['cell']]>=0.75]
for n,S in (('nearest-cell r < 0.75',lo),('>= 0.75',hi)): print(n,len(S),'median gwcorr dense',round(st.median(float(r['gwcorr_dense']) for r in S),3),'sparse',round(st.median(float(r['gwcorr_sparse']) for r in S),3),'median delta',round(st.median(float(r['delta']) for r in S),4))
