# gaze2 look 11: on validation, does accuracy fall with the isolation of the target cell type? (isolation = 1 - max DNase r to another cell)
import json, csv, sys, statistics as st, math
iso=json.load(open(sys.argv[1]))['iso']
gap={r['track']:r for r in csv.DictReader(open('rows_gap.tsv'),delimiter='\t')}
CORE={'H3K4me3','H3K4me1','H3K27ac','H3K27me3','H3K9me3','H3K36me3'}
def sp(x,y):
    rk=lambda v:[sorted(v).index(a) for a in v]; a,b=rk(x),rk(y); ma,mb=st.mean(a),st.mean(b)
    return sum((i-ma)*(j-mb) for i,j in zip(a,b))/math.sqrt(sum((i-ma)**2 for i in a)*sum((j-mb)**2 for j in b))
R=[r for r in gap.values() if r['cell'] in iso and r['assay']!='DNase-seq']
print('validation histone targets in a cell with a DNase-seq track:',len(R))
# remove the assay effect: deviation of r from the assay mean needs replicates; use within-assay ranks only for assays with 3 targets
for key in ('r_model','r_ridge','r_blend'):
    x=[iso[r['cell']] for r in R]; y=[float(r[key]) for r in R]
    print(key,'spearman with max DNase r to another cell, all',round(sp(x,y),3),'| core marks only',round(sp([iso[r['cell']] for r in R if r['assay'] in CORE],[float(r[key]) for r in R if r['assay'] in CORE]),3),'n core',sum(r['assay'] in CORE for r in R))
# within-assay centred
by={}
for r in R: by.setdefault(r['assay'],[]).append(r)
for key in ('r_model','r_blend'):
    xs=[];ys=[]
    for a,S in by.items():
        if len(S)<2: continue
        mx=st.mean(iso[r['cell']] for r in S); my=st.mean(float(r[key]) for r in S)
        xs+=[iso[r['cell']]-mx for r in S]; ys+=[float(r[key])-my for r in S]
    n=len(xs); pr=sum(a*b for a,b in zip(xs,ys))/math.sqrt(sum(a*a for a in xs)*sum(b*b for b in ys)); slope=sum(a*b for a,b in zip(xs,ys))/sum(a*a for a in xs)
    print(key,'within-assay centred: n',n,'pearson',round(pr,3),'slope (r per unit of DNase similarity)',round(slope,3))
lo=[r for r in R if iso[r['cell']]<0.75]; hi=[r for r in R if iso[r['cell']]>=0.75]
for name,S in (('isolated cells (max DNase r < 0.75)',lo),('cells with a close relative (>= 0.75)',hi)):
    print(name,'n',len(S),'cells',sorted(set(r['cell'] for r in S)),'r_model',round(st.mean(float(r['r_model']) for r in S),3),'r_blend',round(st.mean(float(r['r_blend']) for r in S),3),'blend-model',round(st.mean(float(r['r_blend'])-float(r['r_model']) for r in S),4))
