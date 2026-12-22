"""gaze2 look 12: what is the coarse-scale error of the model alone made of?
Per validation experiment: residual of truth on the model (and on the ridge) in arcsinh fold of block sums at 25 kb and 100 kb.
(a) correlation of the residual with the experiment's own control at the same scale (copy number / background proxy), and the
    R2 gain when the control is added to the model's prediction in a 2-term least-squares fit;
(b) correlation of residuals between experiments: same cell, other assay / same assay, other cell / neither.
Same data and transform as scale.py. Writes out/scale2.json."""
import json, csv, itertools, statistics as st
import numpy as np, h5py
G='/scratch/mforooz/t434/gaze/cache/'
CORE='/scratch/mforooz/t434/final/cores/final_mm_nd_trainonly/seed%d/val/%s.h5'
RIDGE='/scratch/mforooz/t434/proto/render/ridge3/pred/full/counts/%s.h5'
CH=(('chr1',0),('chr8',0),('chr21',400000)); KS=(200,1000,4000)
idx=list(csv.DictReader(open(G+'base.index.tsv'),delimiter='\t')); row={r['measurement_id']:i for i,r in enumerate(idx)}
base=np.load(G+'base.npy',mmap_mode='r'); valid=np.load(G+'valid.npy').astype(bool)
def cat(f,g): return np.concatenate([f[g][c][o:] for c,o in CH]).astype(np.float64)
def pool(x,k):
    n=(x.size//k)*k; s=(x[:n]*valid[:n]).reshape(-1,k).sum(1); ok=valid[:n].reshape(-1,k).mean(1)>=0.5; return s[ok]
tr=lambda s: np.arcsinh(s/s.mean())
def pear(a,b):
    a=a-a.mean(); b=b-b.mean(); return float(a@b/np.sqrt((a@a)*(b@b)+1e-30))
def resid(t,p):
    pc=p-p.mean(); b=(pc@(t-t.mean()))/(pc@pc+1e-30); return (t-t.mean())-b*pc
def r2(t,*ps):
    X=np.stack([p-p.mean() for p in ps],1); c=np.linalg.lstsq(X,t-t.mean(),rcond=None)[0]; return float(1-((t-t.mean()-X@c)**2).mean()/t.var())
R={k:{} for k in KS}; out=[]; meta={}
for i,r in enumerate(idx):
    if r['in_eic']!='val' or r['assay_class']=='control': continue
    tk=r['eic_track']
    try:
        m=sum(cat(h5py.File(CORE%(s,tk),'r'),'v') for s in (0,1,2))/3; q=cat(h5py.File(RIDGE%tk,'r'),'mu')
    except Exception as e: continue
    y=np.asarray(base[i],np.float64); ci=row.get(r['control_measurement_id']); c=np.asarray(base[ci],np.float64) if ci is not None else None
    rec=dict(track=tk,cell=r['cell'],assay=r['assay'],cls=r['assay_class'],has_control=c is not None,k={})
    for k in KS:
        ty,tm,tq=tr(pool(y,k)),tr(pool(m,k)),tr(pool(q,k)); rm=resid(ty,tm); rq=resid(ty,tq); R[k][tk]=(rm/rm.std(),rq/rq.std())
        d=dict(r2_model=r2(ty,tm),r2_ridge=r2(ty,tq))
        if c is not None:
            tc=tr(pool(c,k)); d.update(corr_res_model_control=pear(rm,tc),corr_res_ridge_control=pear(rq,tc),corr_truth_control=pear(ty,tc),corr_model_control=pear(tm,tc),r2_model_plus_control=r2(ty,tm,tc),r2_ridge_plus_control=r2(ty,tq,tc))
        rec['k'][k]=d
    out.append(rec); meta[tk]=(r['cell'],r['assay']); print(tk,flush=True)
pairs={k:{} for k in KS}
for k in KS:
    g={'same cell, other assay':[],'same assay, other cell':[],'other cell, other assay':[]}; gq={n:[] for n in g}
    for a,b in itertools.combinations(sorted(R[k]),2):
        name='same cell, other assay' if meta[a][0]==meta[b][0] else ('same assay, other cell' if meta[a][1]==meta[b][1] else 'other cell, other assay')
        n=R[k][a][0].size; g[name].append(float(R[k][a][0]@R[k][b][0]/n)); gq[name].append(float(R[k][a][1]@R[k][b][1]/n))
    pairs[k]={n:dict(n_pairs=len(v),model_mean=st.mean(v),model_median=st.median(v),model_q25=sorted(v)[len(v)//4],model_q75=sorted(v)[3*len(v)//4],ridge_mean=st.mean(gq[n])) for n,v in g.items() if v}
json.dump(dict(rows=out,pairs=pairs),open('/scratch/mforooz/t434/gaze2/out/scale2.json','w')); print(json.dumps(pairs,indent=0))
