"""gaze2 look 6: error of the model alone and of the neighbour ridge by genomic scale.
45 validation experiments, chr1 + chr8 + chr21 from bin 400,000 (the gaze cache columns), valid bins only.
Truth: pooled base counts (gaze cache). Model: mean of the 3 final train-only seeds' cores. Ridge: proto_render ridge3 'full'.
Transform: arcsinh of fold over the track mean (the first gaze's transform), on block sums of k bins.
Writes /scratch/mforooz/t434/gaze2/out/scale.json. Validation is read for diagnosis only; no blind row."""
import json, csv, sys, time
import numpy as np, h5py
G='/scratch/mforooz/t434/gaze/cache/'
CORE='/scratch/mforooz/t434/final/cores/final_mm_nd_trainonly/seed%d/val/%s.h5'
RIDGE='/scratch/mforooz/t434/proto/render/ridge3/pred/%s/counts/%s.h5'
CH=(('chr1',0),('chr8',0),('chr21',400000))
KS=(1,8,40,200,1000,4000)
idx=list(csv.DictReader(open(G+'base.index.tsv'),delimiter='\t'))
base=np.load(G+'base.npy',mmap_mode='r'); pr1=np.load(G+'pr1.npy',mmap_mode='r'); pr2=np.load(G+'pr2.npy',mmap_mode='r')
valid=np.load(G+'valid.npy').astype(bool); ctl=np.load(G+'ctl_mean_fold.npy')
def cat(f,g): return np.concatenate([f[g][c][o:] for c,o in CH]).astype(np.float64)
def pool(x,k):
    n=(x.size//k)*k
    s=(x[:n]*valid[:n]).reshape(-1,k).sum(1); ok=valid[:n].reshape(-1,k).mean(1)>=0.5
    return s[ok]
def tr(s): return np.arcsinh(s/s.mean())
def pear(a,b):
    a=a-a.mean(); b=b-b.mean(); return float(a@b/np.sqrt((a@a)*(b@b)+1e-30))
def resid(t,p):
    pc=p-p.mean(); b=(pc@(t-t.mean()))/(pc@pc+1e-30); return (t-t.mean())-b*pc, float(b)
out=[]; t0=time.time()
rows=[(i,r) for i,r in enumerate(idx) if r['in_eic']=='val' and r['assay_class']!='control']
if len(sys.argv)>1: rows=rows[:int(sys.argv[1])]
for i,r in rows:
    tk=r['eic_track']
    try:
        m=sum(cat(h5py.File(CORE%(s,tk),'r'),'v') for s in (0,1,2))/3
        q=cat(h5py.File(RIDGE%('full',tk),'r'),'mu'); q2=cat(h5py.File(RIDGE%('same_cell_average',tk),'r'),'mu')
    except Exception as e:
        print('skip',tk,repr(e)[:100]); continue
    y=np.asarray(base[i],np.float64); a=np.asarray(pr1[i],np.float64); b=np.asarray(pr2[i],np.float64)
    rec=dict(track=tk,cell=r['cell'],assay=r['assay'],cls=r['assay_class'],scales={})
    for k in KS:
        ty,tm,tq,tq2,ta,tb=(tr(pool(x,k)) for x in (y,m,q,q2,a,b))
        rm,bm=resid(ty,tm); rq,bq=resid(ty,tq)
        d=dict(r_model=pear(ty,tm),r_ridge=pear(ty,tq),r_ridge_nf=pear(ty,tq2),r_model_ridge=pear(tm,tq),r_halves=pear(ta,tb),
               var_truth=float(ty.var()),var_res_model=float(rm.var()),var_res_ridge=float(rq.var()),var_half_diff=float((ta-tb).var()),
               corr_res_model_ridge=pear(rm,rq),slope_model=bm,slope_ridge=bq,n=int(ty.size))
        # partial: does the ridge explain the model's residual, and the reverse
        d['r2_gain_ridge_over_model']=float(pear(rm,tq-tq.mean())**2*rm.var()/ty.var()) if False else None
        X=np.stack([tm-tm.mean(),tq-tq.mean()],1); coef,res,_,_=np.linalg.lstsq(X,ty-ty.mean(),rcond=None)
        d['r2_both']=float(1-((ty-ty.mean()-X@coef)**2).mean()/ty.var())
        rec['scales'][k]=d
    # 25 bp strata by control fold (copy number / mappability proxy)
    v=valid; ty=tr(y[v]); tm=tr(m[v]); tq=tr(q[v]); c=ctl[v]
    rm,_=resid(ty,tm); rq,_=resid(ty,tq)
    st={}
    for name,mask in (('ctl<0.5',c<0.5),('ctl 0.5-1.5',(c>=0.5)&(c<1.5)),('ctl 1.5-3',(c>=1.5)&(c<3)),('ctl>3',c>=3)):
        st[name]=dict(share_bins=float(mask.mean()),share_sqres_model=float((rm[mask]**2).sum()/(rm**2).sum()),share_sqres_ridge=float((rq[mask]**2).sum()/(rq**2).sum()),mean_res_model=float(rm[mask].mean()) if mask.any() else None,mean_res_ridge=float(rq[mask].mean()) if mask.any() else None)
    rec['ctl_strata']=st
    out.append(rec); print(tk,r['assay'],round(time.time()-t0),'s',{k:(round(rec['scales'][k]['r_model'],3),round(rec['scales'][k]['r_ridge'],3)) for k in KS},flush=True)
import os; os.makedirs('/scratch/mforooz/t434/gaze2/out',exist_ok=True)
json.dump(out,open('/scratch/mforooz/t434/gaze2/out/scale.json','w'))
