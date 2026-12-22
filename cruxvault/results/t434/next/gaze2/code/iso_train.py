"""gaze2 look 15: accuracy of hidden-library predictions of TRAINING experiments against the isolation of their cell type.
Cores: proto/render/cores_train (final train-only models; the library is hidden from the inputs but was a training target,
so this is an in-sample check of the dependence, not of the level). Count space, 1 kb blocks, chr1 + chr8 + chr21."""
import csv, glob, os, json, sys
import numpy as np, h5py
G='/scratch/mforooz/t434/gaze/cache/'; CT='/scratch/mforooz/t434/proto/render/cores_train/final_mm_nd_trainonly/seed%d/train/'
CH=(('chr1',0),('chr8',0),('chr21',400000))
idx=list(csv.DictReader(open(G+'base.index.tsv'),delimiter='\t')); base=np.load(G+'base.npy',mmap_mode='r'); valid=np.load(G+'valid.npy').astype(bool)
row={r['eic_track']:i for i,r in enumerate(idx) if r['in_eic']=='train' and r['eic_track']}
def pool(x,k):
    n=(x.size//k)*k; s=(x[:n]*valid[:n]).reshape(-1,k).sum(1); ok=valid[:n].reshape(-1,k).mean(1)>=0.5; return s[ok]
tr=lambda s: np.arcsinh(s/s.mean())
out=[]
for f in sorted(glob.glob(CT%0+'*.h5')):
    tk=os.path.basename(f)[:-3]
    if tk not in row: continue
    try:
        ms=[]
        for s in (0,1,2):
            p=CT%s+tk+'.h5'
            if os.path.exists(p):
                h=h5py.File(p,'r'); ms.append(np.concatenate([h['v'][c][o:] for c,o in CH]).astype(np.float64))
        m=sum(ms)/len(ms)
    except Exception as e:
        print('skip',tk,repr(e)[:80]); continue
    i=row[tk]; y=np.asarray(base[i],np.float64); r=idx[i]
    d=dict(track=tk,cell=r['cell'],assay=r['assay'],cls=r['assay_class'],run=r['run_type'],n_seeds=len(ms))
    for k in (1,40,1000):
        a,b=tr(pool(y,k)),tr(pool(m,k)); d['r_%d'%k]=float(np.corrcoef(a,b)[0,1])
    out.append(d); print(tk,r['assay'],round(d['r_40'],3),flush=True)
json.dump(out,open('/scratch/mforooz/t434/gaze2/out/iso_train.json','w'))
