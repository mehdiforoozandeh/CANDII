"""gaze2 look 10b (attack on look 10): is the isolation of the blind cell types an effect of DNase-seq track quality or protocol?
Split-half reliability of each training DNase-seq track at 1 kb on chr8, its run type, lab and depth, and the
correlation to the nearest other cell after division by sqrt(reliability_i * reliability_j)."""
import csv, statistics as st, sys
import numpy as np
G='/scratch/mforooz/t434/gaze/cache/'
idx=list(csv.DictReader(open(G+'base.index.tsv'),delimiter='\t'))
B={g:np.load(G+g+'.npy',mmap_mode='r') for g in ('base','pr1','pr2')}; valid=np.load(G+'valid.npy').astype(bool)
s0,s1=9958256,15763801; v=valid[s0:s1]; k=40; n=(v.size//k)*k; ok=v[:n].reshape(-1,k).mean(1)>=0.5
def blk(g,i):
    x=np.asarray(B[g][i,s0:s1][:n],np.float64)*v[:n]; b=x.reshape(-1,k).sum(1)[ok]; return np.arcsinh(b/max(b.mean(),1e-9))
d={}; meta={}
for i,r in enumerate(idx):
    if r['assay']=='DNase-seq' and r['in_eic']=='train' and r['cell'] not in d:
        d[r['cell']]=blk('base',i); rel=float(np.corrcoef(blk('pr1',i),blk('pr2',i))[0,1]); rel=2*rel/(1+rel)
        meta[r['cell']]=(rel,r['run_type'],r['lab'][:10],round(float(r['depth_reads'])/1e6))
cells=sorted(d); M=np.corrcoef(np.stack([d[c] for c in cells])); rel=np.array([meta[c][0] for c in cells])
D=M/np.sqrt(np.outer(rel,rel)); np.fill_diagonal(M,-1); np.fill_diagonal(D,-1)
blind=set(sys.argv[1].split(',')); val=set(sys.argv[2].split(','))
for name,S in (('blind',blind),('val',val),('other',set(cells)-blind-val)):
    I=[i for i,c in enumerate(cells) if c in S]
    print(name,len(I),'reliability med',round(st.median(rel[I]),3),'raw max r med',round(st.median(M[I].max(1)),3),'disattenuated max r med',round(st.median(D[I].max(1)),3),
          'run types',sorted(set(meta[cells[i]][1] for i in I)),'labs',sorted(set(meta[cells[i]][2] for i in I)))
    for i in I: print('   ',cells[i],meta[cells[i]],'max r',round(M[i].max(),3),'to',cells[int(M[i].argmax())],'disatt',round(D[i].max(),3))
# permutation-free test across cells: Mann-Whitney U of disattenuated max r, blind vs val
a=[D[i].max() for i,c in enumerate(cells) if c in blind]; b=[D[i].max() for i,c in enumerate(cells) if c in val]
U=sum((x<y)+0.5*(x==y) for x in a for y in b); print('blind<val pairs share',round(U/(len(a)*len(b)),3),'n',len(a),len(b))
