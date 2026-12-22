"""gaze2 look 10: are the blind cell types further from the training cell types than the validation cell types are?
Uses only TRAINING/VALIDATION-role DNase-seq tracks (the gaze cache holds no blind row) and blind METADATA (cell, assay).
DNase-seq, chr8, 1 kb blocks, arcsinh fold; correlation between cell types.
For each scored target (cell c, assay a): over the training cells j that hold both DNase-seq and assay a,
the largest and the mean DNase correlation with c, and the count of such cells."""
import csv, collections, statistics as st, json, sys
import numpy as np
G='/scratch/mforooz/t434/gaze/cache/'
idx=list(csv.DictReader(open(G+'base.index.tsv'),delimiter='\t'))
base=np.load(G+'base.npy',mmap_mode='r'); valid=np.load(G+'valid.npy').astype(bool)
s0,s1=9958256,15763801; v=valid[s0:s1]; k=40; n=(v.size//k)*k; ok=v[:n].reshape(-1,k).mean(1)>=0.5
dn={}
for i,r in enumerate(idx):
    if r['assay']=='DNase-seq' and r['in_eic']=='train' and r['cell'] not in dn:
        x=np.asarray(base[i,s0:s1][:n],np.float64)*v[:n]; b=x.reshape(-1,k).sum(1)[ok]; dn[r['cell']]=np.arcsinh(b/b.mean())
cells=sorted(dn); M=np.corrcoef(np.stack([dn[c] for c in cells])); ci={c:i for i,c in enumerate(cells)}
print('cells with a training DNase-seq track',len(cells))
has=collections.defaultdict(set)
for r in idx:
    if r['in_eic']=='train': has[r['assay']].add(r['cell'])
av=[l.rstrip('\n').split('\t') for l in sys.stdin][1:]
res=collections.defaultdict(list); rowsout=[]
for split,track,cell,assay,cls,run,rl,lab,nin,nc,dnin,inp in av:
    if assay=='DNase-seq' or cell not in ci: res[split+' no DNase input'].append(track); continue
    ref=[j for j in has[assay] if j in ci and j!=cell]
    if not ref: continue
    c=[M[ci[cell],ci[j]] for j in ref]
    rowsout.append((split,track,assay,len(ref),max(c),float(np.mean(c)),int(nin)))
for split in ('val','blind'):
    S=[r for r in rowsout if r[0]==split]
    q=lambda v,p: round(sorted(v)[int(p*(len(v)-1))],3)
    for name,j in (('n reference cells (DNase + target assay)',3),('max DNase r to a reference cell',4),('mean DNase r to reference cells',5)):
        v=[r[j] for r in S]; print(split,len(S),name,'min/q25/med/q75/max',q(v,0),q(v,.25),q(v,.5),q(v,.75),q(v,1))
    print(split,'targets without a DNase input:',len(res[split+' no DNase input']))
# per cell: how isolated is each cell (max r to any other training DNase cell)
iso={c:float(np.sort(M[i])[-2]) for c,i in ci.items()}
bc=sorted(set(r[2] for r in av if r[0]=='blind')); vc=sorted(set(r[2] for r in av if r[0]=='val'))
print('blind cells: max r to any other cell',{c:round(iso[c],3) for c in bc if c in iso})
print('val cells  : max r to any other cell',{c:round(iso[c],3) for c in vc if c in iso})
print('median blind',st.median([iso[c] for c in bc if c in iso]),'median val',st.median([iso[c] for c in vc if c in iso]),'median all',st.median(iso.values()))
json.dump(dict(rows=rowsout,iso=iso),open('/scratch/mforooz/t434/gaze2/out/cellsim.json','w'))
