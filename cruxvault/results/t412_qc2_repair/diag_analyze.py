import sys
import json,numpy as np
from scipy import stats
d=json.load(open('sys.argv[1]'))
T=[t for t in d['tracks'] if t['stats'].get('pearson_log1p_cpm_1kb')]
N=np.array([len(t['ref_cells']) for t in T]); F=np.array([t['fold'] for t in T]); C=np.array([t['cls'] for t in T])
z=np.arctanh
def meds(t):
    M=np.array(t['ref_matrix']); n=len(M)
    return np.array([np.median([M[i,j] for j in range(n) if j!=i]) for i in range(n)])
V=np.array([z(np.median(t['track_vs_ref'])) for t in T])
CEN=np.array([z(np.median(meds(t))) for t in T])
SD=np.array([np.std(z(meds(t)),ddof=1) for t in T])
MEAN=np.array([np.mean(z(meds(t))) for t in T])
delta=V-CEN
def report(name,inside):
    out=[name, 'all %.3f'%inside.mean()]
    for lo,hi in [(3,4),(5,6),(7,9),(10,13),(14,40)]:
        m=(N>=lo)&(N<=hi); out.append('N%d-%d %.2f'%(lo,hi,inside[m].mean()))
    print(' '.join(out))
def lfo(stat, group=None, q=(0.05,0.95)):
    ins=np.zeros(len(T),bool)
    for i in range(len(T)):
        m=(F!=F[i]) & ((C==C[i]) if group=='cls' else True)
        m = m if m.sum()>=10 else (F!=F[i])
        lo,hi=np.quantile(stat[m],q); ins[i]=lo<=stat[i]<=hi
    return ins
report('A pooled delta, class',lfo(delta,'cls'))
report('A2 pooled delta, global',lfo(delta))
tq=stats.t.ppf(0.95,N-1)
sB=(V-MEAN)/(SD*np.sqrt(1+1/N))
report('B t-PI raw',np.abs(sB)<=tq)
r=np.abs(sB)/tq
ins=np.array([r[i]<=np.quantile(r[F!=F[i]],0.9) for i in range(len(T))]); report('B t-PI tuned',ins)
report('A3 delta/sqrt(1+1/N), class',lfo(delta/np.sqrt(1+1/N),'cls'))
print('class counts',{c:int((C==c).sum()) for c in set(C)})
for c in set(C): print(c, np.round(np.quantile(delta[C==c],[.05,.5,.95]),3))
# delta spread by N
for lo,hi in [(3,4),(5,6),(7,9),(10,13),(14,40)]:
    m=(N>=lo)&(N<=hi); print('N',lo,hi,'delta q05/q95',np.round(np.quantile(delta[m],[.05,.95]),3))
# A4: scale s(N)=exp(a+b*log N) fitted leave-fold-out, pooled quantiles of delta/s
def a4(q=(0.05,0.95)):
    ins=np.zeros(len(T),bool); 
    for i in range(len(T)):
        m=F!=F[i]; a=np.abs(delta[m]); fl=0.01*np.median(a)+1e-12
        D=np.column_stack([np.ones(m.sum()),np.log(N[m])]); sc=np.linalg.lstsq(D,np.log(a+fl),rcond=None)[0]
        zz=delta[m]/np.exp(D@sc); lo,hi=np.quantile(zz,q)
        zi=delta[i]/np.exp(sc[0]+sc[1]*np.log(N[i])); ins[i]=lo<=zi<=hi
    return ins
report('A4 delta/s(N) global',a4())
# full-data scale fit
a=np.abs(delta); D=np.column_stack([np.ones(len(T)),np.log(N)]); sc=np.linalg.lstsq(D,np.log(a+0.01*np.median(a)),rcond=None)[0]; print('scale coef',sc)
# lab composition: fraction of refs same lab as track, for misses
same=np.array([np.mean([l==t['lab'] for l in t['ref_labs']]) for t in T])
for lo,hi in [(3,4),(5,6),(7,40)]:
    m=(N>=lo)&(N<=hi); print('N',lo,hi,'mean same-lab share',same[m].mean().round(2), 'corr(delta,same)',np.corrcoef(delta[m],same[m])[0,1].round(2))
# per-pair lab adjustment: center computed from ref-ref pairs weighted by lab match like track?
def a5(q=(0.05,0.95), robust=False):
    ins=np.zeros(len(T),bool)
    for i in range(len(T)):
        m=F!=F[i]; D=np.column_stack([np.ones(m.sum()),1/N[m]])
        y=delta[m]**2
        c=np.linalg.lstsq(D,y,rcond=None)[0]; c=np.maximum(c,0); 
        s=np.sqrt(np.maximum(D@c,1e-12)); zz=delta[m]/s; lo,hi=np.quantile(zz,q)
        si=np.sqrt(max(c[0]+c[1]/N[i],1e-12)); ins[i]=lo<=delta[i]/si<=hi
    return ins, c
ins,c=a5(); report('A5 var=c0+c1/N',ins); print('c',c)
