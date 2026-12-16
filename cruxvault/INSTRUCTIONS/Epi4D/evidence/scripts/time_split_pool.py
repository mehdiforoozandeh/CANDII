import pandas as pd, numpy as np, sys
D='/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/data/'
m=pd.read_csv(D+'dates_measurement_dates.tsv',sep='\t',low_memory=False)
out=[]
def P(*a): out.append(' '.join(str(x) for x in a))
def T(df,index=True):
    if index: df=df.reset_index()
    P('| '+' | '.join(str(c) for c in df.columns)+' |'); P('|'+'---|'*len(df.columns))
    for r in df.itertuples(index=False): P('| '+' | '.join(str(x) for x in r)+' |')
    P('')
P('## 0. Ground truth'); 
P('rows',len(m),'dated',m.date.notna().sum(),'in_epi4d',m.in_epi4d.sum(),'epi4d dated',(m.in_epi4d&m.date.notna()).sum(),'cell types',m.cell_key.nunique(),'assays',m.assay.nunique())
P('date_kind:',m.date_kind.fillna('none').value_counts().to_dict())
P('source:',m.source.value_counts().to_dict(), 'epi4d source:',m[m.in_epi4d].source.value_counts().to_dict())
P('date range',m.date.dropna().min(),m.date.dropna().max()); P('by source last:',m.dropna(subset=['date']).groupby('source').date.max().to_dict())
# join check against our catalogue
sc=pd.read_csv(D+'scope.tsv.gz',sep='\t',low_memory=False); e=pd.read_csv(D+'epi4d.tsv',sep='\t',low_memory=False)
P('scope rows',len(sc),'exp_id match',sc.exp_id.isin(m.exp_id).sum(),'uid unique in dates', (m.source+'|'+m.exp_id).is_unique)
m['uid']=m.source+'|'+m.exp_id
P('epi4d file rows',len(e),'uid in dates',e.uid.isin(m.uid).sum(),'agree with in_epi4d flag',set(e.uid)==set(m[m.in_epi4d].uid))
P('epi4d split:',e.split.value_counts().to_dict(),'in_build',e.in_build.sum())
m['date']=pd.to_datetime(m.date)
m['nc']=m.assay!='control'; m['depth_reads']=pd.to_numeric(m.depth_reads,errors='coerce')
CUTS=['2018-07-12','2019-01-01','2020-01-01','2021-01-01']
ASSAYS=['DNase-seq','ATAC-seq','H3K4me1','H3K4me3','H3K27ac','H3K27me3','H3K36me3','H3K9me3','H3K4me2','H3K9ac','H3K79me2','H2AFZ','H4K20me1','CTCF','POLR2A','control']
assert set(m.assay)==set(ASSAYS),set(m.assay)
def cam(d): return f"{d.cell_key.nunique()} / {d[d.nc].assay.nunique()} / {len(d)}"
def cov(d):
    return {'n':len(d),'% paired-end':round(100*(d.layout=='PE').mean(),1),'% read length <=36':round(100*(d.read_length<=36).sum()/d.read_length.notna().sum(),1) if d.read_length.notna().sum() else np.nan,
     'median depth (M reads)':round(d.depth_reads.median()/1e6,1),'depth known %':round(100*d.depth_reads.notna().mean()),'ENCODE':int((d.source=='ENCODE').sum()),'EpiATLAS':int((d.source=='EpiATLAS').sum())}
# last dates per assay
P('\n## last / first date per assay (pre-cap pool, dated)'); 
g=m[m.date.notna()].groupby('assay').date.agg(['min','max','count']).reindex(ASSAYS); g['n_2019+']=m[m.date>='2019-01-01'].groupby('assay').size().reindex(ASSAYS).fillna(0).astype(int); T(g)
for label,S in [('PRE-CAP POOL (12,140)',m),('EPI4D CAPPED (5,421)',m[m.in_epi4d])]:
    und=S[S.date.isna()]; S=S[S.date.notna()].copy()
    P(f'\n# {label}: dated {len(S)}, undated dropped {len(und)} ({und.cell_key.nunique()} cell types touched)\n')
    summ=[];covs=[];strad=[]
    for c in CUTS:
        cd=pd.Timestamp(c); pre=S[S.date<cd]; post=S[S.date>=cd]
        # A
        A=pd.DataFrame({'meas pre':pre.groupby('assay').size(),'meas post':post.groupby('assay').size(),'cell types pre':pre.groupby('assay').cell_key.nunique(),'cell types post':post.groupby('assay').cell_key.nunique()}).reindex(ASSAYS).fillna(0).astype(int)
        A['flag']=[';'.join(f for f,b in [('pre<10 meas',r['meas pre']<10),('post<10 meas',r['meas post']<10),('pre<5 ct',r['cell types pre']<5),('post<5 ct',r['cell types post']<5)] if b) for _,r in A.iterrows()]
        P(f'### A. cutoff {c} -- per assay'); T(A)
        # B
        cpre=set(pre.cell_key); cpost=set(post.cell_key); st=cpre&cpost
        strad.append({'cutoff':c,'cell types pre-only':len(cpre-st),'straddling':len(st),'post-only (new)':len(cpost-st),'straddler meas pre':int(pre.cell_key.isin(st).sum()),'straddler meas post':int(post.cell_key.isin(st).sum())})
        p2tr=pre[~pre.cell_key.isin(st)]; p2te=S[S.cell_key.isin(cpost)]
        p3te=post[~post.cell_key.isin(st)]
        # policy1 extras, non-control post tracks
        pn=pre[pre.nc]; qn=post[post.nc]
        cnt=pn.groupby(['cell_key','assay']).size()
        tot=pn.groupby('cell_key').size()
        other=[tot.get(r.cell_key,0)-cnt.get((r.cell_key,r.assay),0) for r in qn.itertuples()]
        other=np.array(other); rem=np.array([(r.cell_key,r.assay) in cnt.index for r in qn.itertuples()])
        # distinct other assays
        na=pn.groupby('cell_key').assay.nunique()
        oa=np.array([na.get(r.cell_key,0)-((r.cell_key,r.assay) in cnt.index) for r in qn.itertuples()])
        summ.append({'cutoff':c,'P1 train C/A/M':cam(pre),'P1 test C/A/M':cam(post),'P2 train C/A/M':cam(p2tr),'P2 test C/A/M':cam(p2te),'P3 train C/A/M':cam(pre),'P3 test C/A/M':cam(p3te),'P3 dropped':int(post.cell_key.isin(st).sum()),
          'P1 post non-control tracks':len(qn),'>=1 other-assay pre track':int((other>=1).sum()),'>=3 other-assay pre tracks':int((other>=3).sum()),'>=3 distinct other pre assays':int((oa>=3).sum()),'re-measurement (pair exists pre)':int(rem.sum()),'novel pair in known cell type':int((~rem & np.isin(qn.cell_key,list(st))).sum()),'in new cell type':int((~np.isin(qn.cell_key,list(st))).sum())})
        for nm,d in [('P1 train (pre)',pre),('P1 test (post)',post),('P3 test (new cell types)',p3te)]:
            covs.append({'cutoff':c,'side':nm,**cov(d)})
    P('### B. straddling cell types'); T(pd.DataFrame(strad),False)
    P('### B. sizes by policy (cell types / non-control assays / measurements incl. control)'); T(pd.DataFrame(summ).set_index('cutoff').T)
    P('### C. covariates'); T(pd.DataFrame(covs),False)
    # E
    P('### E. three-way splits')
    rows=[]
    first=S.groupby('cell_key').date.min()
    for t1,t2 in [('2018-07-12','2020-01-01'),('2018-07-12','2021-01-01'),('2019-01-01','2021-01-01'),('2017-01-01','2019-01-01')]:
        a,b=pd.Timestamp(t1),pd.Timestamp(t2)
        tr=S[S.date<a]; va=S[(S.date>=a)&(S.date<b)]; te=S[S.date>=b]
        f=S.cell_key.map(first)
        va3=va[f[va.index]>=a]; te3=te[f[te.index]>=b]
        r={'T1':t1,'T2':t2,'train C/A/M':cam(tr),'P1 val':cam(va),'P1 test':cam(te),'P3 val (cell types first seen in [T1,T2), tracks in window)':cam(va3),'P3 test (first seen >=T2)':cam(te3)}
        for nm,d in [('val',va),('test',te)]:
            r[f'P1 {nm} %PE']=round(100*(d.layout=='PE').mean()); 
        r['train %PE']=round(100*(tr.layout=='PE').mean())
        r['P1 test assays <10 meas']=','.join(x for x in ASSAYS[:-1] if (te.assay==x).sum()<10)
        r['P1 val assays <10 meas']=','.join(x for x in ASSAYS[:-1] if (va.assay==x).sum()<10)
        rows.append(r)
    T(pd.DataFrame(rows).T)
# second-method check: Max's table (first-appearance by cell type, year cutoffs) on Epi4D
P('\n## Check vs Max section 4 (cell types first seen >= Jan 1 of year; Epi4D)')
E=m[m.in_epi4d]
for basis,first in [('first over Epi4D dated',E[E.date.notna()].groupby('cell_key').date.min()),('first over pre-cap dated',m[m.date.notna()].groupby('cell_key').date.min())]:
    for y in [2017,2018,2019,2020]:
        cts=first[first>=pd.Timestamp(f'{y}-01-01')].index; t=E[E.cell_key.isin(cts)]; tr=E[~E.cell_key.isin(cts)]
        P(basis,y,'cts',len(cts),'meas',len(t),'assays',t[t.nc].assay.nunique(),'ENC/Epi',(t.source=='ENCODE').sum(),(t.source=='EpiATLAS').sum(),'PE test/train',round((t.layout=='PE').mean(),2),round((tr.layout=='PE').mean(),2),'<=36',round((t.read_length<=36).mean(),2),round((tr.read_length<=36).mean(),2))
open('/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/pool_out.md','w').write('\n'.join(out))
