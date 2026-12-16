import pandas as pd, numpy as np
sc=pd.read_csv('data/scope.tsv.gz',sep='\t',low_memory=False); e=pd.read_csv('data/epi4d.tsv',sep='\t',low_memory=False)
print('epi4d uid in scope file:',e.uid.isin(sc.uid).sum(),'of',len(e))
out=[]
def P(*a): out.append(' '.join(str(x) for x in a))
def T(df):
    df=df.reset_index()
    P('| '+' | '.join(str(c) for c in df.columns)+' |'); P('|'+'---|'*len(df.columns))
    for r in df.itertuples(index=False): P('| '+' | '.join(str(x) for x in r)+' |')
    P('')
ASSAYS=['DNase-seq','ATAC-seq','H3K4me1','H3K4me3','H3K27ac','H3K27me3','H3K36me3','H3K9me3','H3K4me2','H3K9ac','H3K79me2','H2AFZ','H4K20me1','CTCF','POLR2A','control']
OL='ChIP-Atlas: other labs (GEO, ENA/DDBJ)'
for f,what in [('data/time_by_assay_year.tsv','experiments'),('data/time_by_assay_year_states.tsv','cell states with >=2 non-control marks (counted once per assay, year of first experiment of that assay)')]:
    b=pd.read_csv(f,sep='\t'); 
    P(f'### D. ChIP-Atlas other labs, bulk, dated: {what} per assay by year cutoff (file {f.split("/")[-1]}, column "{OL}")')
    r={}
    for y in [2018,2019,2020,2021]:
        r[f'<{y}']=b[b.year<y].groupby('assay')[OL].sum(); r[f'>={y}']=b[b.year>=y].groupby('assay')[OL].sum()
    r['2018 alone']=b[b.year==2018].groupby('assay')[OL].sum()
    r['2023+']=b[b.year>=2023].groupby('assay')[OL].sum()
    d=pd.DataFrame(r).reindex(ASSAYS if what=='experiments' else ASSAYS[:-1]).fillna(0).astype(int); T(d); P('column totals:',d.sum().to_dict()); P('')
    if what=='experiments': P('check: by_assay_year ChIP-Atlas all three cols total', int(b.iloc[:,4:7].to_numpy().sum()), 'other labs', int(b[OL].sum()), 'ENCODE/Roadmap deposits', int(b.iloc[:,4].sum()),'single-cell',int(b.iloc[:,6].sum())); P('')
s=pd.read_csv('data/chipatlas_states.tsv',sep='\t',low_memory=False)
enc={'PRJNA63443','PRJNA34535','PRJNA63447','PRJNA30709','PRJNA63441'}
s['first']=pd.to_datetime(s['first'])
bulk=s[~s.single_cell]
P('states rows',len(s),'bulk',len(bulk),'>=2',(bulk.assays>=2).sum(),'>=3',(bulk.assays>=3).sum(),'>=3 expts',bulk[bulk.assays>=3].experiments.sum())
nb=bulk[~bulk.study.isin(enc)]
P('bulk non-ENCODE/Roadmap: states',len(nb),'>=2',(nb.assays>=2).sum(),'>=3',(nb.assays>=3).sum(),'studies(>=3)',nb[nb.assays>=3].study.nunique(),'names(>=3)',nb[nb.assays>=3].cell_key.nunique(),'first>=2021 (>=3)',((nb.assays>=3)&(nb['first']>='2021-01-01')).sum(),'undated first',nb['first'].isna().sum(), 'undated among >=3', nb[nb.assays>=3]['first'].isna().sum())
rows=[]
for c in ['2018-07-12','2019-01-01','2020-01-01','2021-01-01','2023-01-01']:
    cd=pd.Timestamp(c); r={'cutoff':c}
    for k in [1,2,3,5]:
        x=nb[nb.assays>=k]; r[f'>={k} assays: states pre']=int((x['first']<cd).sum()); r[f'>={k} assays: states post']=int((x['first']>=cd).sum())
    x=nb[nb.assays>=3]; r['>=3: experiments pre']=int(x[x['first']<cd].experiments.sum()); r['>=3: experiments post']=int(x[x['first']>=cd].experiments.sum())
    r['>=3: studies post']=x[x['first']>=cd].study.nunique(); r['>=3: cell-type names post']=x[x['first']>=cd].cell_key.nunique()
    # names new post (name never seen pre in any bulk state)
    prenames=set(bulk[bulk['first']<cd].cell_key); r['>=3: states post in names unseen pre']=int((~x[x['first']>=cd].cell_key.isin(prenames)).sum())
    rows.append(r)
P('### D. ChIP-Atlas bulk cell states (name, study, condition), ENCODE/Roadmap studies removed, by date of the state\'s first experiment (chipatlas/states.tsv)')
T(pd.DataFrame(rows).set_index('cutoff').T)
y=pd.read_csv('data/chipatlas_by_year.tsv',sep='\t'); P('check by_year new>=3 total',int(y.iloc[:,4].sum()),'2021+',int(y[y.year>=2021].iloc[:,4].sum()), 'bulk expts total',int(y.bulk.sum()), 'bulk>=2019',int(y[y.year>=2019].bulk.sum()),'bulk<2019',int(y[y.year<2019].bulk.sum()))
open('ca_out.md','w').write('\n'.join(out)); print('\n'.join(out))
