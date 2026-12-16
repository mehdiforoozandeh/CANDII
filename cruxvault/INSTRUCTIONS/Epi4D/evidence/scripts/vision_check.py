import pandas as pd,sys
d=pd.read_csv(sys.argv[1],sep='\t')
print(len(d), d.date.notna().sum(), d.in_epi4d.astype(str).value_counts().to_dict())
d['depth_reads']=pd.to_numeric(d.depth_reads,errors='coerce'); d['read_length']=pd.to_numeric(d.read_length,errors='coerce'); d=d[d.date.notna()].copy(); d['date']=pd.to_datetime(d.date)
T1,T2=pd.Timestamp('2018-07-12'),pd.Timestamp('2020-01-01')
def cam(x): return "%d / %d / %d"%(x.cell_key.nunique(), x[x.assay!='control'].assay.nunique(), len(x))
for name,s in [('precap',d),('capped',d[d.in_epi4d.astype(str).isin(['True','1'])])]:
    tr=s[s.date<T1]; va=s[(s.date>=T1)&(s.date<T2)]; te=s[s.date>=T2]
    print(name,'train',cam(tr),'val',cam(va),'test',cam(te))
    trc=set(tr.cell_key); trp=set(zip(tr.cell_key,tr.assay))
    for bn,b in [('val',va),('test',te)]:
        nc=b[b.assay!='control']
        new=nc[~nc.cell_key.isin(trc)]
        kn=nc[nc.cell_key.isin(trc)]
        rep=kn[[p in trp for p in zip(kn.cell_key,kn.assay)]]
        print(' ',bn,'nonctl',len(nc),'newcell',len(new),new.cell_key.nunique(),'newassay',len(kn)-len(rep),'repeat',len(rep),'controls',len(b)-len(nc))
        print('   PE%',round(100*(b.layout=='PE').mean(),1),'src',b.source.value_counts().to_dict())
        print('   assays',nc.assay.value_counts().to_dict())
    print('  train PE%',round(100*(tr.layout=='PE').mean(),1), 'rl<=36 %',round(100*(tr.read_length.dropna()<=36).mean(),1),'med depth',tr.depth_reads.median()/1e6, tr.source.value_counts().to_dict())
    for bn,b in [('val',va),('test',te)]:
        print('  ',bn,'rl<=36 %',round(100*(b.read_length.dropna()<=36).mean(),1),'med depth',b.depth_reads.median()/1e6)
