import json, pandas as pd, numpy as np, collections
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
P=json.load(open(f'{S}/enc/portal.json'))
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str); e=pd.read_csv(f'{S}/t/ext.tsv',sep='\t',dtype=str)
x=m.merge(e[['measurement_id','extsize','source','detail']],on='measurement_id')
def enc_fl(exp):
    """{(gen,rep): set(values)} for GRCh38 filtered alignments"""
    d=collections.defaultdict(set)
    for f in P['files'].get(exp,[]):
        if f.get('assembly')!='GRCh38' or f.get('status') not in ('released','archived','in progress'): continue
        reps=f.get('biological_replicates') or []
        rfa=set(sum([a.get('pipeline_award_rfas',[]) for a in f.get('analyses',[])],[]))
        for q in f.get('quality_metrics',[]):
            t=q['@type'][0]
            if t=='ChipAlignmentEnrichmentQualityMetric' and 'estimated_fragment_len' in q:
                for r in reps: d[('E4',r)].add(int(q['estimated_fragment_len']))
            if t=='ChipSeqFilterQualityMetric' and 'fragment length' in q:
                v=q['fragment length']; v=v[0] if isinstance(v,list) else v
                for r in reps: d[('E3',r)].add(int(v))
    return d
rows=[]
chip=x[x.assay_class.isin(['narrow_histone','broad_histone'])&x.measurement_id.str.endswith('.base')]
for _,r in chip.iterrows():
    d=enc_fl(r.experiment)
    ours=int(r.extsize)
    if r.unit=='pooled':
        # replicates ours pooled over: the br rows of this experiment and layer
        reps=sorted(int(v) for v in x[(x.experiment==r.experiment)&(x.layer==r.layer)&x.unit.str.match(r'^br\d+$')&x.measurement_id.str.endswith('.base')].bio_rep.dropna())
        if not reps: reps=sorted({k[1] for k in d})
        def pooled(gen):
            v=[min(d[(gen,k)]) if len(d[(gen,k)])==1 else None for k in reps if (gen,k) in d]
            if len(v)!=len(reps) or None in v: return None
            return int(round(sum(v)/len(v))) , v
        e4=pooled('E4'); e3=pooled('E3')
        rows.append(dict(measurement_id=r.measurement_id,experiment=r.experiment,assay=r.assay,layer=r.layer,unit='pooled',reps=','.join(map(str,reps)),eic_track=r.eic_track,in_eic=r.in_eic,ours=ours,source=r.source,
            encode4=(e4[0] if e4 else ''),encode4_reps=(e4[1] if e4 else sorted((k[1],sorted(v)) for k,v in d.items() if k[0]=='E4')),
            encode3=(e3[0] if e3 else ''),encode3_reps=(e3[1] if e3 else sorted((k[1],sorted(v)) for k,v in d.items() if k[0]=='E3'))))
    else:
        k=int(r.bio_rep) if isinstance(r.bio_rep,str) and r.bio_rep.isdigit() else None
        v4=sorted(d.get(('E4',k),[])); v3=sorted(d.get(('E3',k),[]))
        rows.append(dict(measurement_id=r.measurement_id,experiment=r.experiment,assay=r.assay,layer=r.layer,unit=r.unit,reps=str(k),eic_track=r.eic_track,in_eic=r.in_eic,ours=ours,source=r.source,
            encode4=(v4[0] if len(v4)==1 else ''),encode4_reps=v4,encode3=(v3[0] if len(v3)==1 else ''),encode3_reps=v3))
o=pd.DataFrame(rows)
o.to_csv(f'{S}/fraglen_cmp.tsv',sep='\t',index=False)
for gen in ('encode4','encode3'):
    have=o[o[gen]!='']
    dd=have.ours-have[gen].astype(int)
    print(gen,'rows with a single published value',len(have),'of',len(o))
    for u in ('pooled','rep'):
        s=dd[have.unit=='pooled'] if u=='pooled' else dd[have.unit!='pooled']
        print(' ',u,'n',len(s),'exact',(s==0).sum(),'|d|<=5',(s.abs()<=5).sum(),'|d|>5',(s.abs()>5).sum(),'quantiles',s.quantile([0,.05,.25,.5,.75,.95,1]).tolist())
print(o[o.encode4==''].groupby(['layer','unit']).size())
