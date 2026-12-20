import json, pandas as pd, collections
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
P=json.load(open(f'{S}/enc/portal.json'))
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str)
def enc(exp):
    d=collections.defaultdict(list)
    for f in P['files'].get(exp,[]):
        if f.get('assembly')!='GRCh38' or f.get('output_type') not in ('alignments',): continue
        t=[a.get('title','') for a in f.get('analyses',[])]
        e4=any('ENCODE4' in x for x in t)
        for q in f.get('quality_metrics',[]):
            if q.get('usable_fragments') and q.get('processing_stage','filtered')=='filtered':
                for r in f.get('biological_replicates') or []:
                    d[r].append(dict(gen='E4' if e4 else 'E3',usable=int(q['usable_fragments']),rt=f.get('mapped_run_type'),acc=f['accession'],st=f['status'],an=';'.join(t)))
    return d
rows=[]
sel=m[m.measurement_id.str.endswith('.base') & m.assay_class.isin(['narrow_histone','broad_histone','control'])]
for _,r in sel.iterrows():
    reps=sel[(sel.experiment==r.experiment)&(sel.layer==r.layer)&sel.unit.str.match(r'^br\d+$')]
    if r.unit=='pooled' and len(reps): continue  # compare per replicate
    d=enc(r.experiment)
    if r.unit=='pooled':
        ks=sorted(d)
        if len({k for k in ks})!=1:
            k=None
        else: k=ks[0]
    else: k=int(r.unit[2:])
    c=[x for x in d.get(k,[]) if x['gen']=='E4'] if k else []
    c3=[x for x in d.get(k,[]) if x['gen']=='E3'] if k else []
    ours=int(float(r.depth_fragments)) if isinstance(r.depth_fragments,str) else None
    e4=sorted({x['usable'] for x in c}); e3=sorted({x['usable'] for x in c3})
    rows.append(dict(measurement_id=r.measurement_id,layer=r.layer,in_eic=r.in_eic,assay_class=r.assay_class,ours_run_type=r.run_type,ours_fragments=ours,
        encode4_fragments=','.join(map(str,e4)),encode4_run_type=','.join(sorted({x['rt'] or '' for x in c})),encode3_fragments=','.join(map(str,e3)),
        match4=(ours in e4) if ours is not None else None, match3=(ours in e3) if ours is not None else None, enc_reps=','.join(map(str,sorted(d)))))
o=pd.DataFrame(rows); o.to_csv(f'{S}/depth_cmp.tsv',sep='\t',index=False)
print(len(o)); print(o.groupby(['layer','assay_class']).agg(n=('match4','size'),e4=('match4','sum'),e3=('match3','sum')))
bad=o[~o.match4.fillna(False)]
pd.set_option('display.width',260); pd.set_option('display.max_rows',300)
print(bad.drop(columns=['assay_class']).to_string())
