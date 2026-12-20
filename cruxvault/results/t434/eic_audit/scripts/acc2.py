import json, pandas as pd
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
d=json.load(open(f'{S}/enc/access.json'))
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str)
a=m[m.assay_class.str.startswith('access')&m.measurement_id.str.endswith('.base')]
rows=[]
for e,g in a.groupby('experiment'):
    br=g[g.unit.str.startswith('br')]
    units=br if len(br) else g
    for _,r in units.iterrows():
        b=int(r.unit[2:]) if r.unit.startswith('br') else None
        vals=[];vals3=[];info=[]
        for f in d[e]:
            if f['output_type']!='alignments': continue
            if b is not None and f['reps']!=[b]: continue
            e4='ENCODE4' in ' '.join(f['an'])
            for q in f['qm']:
                t=q['@type'][0]
                if t=='AtacAlignmentQualityMetric' and q.get('processing_stage')=='filtered': v=q['usable_fragments']
                elif t=='SamtoolsFlagstatsQualityMetric' and 'DNase' in q.get('assay_term_name',''): v=q['total']-q.get('duplicates',0)
                else: continue
                (vals if e4 else vals3).append(v); info.append((f['accession'],f['status'],f['rt'],f['rl'],f['crop']))
        ours=int(r.depth_fragments)
        rows.append(dict(measurement_id=r.measurement_id,in_eic=r.in_eic,layer=r.layer,ours_run_type=r.run_type,ours=ours,encode4=sorted(set(vals)),match4=ours in vals,encode3=sorted(set(vals3)),files=info if not ours in vals else ''))
o=pd.DataFrame(rows); o.to_csv(f'{S}/access_cmp.tsv',sep='\t',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',120)
print(o.match4.value_counts()); print(o[~o.match4].to_string())
