import json, pandas as pd, collections
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
P=json.load(open(f'{S}/enc/portal.json'))
o=pd.read_csv(f'{S}/depth_cmp.tsv',sep='\t')
u=o[(o.layer=='uniform')]
cat=collections.Counter(); rows=[]
for _,r in u.iterrows():
    exp=r.measurement_id.split('.')[0]; unit=r.measurement_id.split('.')[1]
    fq={f['accession']:f for f in P['files'][exp] if f.get('file_format')=='fastq'}
    rel=[a for a,f in fq.items() if f['status']=='released'] or [a for a,f in fq.items() if f['status']=='archived']
    if unit.startswith('br'):
        b=int(unit[2:]); mine={a for a in rel if b in (fq[a].get('biological_replicates') or [])}
    else:
        mine=set(rel); b=None
    al=[f for f in P['files'][exp] if f.get('file_format')=='bam' and f.get('output_type')=='alignments' and f.get('assembly')=='GRCh38' and any('ENCODE4' in a.get('title','') for a in f.get('analyses',[])) and (b is None or f.get('biological_replicates')==[b])]
    used=set()
    for f in al:
        used|={d.split('/')[2] for d in f.get('derived_from',[]) if d.split('/')[2] in fq}
    mine_r1={a for a in mine if fq[a].get('paired_end') in (None,'1')}
    used_r1={a for a in used if fq[a].get('paired_end') in (None,'1')}
    if r.match4: k='exact'
    elif not al: k='no ENCODE4 alignment'
    elif mine_r1!=used_r1:
        k='FASTQ set differs: ours has %+d run(s) vs ENCODE4'%(len(mine_r1)-len(used_r1))
        k='FASTQ set differs'
    elif r.ours_run_type!=r.encode4_run_type: k='same FASTQs, run type differs'
    else: k='same FASTQs and run type, count differs'
    cat[k]+=1
    rows.append(dict(measurement_id=r.measurement_id,in_eic=r.in_eic,category=k,ours_run_type=r.ours_run_type,encode4_run_type=r.encode4_run_type,ours_fragments=r.ours_fragments,encode4_fragments=r.encode4_fragments,
        only_ours=';'.join(sorted(mine_r1-used_r1)),only_encode4=';'.join(sorted(used_r1-mine_r1)),
        only_ours_status=';'.join(fq[a]['status'] for a in sorted(mine_r1-used_r1)),only_encode4_status=';'.join(fq[a]['status'] for a in sorted(used_r1-mine_r1))))
print(cat)
x=pd.DataFrame(rows); x.to_csv(f'{S}/depth_cat.tsv',sep='\t',index=False)
pd.set_option('display.width',260); pd.set_option('display.max_rows',300); pd.set_option('display.max_colwidth',60)
print(x[x.category!='exact'].to_string())
