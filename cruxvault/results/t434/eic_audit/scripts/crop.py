import json, pandas as pd, collections
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
P=json.load(open(f'{S}/enc/portal.json'))
x=pd.read_csv(f'{S}/depth_cat.tsv',sep='\t')
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str).set_index('measurement_id')
c=collections.Counter(); out=[]
for _,r in x.iterrows():
    exp,unit=r.measurement_id.split('.')[:2]
    b=int(unit[2:]) if unit.startswith('br') else None
    al=[f for f in P['files'][exp] if f.get('file_format')=='bam' and f.get('output_type')=='alignments' and f.get('assembly')=='GRCh38' and any('ENCODE4' in a.get('title','') for a in f.get('analyses',[])) and (b is None or f.get('biological_replicates')==[b])]
    fq=[f for f in P['files'][exp] if f.get('file_format')=='fastq' and f['status']=='released' and (b is None or b in (f.get('biological_replicates') or []))]
    rls=sorted({f.get('read_length') for f in fq if f.get('read_length')})
    crop=sorted({f.get('cropped_read_length') for f in al if f.get('cropped_read_length')})
    mrl=sorted({f.get('mapped_read_length') for f in al if f.get('mapped_read_length')})
    an=sorted({a.get('title') for f in al for a in f.get('analyses',[])})
    k=(r.category, 'fastq read lengths mixed' if len(rls)>1 else 'one read length', 'E4 cropped' if crop else 'E4 not cropped')
    c[k]+=1
    out.append(dict(measurement_id=r.measurement_id,category=r.category,fastq_read_lengths=rls,encode4_cropped=crop,encode4_mapped_rl=mrl,ours_rl=m.loc[r.measurement_id,'read_length'],analysis=an,d=(int(r.ours_fragments)-int(str(r.encode4_fragments).split(',')[0]))/int(str(r.encode4_fragments).split(',')[0]) if str(r.encode4_fragments)!='nan' else None))
for k,v in sorted(c.items()): print(v,k)
o=pd.DataFrame(out); o.to_csv(f'{S}/crop_cat.tsv',sep='\t',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_rows',300)
print(o[o.category!='exact'].to_string())
