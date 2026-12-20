import json, urllib.request, pandas as pd, time
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
UA="CANDI-research/1.0 (academic epigenomics project)"
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str)
a=m[m.assay_class.str.startswith('access')&m.measurement_id.str.endswith('.base')]
out={}
for e in sorted(a.experiment.unique()):
    u=f"https://www.encodeproject.org/search/?type=File&dataset=/experiments/{e}/&file_format=bam&assembly=GRCh38&limit=all&frame=embedded"
    r=urllib.request.Request(u,headers={"User-Agent":UA,"Accept":"application/json"})
    g=json.load(urllib.request.urlopen(r,timeout=180))['@graph']
    keep=[]
    for f in g:
        qs=[]
        for q in f.get('quality_metrics',[]):
            qs.append({k:v for k,v in q.items() if not isinstance(v,(dict,)) and k not in ('attachment',)})
        keep.append(dict(accession=f['accession'],status=f['status'],output_type=f['output_type'],reps=f.get('biological_replicates'),an=[x.get('title') for x in f.get('analyses',[])],rt=f.get('mapped_run_type'),rl=f.get('mapped_read_length'),crop=f.get('cropped_read_length'),derived=[d if isinstance(d,str) else d.get('@id') for d in f.get('derived_from',[])],qm=qs))
    out[e]=keep; time.sleep(0.3)
json.dump(out,open(f'{S}/enc/access.json','w'))
print(len(out))
