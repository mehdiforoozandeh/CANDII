import json, pandas as pd, collections, os
P='portal'
def J(e):
    fn=f'{P}/{e}.json'
    return json.load(open(fn)) if os.path.exists(fn) else None
def ana_titles(f):
    return ';'.join(a['title'] if isinstance(a,dict) else a for a in f.get('analyses',[]))
def exp_info(e):
    d=J(e)
    if d is None: return None
    reps=collections.defaultdict(set)
    for r in d['replicates']:
        lib=r['library']; bs=lib['biosample']; don=bs['donor']['accession'] if isinstance(bs['donor'],dict) else bs['donor']
        reps[r['biological_replicate_number']].add((lib['accession'],bs['accession'],don.strip('/').split('/')[-1]))
    fq=[f for f in d['files'] if f['file_format']=='fastq']
    fqrel={f['accession']:(f['status'],tuple(f['biological_replicates']),f.get('run_type'),f.get('read_length')) for f in fq}
    bams=[f for f in d['files'] if f['file_format']=='bam' and f.get('assembly')=='GRCh38']
    return dict(d=d,status=d['status'],superseded_by=[x.strip('/').split('/')[-1] for x in d['superseded_by']],
                reps=dict(reps),fq=fqrel,bams=bams,assay=d['assay_term_name'],
                target=(d.get('target') or {}).get('label') if isinstance(d.get('target'),dict) else None,
                controls=[ (c['accession'] if isinstance(c,dict) else c.strip('/').split('/')[-1]) for c in d.get('possible_controls',[])])
