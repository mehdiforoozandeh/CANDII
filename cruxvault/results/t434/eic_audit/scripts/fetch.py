import json, sys, time, urllib.request, urllib.parse, pandas as pd
import os; S=os.environ['AUDIT_WORK']  # holds t/ (eic_v1_3_2 tables copy) and enc/ (portal cache)
UA="CANDI-research/1.0 (academic epigenomics project)"
def get(q):
    url="https://www.encodeproject.org/search/?"+q
    for k in range(4):
        try:
            r=urllib.request.Request(url,headers={"User-Agent":UA,"Accept":"application/json"})
            return json.load(urllib.request.urlopen(r,timeout=120))
        except urllib.error.HTTPError as e:
            if e.code==404: return {"@graph":[]}
            time.sleep(3)
        except Exception: time.sleep(3)
    raise SystemExit(url)
m=pd.read_csv(f'{S}/t/measurements.tsv',sep='\t',dtype=str)
exps=sorted(m.experiment.unique())
FF=["accession","status","assembly","output_type","file_format","biological_replicates","technical_replicates","mapped_run_type","mapped_read_length","run_type","read_length","paired_end","dataset","analyses.pipeline_award_rfas","analyses.title","analyses.status","quality_metrics.@type","quality_metrics.estimated_fragment_len","quality_metrics.fragment length","quality_metrics.processing_stage","quality_metrics.NSC","quality_metrics.RSC","quality_metrics.mapped_reads","quality_metrics.usable_fragments","quality_metrics.total_fragments","quality_metrics.distinct_fragments","derived_from","replicate.library.accession","platform.term_name","date_created","file_size","cropped_read_length","md5sum"]
fl="&".join("field="+urllib.parse.quote(f) for f in FF)
out={}
for i in range(0,len(exps),25):
    ch=exps[i:i+25]
    ds="&".join("dataset=/experiments/%s/"%e for e in ch)
    for ot in ("alignments","fastq"):
        q = (f"type=File&{ds}&limit=all&{fl}&" + ("output_type=alignments&output_type=unfiltered+alignments&output_type=redacted+alignments&output_type=redacted+unfiltered+alignments" if ot=="alignments" else "file_format=fastq"))
        g=get(q)["@graph"]
        for f in g:
            out.setdefault(f["dataset"].split("/")[2],[]).append(f)
    print(i,flush=True)
# experiments
E={}
for i in range(0,len(exps),25):
    ch=exps[i:i+25]
    q="type=Experiment&"+"&".join("accession="+e for e in ch)+"&limit=all&frame=object&status!=deleted"
    for x in get(q)["@graph"]:
        E[x["accession"]]={k:x.get(k) for k in ("accession","status","assay_title","target","possible_controls","superseded_by","supersedes","biosample_ontology","replicates","date_released","award","default_analysis","analyses","related_files")}
json.dump({"files":out,"exps":E},open(f'{S}/enc/portal.json','w'))
print(len(out),len(E))
