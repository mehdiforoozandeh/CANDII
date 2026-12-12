import csv,json
T="/project/def-maxwl/mforooz/ONION/tables/eic_v1_2"
voc=json.load(open(T+"/covariates.json"))["vocab"]
rows={r["measurement_id"]:r for r in csv.DictReader(open(T+"/measurements.tsv"),delimiter="\t")}
bl={r["measurement_id"]:r for r in csv.DictReader(open(T+"_blind/measurements.tsv"),delimiter="\t")}
for s,d in (("val",rows),("blind",bl)):
  for kind,col in (("targets","t_measurement_id"),("inputs","measurement_id")):
    R=list(csv.DictReader(open(s+"_"+kind+".tsv"),delimiter="\t"))
    out={}
    for f in ("antibody","donor","platform","lab","pipeline_version"):
        out[f]="%d/%d"%(sum(d[r[col]].get(f,"") in voc.get(f,[]) for r in R),len(R))
    print(s,kind,out)
tr=[r for r in rows.values() if r["in_eic"]=="train" and r["assay"] not in ("DNase-seq","ATAC-seq")]
print("train chip rows antibody known", sum(r["antibody"] in voc["antibody"] for r in tr), len(tr))
print("vocab sizes", {k:len(v) for k,v in voc.items()})
