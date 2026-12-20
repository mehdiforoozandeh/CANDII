"""Do the reference BAM's source FASTQs hold only the SRX's own runs? (FRESH.md, cause of a fail)
For each pair: the ENCODE BAM's derived_from FASTQs; reads in FASTQs whose SRA dbxref is a run of the SRX, and
reads in FASTQs with no such dbxref. usage: fresh_refcheck.py PAIRS.tsv [PAIRS.tsv ...] (columns srx, enc_bam)"""
import csv, json, sys, urllib.request
UA = {"User-Agent": "epi4d-conversion-check/0.1 (research script)", "Accept": "application/json"}
def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request("https://www.encodeproject.org" + u, headers=UA), timeout=120))
print("srx\tenc_bam\tfastqs\treads_srx_runs\treads_other\tother_share")
for p in sys.argv[1:]:
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r.get("assay") in ("ATAC-seq", "DNase-seq") or not r.get("enc_bam", "").startswith("ENCFF"):
            continue
        b = get(f"/files/{r['enc_bam']}/?format=json&frame=object")
        own = oth = n = 0
        for f in b.get("derived_from", []):
            d = get(f + "?format=json&frame=object")
            if d.get("file_format") != "fastq":
                continue
            n += 1
            srr = [x for x in d.get("dbxrefs", []) if x.startswith("SRA:SRR")]
            if srr: own += d.get("read_count", 0)
            else: oth += d.get("read_count", 0)
        print(f"{r['srx']}\t{r['enc_bam']}\t{n}\t{own}\t{oth}\t{oth / max(own + oth, 1):.3f}", flush=True)
