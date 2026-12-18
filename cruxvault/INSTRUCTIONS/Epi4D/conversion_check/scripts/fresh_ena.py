"""Route B input table for the fresh batch (FRESH.md): the ENA run with the most reads of each SRX, and the HTTP
URLs of its read-1 (and, for PE, read-2) FASTQ. Output columns are those that fraglen.sbatch MODE=fastq reads.

usage: fresh_ena.py fresh_pairs.tsv OUT.tsv
"""
import sys, time, urllib.request
import pandas as pd

UA = "epi4d-conversion-check/0.1 (research script)"
API = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&format=tsv"
       "&fields=run_accession,read_count,library_layout,fastq_ftp,fastq_bytes")


def get(url):
    for k in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=120).read().decode()
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(3 + 5 * k)
    raise err


rows = []
for p in pd.read_csv(sys.argv[1], sep="\t").itertuples():
    lines = [l.split("\t") for l in get(API.format(p.srx)).strip().split("\n")]
    R = pd.DataFrame(lines[1:], columns=lines[0])
    R["read_count"] = pd.to_numeric(R.read_count, errors="coerce").fillna(0)
    r = R.sort_values("read_count", ascending=False).iloc[0]
    fs = [f for f in r.fastq_ftp.split(";") if f]
    one = [f for f in fs if f.endswith("_1.fastq.gz")]; two = [f for f in fs if f.endswith("_2.fastq.gz")]
    plain = [f for f in fs if not f.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    u1 = (one or plain)[0] if p.layout == "PE" else (plain or one)[0]
    u2 = two[0] if (p.layout == "PE" and two) else ""
    cls = "histone" if str(p.assay)[:2] in ("H2", "H3", "H4") else "tf"
    rows.append(dict(srx=p.srx, assay=p.assay, layout=p.layout, read_length=int(p.read_length), bam="", set="fresh",
                     cls=cls, run=r.run_accession, run_reads=int(r.read_count), n_runs=len(R),
                     run_fastq_bytes=r.fastq_bytes, url1="http://" + u1, url2=("http://" + u2) if u2 else "",
                     enc_exp=p.enc_exp))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2], sep="\t", index=False)
