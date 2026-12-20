"""Step F2: resolve each SRX to its ENA runs, in one batched pass (ENA portal API, result=read_run, POST of 150
experiment accessions per request, as conversion_check/scripts/fresh2_ena_meta.py).

Writes (1) RUNS.tsv: every run (srx, run, read_count, base_count, library_layout, fastq_ftp, fastq_bytes) and
(2) UNITS.tsv: one row per experiment, the work unit of the streams: srx, assay, cls, layout, read_length, n_runs,
runs and run_reads (';'-joined, most reads first: route B takes the first run, the second retry the next one),
url1 (read 1 of each run, same order: the SE file, or _1 for PE). An experiment with no read length in the survey
takes the ENA mean read length (base_count / read_count, halved for paired-end), rounded.

usage: ena_runs.py EXPS.tsv RUNS.tsv UNITS.tsv
"""
import csv, io, sys, time, urllib.parse, urllib.request
import pandas as pd

UA = "epi4d-build/1.0 (academic research)"
URL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = "experiment_accession,run_accession,read_count,base_count,library_layout,fastq_ftp,fastq_bytes"


def post(accs, tries=6):
    q = " OR ".join(f'experiment_accession="{a}"' for a in accs)
    data = urllib.parse.urlencode(dict(result="read_run", query=q, fields=FIELDS, format="tsv", limit=0)).encode()
    for i in range(tries):
        try:
            req = urllib.request.Request(URL, data=data, headers={"User-Agent": UA,
                                         "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=300) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode()), delimiter="\t"))
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(5 + 10 * i)
    raise err


def r1(ftp, layout):
    fs = [f for f in str(ftp).split(";") if f and f != "nan"]
    one = [f for f in fs if f.endswith("_1.fastq.gz")]
    plain = [f for f in fs if not f.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    u = (one or plain) if layout == "PE" else (plain or one)
    return ("http://" + u[0]) if u else ""


def main():
    exps, runs_out, units_out = sys.argv[1:4]
    E = pd.read_csv(exps, sep="\t")
    accs = list(E.srx)
    rows = []
    for k in range(0, len(accs), 150):
        rows += post(accs[k:k + 150])
        print(k + 150, len(rows), flush=True)
    R = pd.DataFrame(rows).rename(columns={"experiment_accession": "srx", "run_accession": "run"})
    for c in ("read_count", "base_count"):
        R[c] = pd.to_numeric(R[c], errors="coerce").fillna(0).astype("int64")
    R.to_csv(runs_out, sep="\t", index=False)
    out = []
    for e in E.itertuples():
        g = R[R.srx == e.srx].sort_values("read_count", ascending=False, kind="stable")
        L = e.read_length
        if not (L == L) and len(g) and g.read_count.sum() > 0:
            L = g.base_count.sum() / g.read_count.sum() / (2 if g.library_layout.iloc[0] == "PAIRED" else 1)
        out.append(dict(srx=e.srx, assay=e.assay, cls=e.cls, layout=e.layout,
                        read_length=int(round(L)) if L == L else "", n_runs=len(g),
                        runs=";".join(g.run), run_reads=";".join(map(str, g.read_count)),
                        url1=";".join(r1(f, e.layout) for f in g.fastq_ftp)))
    U = pd.DataFrame(out)
    U.to_csv(units_out, sep="\t", index=False)
    print("experiments", len(U), "with runs", int((U.n_runs > 0).sum()), "runs", len(R),
          "no url", int((U.url1.str.strip(";") == "").sum()), "no read length", int((U.read_length == "").sum()))


if __name__ == "__main__":
    main()
