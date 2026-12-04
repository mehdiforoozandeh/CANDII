"""ENA run metadata (mirror of SRA/DDBJ) for the Epi4D survey (t399).

mode bulk: one TSV per library strategy for human runs.
mode acc <file of experiment or run accessions> <out>: POST queries in chunks of 200.

usage: python -I ena_fetch.py bulk <out_dir>
       python -I ena_fetch.py acc <acc_list> <out_tsv> <experiment|run>
"""
import os
import sys
import time
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/ena/portal/api/search"
UA = {"User-Agent": "metadata-survey/1.0", "Content-Type": "application/x-www-form-urlencoded"}
FIELDS = ("run_accession,experiment_accession,sample_accession,secondary_sample_accession,"
          "study_accession,library_layout,library_strategy,read_count,base_count,nominal_length,"
          "instrument_model,center_name,experiment_alias,sample_alias,library_name,"
          "experiment_title,first_public,fastq_bytes")
STRATEGIES = ["ChIP-Seq", "ATAC-seq", "DNase-Hypersensitivity"]


def post(params):
    body = urllib.parse.urlencode(params).encode()
    for k in range(6):
        try:
            req = urllib.request.Request(API, data=body, headers=UA)
            with urllib.request.urlopen(req, timeout=1800) as r:
                return r.read().decode()
        except Exception as e:  # noqa: BLE001
            wait = 2 ** (k + 2)
            print(f"retry {k} in {wait}s: {e}", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(params.get("query", "")[:200])


def bulk(out):
    for s in STRATEGIES:
        p = os.path.join(out, f"ena_{s}.tsv")
        if os.path.exists(p):
            continue
        txt = post({"result": "read_run", "query": f'tax_eq(9606) AND library_strategy="{s}"',
                    "fields": FIELDS, "format": "tsv", "limit": "0"})
        with open(p, "w") as fh:
            fh.write(txt)
        print(s, txt.count("\n") - 1, file=sys.stderr)


def by_acc(lst, out, kind):
    accs = [x.strip() for x in open(lst) if x.strip()]
    key = "experiment_accession" if kind == "experiment" else "run_accession"
    header_done = False
    with open(out, "w") as fh:
        for i in range(0, len(accs), 200):
            chunk = accs[i:i + 200]
            q = " OR ".join(f'{key}="{a}"' for a in chunk)
            txt = post({"result": "read_run", "query": q, "fields": FIELDS, "format": "tsv",
                        "limit": "0"})
            lines = txt.splitlines()
            if not lines:
                continue
            if not header_done:
                fh.write(lines[0] + "\n")
                header_done = True
            for ln in lines[1:]:
                fh.write(ln + "\n")
            time.sleep(0.3)
            if i % 4000 == 0:
                print(i, len(accs), file=sys.stderr)


if __name__ == "__main__":
    if sys.argv[1] == "bulk":
        bulk(sys.argv[2])
    else:
        by_acc(sys.argv[2], sys.argv[3], sys.argv[4])
