"""Read-length and protocol metadata of the kept ChIP-Atlas ChIP-seq and control measurements (FRESH2.md section 5).

For every experiment: its ENA runs (portal/api/search, result=read_run), with read_count, base_count, the
library layout and the protocol text. Per run, the mean bases per read is base_count / read_count (per spot for
paired-end, i.e. both mates). A run has variable read length when base_count is not a multiple of read_count
(for paired-end: of read_count, since both mates count in one spot). Mint-ChIP-seq by text: "mint-chip",
"mintchip" or "mint chip" (case ignored) in experiment_title, library_name, library_construction_protocol,
study_title or sample_title.

usage: fresh2_ena_meta.py R6_TABLE.tsv.gz SURVEY.tsv.gz OUT_RUNS.tsv
  R6_TABLE: evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz (kept = 1; ATAC-seq, DNase-seq dropped)
  SURVEY  : 1_survey_all_experiments.tsv.gz (branch origin/data-acquisition/t405-epi4d-build); layout, read length
Only metadata is fetched (no reads). The User-Agent is generic.
"""
import csv
import gzip
import io
import sys
import time
import urllib.parse
import urllib.request

UA = "epi4d-conversion-check/0.1 (research script)"
URL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ("experiment_accession,run_accession,read_count,base_count,library_layout,instrument_model,"
          "experiment_title,library_name,library_construction_protocol,study_title,sample_title")


def post(accs, tries=5):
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


def main():
    r6, survey, out = sys.argv[1:4]
    kept = {}
    for r in csv.DictReader(gzip.open(r6, "rt"), delimiter="\t"):
        if r["kept"] == "1" and r["assay"] not in ("ATAC-seq", "DNase-seq"):
            kept[r["exp_id"]] = r["assay"]
    info = {}
    for r in csv.DictReader(gzip.open(survey, "rt"), delimiter="\t"):
        if r["source"] == "ChIP-Atlas" and r["exp_id"] in kept:
            info[r["exp_id"]] = (r["layout"], r["read_length"])
    accs = sorted(kept)
    print(len(accs), "kept experiments;", len(info), "joined to the survey", flush=True)
    rows = []
    B = 150
    for k in range(0, len(accs), B):
        rows += post(accs[k:k + B])
        print(k + B, len(rows), flush=True)
    cols = ["experiment_accession", "run_accession", "read_count", "base_count", "library_layout", "instrument_model",
            "mint_text"]
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["assay", "layout_ca", "read_length_ca"] + cols)
        for r in rows:
            txt = " ".join(r.get(x, "") for x in ("experiment_title", "library_name", "library_construction_protocol",
                                                   "study_title", "sample_title")).lower()
            r["mint_text"] = int(any(s in txt for s in ("mint-chip", "mintchip", "mint chip")))
            e = r["experiment_accession"]
            w.writerow([kept.get(e, ""), *info.get(e, ("", ""))] + [r.get(c, "") for c in cols])
    print("runs", len(rows), "experiments with runs", len({r["experiment_accession"] for r in rows}))


if __name__ == "__main__":
    main()
