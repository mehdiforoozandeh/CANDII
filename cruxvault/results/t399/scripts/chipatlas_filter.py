"""Filter ChIP-Atlas experimentList.tab to hg38 and the Epi4D candidate classes (t399).

Columns per https://github.com/inutano/chip-atlas/wiki (no header): 1 experiment id, 2 genome,
3 antigen class, 4 antigen, 5 cell type class, 6 cell type, 7 cell type description,
8 processing log "reads,%mapped,%duplicates,peaks", 9 title, 10+ key=value metadata.

usage: python -I chipatlas_filter.py <experimentList.tab> <out_tsv>
"""
import csv
import re
import sys

ALIAS = {"H2A.Z": "H2AFZ", "H3.3": "H3F3A"}
DONOR_KEYS = ["donor_id", "donor id", "donor", "individual", "subject id", "patient id", "patient"]
ENC = re.compile(r"\bENC(?:SR|LB|BS|DO|FF|AB)\d{3}[A-Z]{3}\b")
GSM = re.compile(r"\bGSM\d+\b")
COLS = ["experiment", "assay_class", "assay", "antigen", "cell_class", "cell_type",
        "reads", "pct_mapped", "pct_dup", "peaks", "gsm", "encode_accessions", "donor",
        "title", "meta_lab"]


def assay_of(cls, ant):
    if cls == "ATAC-Seq":
        return "ATAC-seq"
    if cls == "DNase-seq":
        return "DNase-seq"
    if cls == "Input control":
        return "control"
    if cls == "Histone":
        return ALIAS.get(ant, ant)
    if cls == "TFs and others" and ant == "CTCF":
        return "CTCF"
    if cls == "RNA polymerase" and ant == "RNA polymerase II":
        return "POLR2A"
    return None


def main(src, out):
    n = k = 0
    with open(src, encoding="utf-8", errors="replace") as fh, open(out, "w") as oh:
        w = csv.DictWriter(oh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for line in fh:
            n += 1
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[1] != "hg38":
                continue
            a = assay_of(f[2], f[3])
            if a is None:
                continue
            log = (f[7].split(",") + ["", "", "", ""])[:4]
            meta = f[9:]
            kv = {}
            for m in meta:
                if "=" in m:
                    key, v = m.split("=", 1)
                    kv.setdefault(key.strip().lower(), v.strip())
            donor = ""
            for key in DONOR_KEYS:
                v = kv.get(key, "")
                if v and v.upper() not in ("NA", "N/A", "NONE", "UNKNOWN", "NOT APPLICABLE",
                                           "MISSING"):
                    donor = v
                    break
            blob = "\t".join(f[8:])
            lab = kv.get("lab", "") or kv.get("lab description", "")
            w.writerow(dict(experiment=f[0], assay_class=f[2], assay=a, antigen=f[3],
                            cell_class=f[4], cell_type=f[5], reads=log[0], pct_mapped=log[1],
                            pct_dup=log[2], peaks=log[3],
                            gsm=";".join(sorted(set(GSM.findall(blob)))),
                            encode_accessions=";".join(sorted(set(ENC.findall(blob)))),
                            donor=donor, title=f[8][:200].replace("\t", " "),
                            meta_lab=lab[:100]))
            k += 1
    print("lines", n, "kept", k, file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
