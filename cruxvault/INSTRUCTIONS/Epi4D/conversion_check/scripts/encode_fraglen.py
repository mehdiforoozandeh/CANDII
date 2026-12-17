"""ENCODE's own cross-correlation fragment length (ChipAlignmentEnrichmentQualityMetric.estimated_fragment_len).

  encode_fraglen.py pairs PAIRS.tsv OUT.tsv        the value of each pair's BAM (the reference d)
  encode_fraglen.py assays OUT.tsv                  the per-assay distribution over released GRCh38 'alignments'
                                                     BAMs of human ChIP-seq (the fixed per-assay d of the recipe)
"""
import json, sys, time, urllib.request
import numpy as np, pandas as pd

UA = {"User-Agent": "epi4d-conversion-check/0.1 (research script)", "Accept": "application/json"}
ENC = "https://www.encodeproject.org"


def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(3 + 5 * i)
    raise err


def file_fraglen(acc):
    d = get(f"{ENC}/files/{acc}/?format=json&frame=embedded")
    for q in d.get("quality_metrics", []):
        if "estimated_fragment_len" in q:
            return q["estimated_fragment_len"]
    return None


if __name__ == "__main__":
    if sys.argv[1] == "pairs":
        p = pd.read_csv(sys.argv[2], sep="\t")
        p["enc_fraglen"] = [file_fraglen(a) if s not in ("ATAC-seq", "DNase-seq") else None
                            for a, s in zip(p.enc_bam, p.assay)]
        p[["srx", "enc_bam", "assay", "enc_fraglen"]].to_csv(sys.argv[3], sep="\t", index=False)
        print(p[["srx", "assay", "enc_fraglen"]])
    else:
        q = get(f"{ENC}/search/?type=ChipAlignmentEnrichmentQualityMetric&limit=all&format=json"
                f"&field=estimated_fragment_len&field=quality_metric_of")["@graph"]
        f = get(f"{ENC}/search/?type=File&file_format=bam&output_type=alignments&assembly=GRCh38&status=released"
                f"&assay_term_name=ChIP-seq"
                f"&limit=all&format=json&field=accession&field=target.label")["@graph"]
        tgt = {x["@id"]: (x.get("target") or {}).get("label") for x in f}
        rows = [(tgt[o], x["estimated_fragment_len"]) for x in q for o in x.get("quality_metric_of", [])
                if o in tgt and x.get("estimated_fragment_len")]
        df = pd.DataFrame(rows, columns=["target", "fraglen"])
        s = df.groupby("target").fraglen.describe(percentiles=[.25, .5, .75])
        s.to_csv(sys.argv[2], sep="\t")
        print(s.loc[[t for t in ("H3K27me3", "H3K9me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K27ac", "H3K9ac",
                                 "H3K4me2", "H3K79me2", "H4K20me1", "H2AFZ", "CTCF", "POLR2A") if t in s.index]])
