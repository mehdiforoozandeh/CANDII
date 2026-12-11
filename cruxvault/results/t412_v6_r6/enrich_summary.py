"""Measurement for round 6 (t412 plan v6, C24r6): the global enrichment k of each real training
track against its leave-one-out Average (libvar.py fit, tracks.tsv column k), per assay, on chr8
(the C16 fit behind tools/t412/fits/libvar_params.json) and on chr21 (libvar_job.sh), and the
control's library-field parameters on both chromosomes. Standard library only.
  python3 enrich_summary.py > enrich.json"""
import csv
import json
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
ASSAYS = ("DNase-seq", "H3K4me1", "chipseq-control", "H3K27ac", "H3K27me3", "H3K36me3",
          "H3K4me3", "H3K9me3")
KEYS = ("peak_logsd", "peak_scale_bp", "field_logsd", "field_scale_bp", "noise_floor_logsd",
        "resid_logsd_peak", "noise_floor_logsd_10kb", "resid_logsd_10kb", "enrich_logk_sd",
        "n_cells", "source")


def logk(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["assay"], []).append(math.log(float(r["k"])))
    return out


def summ(v):
    m, sd = statistics.mean(v), statistics.stdev(v)
    se = sd / math.sqrt(len(v))
    return {"n": len(v), "mean_logk": round(m, 4), "se": round(se, 4), "sd_logk": round(sd, 4),
            "k": round(math.exp(m), 4),
            "k_95": [round(math.exp(m - 1.96 * se), 4), round(math.exp(m + 1.96 * se), 4)]}


res = {}
for chrom, tr, par in (("chr8", HERE / "libvar_chr8/tracks.tsv", HERE / "libvar_chr8/libvar_params.json"),
                       ("chr21", HERE / "libvar_chr21/tracks.tsv", HERE / "libvar_chr21/libvar_params.json")):
    L = logk(tr)
    P = json.loads(par.read_text())["assays"]
    res[chrom] = {a: {"enrichment": summ(L[a]),
                      "libvar": {k: P[a][k] for k in KEYS if k in P[a]}}
                  for a in ASSAYS if a in L and len(L[a]) > 1}
print(json.dumps(res, indent=1))
