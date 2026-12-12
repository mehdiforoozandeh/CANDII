"""Build tools/t412/priors_v6_r6.json (t412 plan v6, round 6, C24r6): priors_v6_r5.json plus the
fitted library variation on more assays (`library.var_only.<assay>` = 1; an existing key, so
synthgen.py is unchanged). The field parameters (`library.{peak,field}_{logsd,scale_bp}.<assay>`)
are the C16 fit already in the round-5 priors (tools/t412/fits/libvar_params.json; assay-specific
fits, chr8: DNase-seq 16 cells, H3K4me1 13 cells); they are not changed.

1. DNase-seq (aimed at top1_share too low, -0.39 widths). The enrichment level is not the cause:
   the measured global enrichment of real DNase tracks against their leave-one-out Average is
   k = exp(mean log k) = 1.06 (libvar fit, tracks.tsv; libvar_chr21/ repeats it on chr21), and
   the generator's k for the UW lab is already above it (lab snr 1.247 clipped by the nuisance
   bound to exp(0.124) = 1.13, times s_l and the view jitter with median 1). A single real library
   has its own peak heights around the Average (peak_logsd 0.75 over 4.2 kb), which concentrates
   reads in its top bins; the Average alone has none.
2. H3K4me1 (aimed at pearson_log1p_cpm_1kb too high, +0.70 widths, and top1_share too low,
   -0.15): the same field; the Average alone makes every synthetic library too close to the real
   ones (between-cell similarity).

  python3 cruxvault/results/t412_v6_r6/make_priors.py [assay ...]   (worktree as cwd)
Default assays: DNase-seq H3K4me1. Other arguments write the file for those assays.
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r5.json"
assays = sys.argv[1:] or ["DNase-seq", "H3K4me1"]
P = json.loads(src.read_text())
for a in assays:
    for k in ("peak_logsd", "peak_scale_bp", "field_logsd", "field_scale_bp"):
        assert f"library.{k}.{a}" in P, (a, k)
    P[f"library.var_only.{a}"] = 1.0


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


v6 = dict(P["_v6"])
v6["round6"] = {
    "default_arm": "LIBVAR=fitted with library.var_only.<assay> = 1 for chipseq-control and "
                   + ", ".join(assays),
    "var_only_added": assays,
    "field_params": {a: {k: P[f"library.{k}.{a}"] for k in
                         ("peak_logsd", "peak_scale_bp", "field_logsd", "field_scale_bp")}
                     for a in assays},
    "fit": {"path": "tools/t412/fits/libvar_params.json",
            "sha256": sha(ROOT / "tools/t412/fits/libvar_params.json")},
    "base": {"path": "tools/t412/priors_v6_r5.json", "sha256": sha(src)}}
P["_v6"] = v6
(ROOT / "tools/t412/priors_v6_r6.json").write_text(json.dumps(P, indent=1, sort_keys=True) + "\n")
print("wrote tools/t412/priors_v6_r6.json; var_only", sorted(
    k for k in P if k.startswith("library.var_only.")))
