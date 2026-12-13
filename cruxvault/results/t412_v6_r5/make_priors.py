"""Build tools/t412/priors_v6_r5.json (t412 plan v6, round 5, C24r5): priors_v6_r4.json plus two
repairs, each from a measurement on EIC data.

1. ATAC fragments (`access.pair.accessibility_atac.*`): the mate-offset classes fitted from the
   real ATAC pseudoreplicate halves (atac_pairs.json, `fit_pooled.classes`; atac_pairs.py). With
   the keys, a paired-end ATAC view draws fragments with two cuts, so thinning, halves and dedup
   remove both cuts together, as the real arms do (synthgen.ViewSim, `pairs`).
2. `view.snr_sd` = RMS(d) / sqrt 2 = the per-library replicate jitter of log k (enrichment
   contrast), measured on in_eic = train replicate pairs where neither antibody nor donor differs
   (cruxvault/results/t412_covfx/library/result.json,
   parts.replicates.measured.groups.train.neither.rms_d, value and 95 % interval). The old 1.0
   was calibrated for the planted biology (priors_map.py, v3); under the Average biology the
   enrichment k = s_l x lab snr x view jitter, so the jitter is the replicate spread.

The default arm (D34): library variation on chipseq-control only (library.var_only.chipseq-control
= 1, kept from round 4; LIBVAR=fitted). Every other key is unchanged.
  python3 cruxvault/results/t412_v6_r5/make_priors.py     (worktree as cwd)
"""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r4.json"
pairs_f = HERE / "atac_pairs.json"
lib_f = ROOT / "cruxvault/results/t412_covfx/library/result.json"
P = json.loads(src.read_text())

cls = "accessibility_atac"
classes = json.loads(pairs_f.read_text())["fit_pooled"]["classes"]
P[f"access.pair.{cls}.n"] = float(len(classes))
for j, c in enumerate(classes):
    P[f"access.pair.{cls}.d.{j}"] = float(c["offset_bins"])
    P[f"access.pair.{cls}.w.{j}"] = float(c["weight"])

rms = json.loads(lib_f.read_text())["parts"]["replicates"]["measured"]["groups"]["train"][
    "neither"]["rms_d"]
old_snr = P["view.snr_sd"]
P["view.snr_sd"] = rms[0] / math.sqrt(2)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


v6 = dict(P["_v6"])
v6["round5"] = {
    "default_arm": "LIBVAR=fitted with library.var_only.chipseq-control = 1 (D34)",
    "access_pair": {"what": "mate-offset classes of paired-end ATAC fragments (bins of 25 bp)",
                    "classes": classes, "fit": {"path": str(pairs_f.relative_to(ROOT)),
                                                "sha256": sha(pairs_f)}},
    "view_snr_sd": {"old": old_snr, "new": P["view.snr_sd"],
                    "interval_95": [rms[1] / math.sqrt(2), rms[2] / math.sqrt(2)],
                    "source": {"path": str(lib_f.relative_to(ROOT)), "sha256": sha(lib_f),
                               "field": "parts.replicates.measured.groups.train.neither.rms_d"}},
    "base": {"path": "tools/t412/priors_v6_r4.json", "sha256": sha(src)}}
P["_v6"] = v6
(ROOT / "tools/t412/priors_v6_r5.json").write_text(json.dumps(P, indent=1, sort_keys=True) + "\n")
print("wrote tools/t412/priors_v6_r5.json; view.snr_sd", old_snr, "->", P["view.snr_sd"],
      "classes", [(c["offset_bins"], round(c["weight"], 3)) for c in classes])
