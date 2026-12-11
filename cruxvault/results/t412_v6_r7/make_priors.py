"""Build tools/t412/priors_v6_r7.json (t412 plan v6, round 7, C24r7): priors_v6_r6.json without
the DNase-seq library field (library.var_only.DNase-seq removed; the H3K4me1 and control fields
stay), plus the covariate-effect repairs of fits_r7.json (fit_r7.py, EIC real data):

1. dedup (nodedup arm; every class but the control, whose fit is weak): dup.<class>.signal_exp refit with the depth-matched null, dup.mix.<class>
   (share of the duplicates that follows the local rate), dup.cluster_size.<class> (NB copies
   per molecule from real PBC2) where measured. The base track is untouched (the dedup cap of
   C21 stays off), so the count model is unchanged by construction.
2. MAPQ-0 arm: map.q0_gc.<class>.<b>, the GC-decile weights of the lost reads.
3. depth arms: arms.depth_pe.<class> = 0 where the real depth reference of the class has no
   paired-end pair (the paired-end depth pairs then have no real reference; diag 513587).

  python3 cruxvault/results/t412_v6_r7/make_priors.py   (worktree as cwd)
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r6.json"
fits_p = HERE / "fits_r7.json"
P = json.loads(src.read_text())
F = json.loads(fits_p.read_text())
P.pop("library.var_only.DNase-seq")
assert P["library.var_only.H3K4me1"] == 1.0 and P["library.var_only.chipseq-control"] == 1.0
set_keys = {}
# the control fit sits at the edge of the exponent grid (2.5): weak, so the control keeps its
# round-6 duplicate keys (coordinator 2026-12-11)
WEAK_DUP = ("control",)
for cls, d in F["dup"].items():
    if cls in WEAK_DUP:
        continue
    set_keys[f"dup.{cls}.signal_exp"] = d["signal_exp"]
    set_keys[f"dup.mix.{cls}"] = d["mix"]
    if d["cluster_size"]:
        set_keys[f"dup.cluster_size.{cls}"] = d["cluster_size"]
for cls, d in F["q0_gc"].items():
    if d:
        for b, w in enumerate(d["weights"]):
            set_keys[f"map.q0_gc.{cls}.{b}"] = w
for cls, v in F["depth_pe"].items():
    if v < 0.5:
        set_keys[f"arms.depth_pe.{cls}"] = 0.0
P.update(set_keys)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


v6 = dict(P["_v6"])
v6["round7"] = {
    "default_arm": "LIBVAR=fitted with library.var_only.<assay> = 1 for chipseq-control and "
                   "H3K4me1 (round 6 without the DNase-seq field)",
    "removed": ["library.var_only.DNase-seq"],
    "set_keys": set_keys,
    "fits": {"path": "cruxvault/results/t412_v6_r7/fits_r7.json", "sha256": sha(fits_p)},
    "diag_slurm_job": 513587,
    "base": {"path": "tools/t412/priors_v6_r6.json", "sha256": sha(src)}}
P["_v6"] = v6
(ROOT / "tools/t412/priors_v6_r7.json").write_text(json.dumps(P, indent=1, sort_keys=True) + "\n")
print("wrote tools/t412/priors_v6_r7.json;", len(set_keys), "keys set")
