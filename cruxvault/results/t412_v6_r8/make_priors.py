"""Build the round-8 priors (t412 plan v6, C24r8) from tools/t412/priors_v6_r7.json and
fits_r8.json (fit_r8.py, EIC real data; made before any round-8 set).

Core keys (every variant):
1. held-out effect fits: narrow and broad histone take the dedup fit (dup.<class>.signal_exp,
   dup.mix.<class>, dup.cluster_size.<class>) and the MAPQ-0 GC weights (map.q0_gc) fitted on
   the val pairs, which set no band of the v1 effects check. DNase, ATAC and the control have
   fewer than 3 val pairs, so they keep their round-7 (train) fits.
2. dup.same_strand = 1: a single-end PCR copy keeps its strand (round-7 copies redrew it and put
   reads where the parent had none; real control and ATAC pairs change the zero fraction by 0).
3. dup.map.<class>.<s> (ATAC, control) and map.q0_map.<class>.<s> (DNase, control): per
   mappability stratum, real train share / round-7 synthetic share of the extra reads.
4. arms.depth_pe.control = 0: the control has 2 real paired-end depth pairs per fraction (< 3,
   the check's minimum), and both fall outside the single-end band on the statistics the
   synthetic paired-end pairs fail, in the same direction (fits_r8.json depth_pe). This is the
   reference gap of the histone case; the same arm rule applies.

Seed-1 test variants (variants/<name>.json), for the DNase top1_share repair and the control
duplicate weight:
  sharpen13, sharpen16   average.sharpen.DNase-seq = 1.3 / 1.6 (eta^g; log signal stays linear)
  peakfield              the DNase library field with its peak part only (field_logsd = 0)
  sharpen13_ctrlflat     sharpen13 + dup.control.signal_exp = 0 (duplicates follow the reads)
tools/t412/priors_v6_r8.json = the variant named CHOSEN (set after the seed-1 test; see QC2.md).

  python3 cruxvault/results/t412_v6_r8/make_priors.py   (worktree as cwd)
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r7.json"
fits_p = HERE / "fits_r8.json"
F = json.loads(fits_p.read_text())
N_MAP = 9
CHOSEN = sys.argv[1] if len(sys.argv) > 1 else None


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


core = {"dup.same_strand": 1.0, "arms.depth_pe.control": 0.0}
for cls in ("narrow_histone", "broad_histone"):
    h = F["heldout"][cls]
    d = h["dup_val"]
    core[f"dup.{cls}.signal_exp"] = d["signal_exp"]
    core[f"dup.mix.{cls}"] = d["mix"]
    if d["cluster_size"]:
        core[f"dup.cluster_size.{cls}"] = d["cluster_size"]
    for b, w in enumerate(h["q0_gc_val"]["weights"]):
        core[f"map.q0_gc.{cls}.{b}"] = w
for cls, d in F["dup_map"].items():
    for s in range(N_MAP):
        core[f"dup.map.{cls}.{s}"] = d["weights"][s]
for cls, d in F["q0_map"].items():
    for s in range(N_MAP):
        core[f"map.q0_map.{cls}.{s}"] = d["weights"][s]

VARIANTS = {
    "sharpen13": {"average.sharpen.DNase-seq": 1.3},
    "sharpen16": {"average.sharpen.DNase-seq": 1.6},
    "peakfield": {"library.var_only.DNase-seq": 1.0, "library.field_logsd.DNase-seq": 0.0},
    "sharpen13_ctrlflat": {"average.sharpen.DNase-seq": 1.3, "dup.control.signal_exp": 0.0},
}


def build(name):
    P = json.loads(src.read_text())
    keys = {**core, **VARIANTS[name]}
    P.update(keys)
    v6 = dict(P["_v6"])
    v6["round8"] = {"variant": name, "set_keys": keys,
                    "fits": {"path": "cruxvault/results/t412_v6_r8/fits_r8.json",
                             "sha256": sha(fits_p)},
                    "diag_slurm_job": 513634,
                    "base": {"path": "tools/t412/priors_v6_r7.json", "sha256": sha(src)}}
    P["_v6"] = v6
    return json.dumps(P, indent=1, sort_keys=True) + "\n"


(HERE / "variants").mkdir(exist_ok=True)
for name in VARIANTS:
    (HERE / "variants" / f"{name}.json").write_text(build(name))
print("wrote", len(VARIANTS), "variants;", len(core), "core keys")
if CHOSEN:
    (ROOT / "tools/t412/priors_v6_r8.json").write_text(build(CHOSEN))
    print("wrote tools/t412/priors_v6_r8.json =", CHOSEN)
