"""Build tools/t412/priors_v6_r4.json (t412 plan v6, round 4, C24r4): priors_v6_r3.json plus
library.var_only.chipseq-control = 1. Under LIBVAR=off (the default arm, the Average alone, D31)
the key does nothing; under LIBVAR=fitted (the test arm) the fitted library field
(tools/t412/fits/libvar_params.json values already in the priors: library.*.chipseq-control)
applies to the input library only. The round-4 crop arms (crop36, crop50) need no priors key:
they use the fitted map terms (map.se_beta, map.base_log_cal). Every other key is unchanged.
  python3 cruxvault/results/t412_v6_r4/make_priors.py     (worktree as cwd)
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
src = ROOT / "tools/t412/priors_v6_r3.json"
lv = ROOT / "tools/t412/fits/libvar_params.json"
P = json.loads(src.read_text())
P["library.var_only.chipseq-control"] = 1.0
v6 = dict(P["_v6"])
v6["round4"] = {
    "test_arm": "library.var_only.chipseq-control = 1: with LIBVAR=fitted, the fitted library "
                "field on the input library only (synthgen.libvar_on); LIBVAR=off ignores it",
    "crop_arms": "crop36, crop50 on single-end views longer than the crop (synthgen.crop_applies); "
                 "kept share per bin = map_table(crop length) / map_table(view length)",
    "base": {"path": "tools/t412/priors_v6_r3.json",
             "sha256": hashlib.sha256(src.read_bytes()).hexdigest()},
    "libvar_fit": {"path": "tools/t412/fits/libvar_params.json",
                   "sha256": hashlib.sha256(lv.read_bytes()).hexdigest()}}
P["_v6"] = v6
(ROOT / "tools/t412/priors_v6_r4.json").write_text(json.dumps(P, indent=1, sort_keys=True) + "\n")
print("wrote tools/t412/priors_v6_r4.json")
