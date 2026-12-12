"""Split the covariate-effect score of a synthetic set by the run type of the synthetic pairs
(t412 plan v6, C24r4). Reads <set>/syn_pair_values.tsv (effects_diag.py) and the reference
tools/t412/fits/effects_ref.json; applies the `qc2_effects.py score` rule (median inside the real
5-95 % range for every gate statistic) to each run-type subset. Standard library only.
    python3 diag_summary.py <syn_pair_values.tsv> [<syn_pair_values.tsv> ...] > <out.json>
"""
import csv
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
REF = json.loads((ROOT / "tools/t412/fits/effects_ref.json").read_text())["covariates"]


def score(rows, key, cls):
    rc = REF.get(key, {}).get("classes", {}).get(cls)
    if rc is None or rc["n_real_pairs"] < 3 or len(rows) < 3:
        return {"n": len(rows), "status": "not testable", "fail": {}}
    bad = {}
    for s, r in rc["stats"].items():
        v = [float(x[s]) for x in rows if x[s] not in ("nan", "")]
        m = statistics.median(v) if v else float("nan")
        lo, hi = r["real_lo"], r["real_hi"]
        if lo != lo and m != m:
            continue
        if not (lo <= m <= hi):
            bad[s] = [round(m, 4), round(lo, 4), round(hi, 4)]
    return {"n": len(rows), "status": "fail" if bad else "pass", "n_fail": len(bad),
            "n_stats": len(rc["stats"]), "fail": bad}


out = {}
for path in sys.argv[1:]:
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    g = defaultdict(list)
    for r in rows:
        g[(r["key"], r["assay_class"], "all")].append(r)
        g[(r["key"], r["assay_class"], r["p_run_type"])].append(r)
    out[path] = {"|".join(k): score(v, k[0], k[1]) for k, v in sorted(g.items())}
json.dump(out, sys.stdout, indent=1)
print()
