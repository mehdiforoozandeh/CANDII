"""diag.json (Solar job 513587, big: stays on Solar) -> diag_summary.json (small, tracked).

  python3 summarize_diag.py <diag.json> > diag_summary.json

Keeps: real pair counts per key/class/split/run type; nodedup PBC2 and duplicate share; the
MAPQ-0 extra-read share per GC decile (real train pairs and the round-6 synthetic pairs,
medians over pairs); the read-length parent-zero share; the run-type split of the round-6
effects scores (failing statistics per key and class for all / single-end / paired-end parents).
"""
import json
import sys
from collections import defaultdict

import numpy as np

d = json.loads(open(sys.argv[1]).read())
out = {"real_pairs": d["real_pairs"], "real_pairs_pefold_excluded":
       d["real_pairs_pefold_excluded"], "nodedup_meta": d["nodedup_meta"]}
tr_pe, tr_se = defaultdict(int), defaultdict(int)
for key in ("depth0.50", "depth0.25", "depth0.125"):
    for e in d["real_pairs"].get(key, []):
        if e["split"] == "train":
            (tr_pe if e["run_type"] == "paired-ended" else tr_se)[e["class"]] += e["n"]
out["depth_train_pe"], out["depth_train_se"] = dict(tr_pe), dict(tr_se)

g = defaultdict(lambda: {"real": [], "syn": []})
z = defaultdict(lambda: {"real": [], "syn": []})
for b in d["bins"]:
    src = "real" if b["src"] == "real" else "syn"
    q1 = b["q"] - 1.0
    if b["key"] == "mapq0" and q1 > 1e-6:
        ex = [np.nan if x is None else x / q1 for x in b["gc_excess"]]
        g[b["class"]][src].append(ex)
    if b["key"] == "readlen":
        z[b["class"]][src].append(b["zero_share_view"])
out["q0_gc_share"] = {c: {"real": [float(x) for x in np.nanmedian(v["real"], 0)] if v["real"]
                          else None,
                          "syn": [float(x) for x in np.nanmedian(v["syn"], 0)] if v["syn"]
                          else None,
                          "n_real": len(v["real"]), "n_syn": len(v["syn"])}
                      for c, v in g.items()}
out["readlen_zero_share"] = {c: {k: (float(np.median(x)) if x else None) for k, x in v.items()}
                             | {"n_real": len(v["real"]), "n_syn": len(v["syn"])}
                             for c, v in z.items()}
out["runtype_score"] = {s: {sub: {k: {kk: v[kk] for kk in ("status", "n_syn", "n_fail",
                                                            "n_stats")}
                                  for k, v in res.items()}
                            for sub, res in subs.items()}
                        for s, subs in d["runtype_score"].items()}
print(json.dumps(out, indent=1, sort_keys=True))
