"""Gate of step D1: the converter's count track equals build_pair.py track 3 (t3_localp1_assay) bit for bit.

usage: gate_d1.py CONVERTED.npz CONVERTED.json REFERENCE.npz REFERENCE.json OUT.json
Compares every chromosome of the reference; also the decoder span and the mask class."""
import json
import sys

import numpy as np

cn, cj, rn, rj, out = sys.argv[1:6]
z = np.load(cn); r = np.load(rn); mc = json.load(open(cj)); mr = json.load(open(rj))
keys = sorted(k for k in r.files if k.startswith("t3_localp1_assay|"))
res = {}
for k in keys:
    c = k.split("|")[1]
    a = z[f"extended|{c}"]; b = r[k]
    res[c] = dict(equal=bool(a.shape == b.shape and np.array_equal(a, b)), n=int(b.size),
                  diff_bins=int((a != b).sum()) if a.shape == b.shape else -1)
o = dict(srx=mr["srx"], chroms=len(res), equal=sum(v["equal"] for v in res.values()),
         L=[mc["L"], mr["L_ca_fit"]], mask_k=[mc["mask_k"], mr.get("mapq_k_t3")], N=[mc["N"], mr["N_ca"]],
         decoded_over_N=mc["decoded_over_N"], seconds=mc["timing"]["total"], peak_rss_mb=mc["peak_rss_mb"],
         out_bytes=mc.get("out_bytes"), per_chrom=res)
o["pass"] = bool(o["equal"] == o["chroms"] == 23 and o["L"][0] == o["L"][1] and o["mask_k"][0] == o["mask_k"][1])
json.dump(o, open(out, "w"), indent=1)
print(o["srx"], "pass" if o["pass"] else "FAIL", f"{o['equal']}/{o['chroms']}", o["L"], o["mask_k"],
      f"dec/N={o['decoded_over_N']:.4f}", f"{o['seconds']:.0f}s", f"{o['peak_rss_mb']:.0f}MB")
