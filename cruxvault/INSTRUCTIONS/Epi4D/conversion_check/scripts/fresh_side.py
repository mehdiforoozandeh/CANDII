"""Frozen pass rule (VISION section 7) per pair and per d kind, standard library only (FRESH.md).

usage: fresh_side.py METRICS.tsv VERDICT.tsv OUT.tsv
For each pair and each d kind (assay = the combined recipe; model = MACS2 model only; median = per-target median;
oracle = the reference's own d): track 2 = t2_localp1_<kind>, track 3 = t3_localp1_<kind>@mm. A pair passes a kind
when, for both tracks, nmse_peak <= nmse_peak of floor_h1x2 and 0.8 <= bg_varmean_ratio <= 1.4.
The kind 'assay' is an independent recomputation of verdict.py: exit 1 when it disagrees with VERDICT.tsv.
"""
import csv
import sys

met, ver, out = sys.argv[1:4]
by = {}
for r in csv.DictReader(open(met), delimiter="\t"):
    by.setdefault(r["srx"], {})[r["track"]] = r
rows, mine = [], {}
for srx, t in by.items():
    floor = float(t["floor_h1x2"]["nmse_peak"])
    for kind in ("assay", "model", "median", "oracle"):
        tr = (f"t2_localp1_{kind}", f"t3_localp1_{kind}@mm")
        if not all(x in t for x in tr):
            continue
        r = dict(srx=srx, assay=t[tr[0]]["assay"], layout=t[tr[0]]["layout"], kind=kind, floor_nmse=f"{floor:.4g}")
        ok = True
        for name, x in zip(("t2", "t3"), tr):
            e = float(t[x]["nmse_peak"]); v = float(t[x]["bg_varmean_ratio"])
            good = e <= floor and 0.8 <= v <= 1.4
            ok &= good
            r[f"{name}_nmse_over_floor"] = f"{e / floor:.3f}"; r[f"{name}_bg_varmean"] = f"{v:.3f}"
            r[f"{name}_verdict"] = "pass" if good else "fail"
        r["pair_verdict"] = "pass" if ok else "fail"
        rows.append(r)
        if kind == "assay":
            mine[srx] = r["pair_verdict"]
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)
theirs = {r["srx"]: r["pair_verdict"] for r in csv.DictReader(open(ver), delimiter="\t")}
bad = [s for s in mine if mine[s] != theirs.get(s)]
for k in ("assay", "model", "median", "oracle"):
    v = [r for r in rows if r["kind"] == k]
    print(k, sum(r["pair_verdict"] == "pass" for r in v), "of", len(v), "pairs pass")
print("AGREE with verdict.py on", len(mine), "pairs" if not bad else f"DISAGREE {bad}")
sys.exit(1 if bad else 0)
