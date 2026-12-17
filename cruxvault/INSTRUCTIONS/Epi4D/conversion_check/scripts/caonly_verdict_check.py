"""Second, independent recomputation of the ChIP-Atlas-only verdict from the metrics table (standard library only).

usage: caonly_verdict_check.py results/metrics_heldout_caonly.tsv results/caonly_verdict.tsv
Rule (VISION section 7, frozen 2026-12-17): a ChIP-seq pair passes when, for track 2 (t2_localp1_assay) and
track 3 (t3_localp1_assay@mm), nmse_peak <= nmse_peak of floor_h1x2 and 0.8 <= bg_varmean_ratio <= 1.4.
Exit 1 when any pair verdict differs from the verdict table.
"""
import csv
import sys

met, ver = sys.argv[1:3]
rows = list(csv.DictReader(open(met), delimiter="\t"))
by = {}
for r in rows:
    by.setdefault(r["srx"], {})[r["track"]] = r
mine = {}
for srx, t in by.items():
    floor = float(t["floor_h1x2"]["nmse_peak"])
    ok = True
    for tr in ("t2_localp1_assay", "t3_localp1_assay@mm"):
        e = float(t[tr]["nmse_peak"]); v = float(t[tr]["bg_varmean_ratio"])
        ok &= (e <= floor) and (0.8 <= v <= 1.4)
        print(f"{srx}\t{tr}\tfloor={floor:.4g}\tnmse={e:.4g}\t{'<=' if e <= floor else '>'}floor\tbg={v:.4g}\t"
              f"{'in' if 0.8 <= v <= 1.4 else 'OUT'}")
    mine[srx] = "pass" if ok else "fail"
theirs = {r["srx"]: r["pair_verdict"] for r in csv.DictReader(open(ver), delimiter="\t")}
bad = [s for s in mine if mine[s] != theirs.get(s)]
for s in mine:
    print(f"{s}\trecomputed={mine[s]}\ttable={theirs.get(s)}")
print("AGREE" if not bad else f"DISAGREE {bad}")
sys.exit(1 if bad else 0)
