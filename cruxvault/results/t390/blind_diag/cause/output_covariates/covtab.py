"""Training-target vs blind-target output covariates (metadata only).
python covtab.py <measurements.tsv> <cov_blind.tsv>
Training targets = in_eic=train rows, every view (the sampler draws any view; run.json has no
view filter). Blind targets = in_eic=blind rows that are eval targets (cov_blind.tsv measurement_id)."""
import csv, sys, math
import numpy as np
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
blind_ids = {r["measurement_id"]: r["track"] for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
by = {r["measurement_id"]: r for r in rows}
def cls(r):
    a = r["assay_class"]
    return "histone" if "histone" in a else a
tr = [r for r in rows if r["in_eic"] == "train" and r["assay"] != "control" and cls(r) != "control"]
bl = [r for r in rows if r["in_eic"] == "blind"]
blt = [by[m] for m in blind_ids if m in by]
print(f"training target rows (all views, non-control): {len(tr)}; blind rows: {len(bl)}; blind eval targets in tables: {len(blt)} of {len(blind_ids)}")
def f(x):
    try: return float(x)
    except: return float('nan')
def q(v, ps=(0, 10, 50, 90, 99, 100)):
    v = np.array([x for x in v if not math.isnan(x)])
    return "n %d " % len(v) + " ".join("p%d %.4g" % (p, np.percentile(v, p)) for p in ps) if len(v) else "n 0"
for name, R in (("TRAIN targets", tr), ("BLIND targets", blt)):
    print(f"\n## {name}")
    for c in sorted({cls(r) for r in R}):
        S = [r for r in R if cls(r) == c]
        d = [f(r["depth_reads"]) / 1e6 for r in S]
        print(f"  {c}: depth_reads (M) {q(d)}")
        if name.startswith("TRAIN"):
            print(f"  {c}: effective depth under pr halves (x0.5) {q([x * 0.5 for x in d])}")
        print(f"  {c}: log2 depth z=(log2-24)/2 {q([(math.log2(x*1e6)-24)/2 for x in d if x > 0])}")
        print(f"  {c}: read_length {q([f(r['read_length']) for r in S])}")
        print(f"  {c}: frag_len {q([f(r['frag_len']) for r in S])}")
        rt = {}
        for r in S: rt[r["run_type"]] = rt.get(r["run_type"], 0) + 1
        print(f"  {c}: run_type {rt}")
        combo = {}
        for r in S:
            k = (r["run_type"], r["read_length"]); combo[k] = combo.get(k, 0) + 1
        print(f"  {c}: (run_type, read_length) {dict(sorted(combo.items(), key=lambda x: -x[1]))}")
        ab = {}
        for r in S: ab[r["antibody"]] = 1
        # counts per line rule ~ 1 + rl/25 (inputs_shift.md result 4)
        cpl = [1 + f(r["read_length"]) / 25 for r in S]
        print(f"  {c}: counts per line ~1+rl/25 {q(cpl)}")
        print(f"  {c}: expected counts per bin at depth (depth*cpl/1.24e8 bins) {q([f(r['depth_reads'])*(1+f(r['read_length'])/25)/1.24e8 for r in S])}")
# joint: histone training rows that are PE & rl>=100 & depth >= 150M
h = [r for r in tr if cls(r) == "histone"]
pe100 = [r for r in h if r["run_type"].startswith("paired") and f(r["read_length"]) >= 100]
deep = [r for r in h if f(r["depth_reads"]) >= 150e6]
both = [r for r in pe100 if f(r["depth_reads"]) >= 150e6]
print(f"\nhistone training target rows: {len(h)}; PE & rl>=100: {len(pe100)}; depth>=150M: {len(deep)}; PE&100&>=150M: {len(both)}")
for r in pe100: print("   PE100:", r["measurement_id"], r["assay"], r["cell"], r["depth_reads"], r["arm_knob"], r["arm_value"])
blh = [r for r in blt if cls(r) == "histone"]
print(f"blind histone targets: {len(blh)}; PE&100: {sum(r['run_type'].startswith('paired') and f(r['read_length'])>=100 for r in blh)}; depth>=150M: {sum(f(r['depth_reads'])>=150e6 for r in blh)}")
# fraction of blind targets above training max per class
for c in sorted({cls(r) for r in blt}):
    tmax = max(f(r["depth_reads"]) for r in tr if cls(r) == c) if any(cls(r) == c for r in tr) else float('nan')
    tp99 = np.percentile([f(r["depth_reads"]) for r in tr if cls(r) == c], 99) if any(cls(r) == c for r in tr) else float('nan')
    S = [f(r["depth_reads"]) for r in blt if cls(r) == c]
    print(f"{c}: blind targets {len(S)}; above training max depth {tmax/1e6:.0f} M: {sum(x > tmax for x in S)}; above training p99 {tp99/1e6:.0f} M: {sum(x > tp99 for x in S)}")
