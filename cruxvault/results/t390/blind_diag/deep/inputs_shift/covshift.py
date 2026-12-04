"""Covariate shift of blind/val targets and inputs vs the training rows (stdlib only).
python3 covshift.py <train tables dir> <blind tables dir> <dir with *_targets.tsv,*_inputs.tsv>"""
import csv, json, math, sys, collections as co, statistics as st
tr_dir, bl_dir, inv = sys.argv[1:4]
R = lambda d: list(csv.DictReader(open(f"{d}/measurements.tsv"), delimiter="\t"))
train = [r for r in R(tr_dir) if r["in_eic"] == "train"]
vocab = json.load(open(f"{tr_dir}/covariates.json"))["vocab"]
vb = json.load(open(f"{bl_dir}/covariates.json"))["vocab"]
print("covariates.json vocab identical train vs blind tables:", vocab == vb)
cls = lambda a: "dnase" if a == "DNase-seq" else "atac" if a == "ATAC-seq" else "control" if a == "chipseq-control" else "histone"
print("\n# training rows (eic_v1_2, in_eic=train, all views) by class x run_type x read_length")
g = co.Counter((cls(r["assay"]), r["run_type"], r["read_length"]) for r in train)
for k, v in sorted(g.items()): print(" ", k, v)
print("\n# training base views (pooled uniform base): depth M quantiles by class x run_type")
g = co.defaultdict(list)
for r in train:
    if r["measurement_id"].endswith(".pooled.uniform.base") and r["depth_reads"]:
        g[(cls(r["assay"]), r["run_type"])].append(int(r["depth_reads"]) / 1e6)
for k, v in sorted(g.items()):
    v.sort(); q = lambda p: v[min(len(v)-1, int(p*len(v)))]
    print(f"  {k}: n {len(v)} p10 {q(.1):.0f} p50 {q(.5):.0f} p90 {q(.9):.0f} max {v[-1]:.0f}")
mx = {}
for r in train:
    if r["depth_reads"]:
        k = cls(r["assay"]); mx[k] = max(mx.get(k, 0), int(r["depth_reads"]))
print("  max depth over ALL training views (M):", {k: round(v/1e6) for k, v in mx.items()})
for s in ("val", "blind"):
    for kind in ("targets", "inputs"):
        rows = list(csv.DictReader(open(f"{inv}/{s}_{kind}.tsv"), delimiter="\t"))
        p = "t_" if kind == "targets" else ""
        print(f"\n# {s} {kind}: categorical value in training vocab (known / total)")
        for f in ("lab", "pipeline"):
            known = sum((r[p+f] in vocab.get(f, [])) for r in rows)
            print(f"  {f}: {known}/{len(rows)}", co.Counter(r[p+f] for r in rows if r[p+f] not in vocab.get(f, [])).most_common(3))
        d = [math.log2(max(1, int(r[p+"depth_reads"]))) for r in rows if r[p+"depth_reads"]]
        print(f"  log2 depth: median {st.median(d):.2f} max {max(d):.2f}; z=(x-24)/2 median {(st.median(d)-24)/2:.2f} max {(max(d)-24)/2:.2f}")
        rl = [float(r[p+"read_length"]) for r in rows if r[p+"read_length"]]
        print(f"  read_length: median {st.median(rl)}; z median {(st.median(rl)-75)/50:.2f}")
# full-row categorical check for blind targets from the blind tables (antibody, donor, platform)
bl = {r["measurement_id"]: r for r in R(bl_dir)}
for s, d in (("blind", bl),):
    rows = list(csv.DictReader(open(f"{inv}/{s}_targets.tsv"), delimiter="\t"))
    print(f"\n# {s} targets: antibody/donor/platform/pipeline_version known in vocab")
    for f in ("antibody", "donor", "platform", "pipeline_version"):
        known = sum(d[r["t_measurement_id"]].get(f, "") in vocab.get(f, []) for r in rows)
        print(f"  {f}: {known}/{len(rows)}")
