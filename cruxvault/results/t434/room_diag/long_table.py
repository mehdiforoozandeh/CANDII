"""Long table of per-experiment, per-measure means and bootstrap SDs: the ten published
validation entries (challenge validation table) and miniCANDI recipe variants. Runs on Fir."""
import csv, glob, os, statistics as st, sys
PUB = "/project/def-maxwl/mforooz/ONION/eic/published/13059_2023_2915_MOESM6_ESM.csv"
M = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
OURS = {"frozen_recipe": "/scratch/mforooz/t434/valboard/entry_v2/scores",
        "noceil_w0.625": "/scratch/mforooz/t434/capsweep/cap_inf/scores",
        "w1.0_model_only": "/scratch/mforooz/t434/capsweep/w_1.0/scores",
        "w0.8": "/scratch/mforooz/t434/capsweep/w_0.8/scores",
        "w0.45": "/scratch/mforooz/t434/capsweep/w_0.45/scores",
        "w0.25": "/scratch/mforooz/t434/capsweep/w_0.25/scores",
        "w0.1": "/scratch/mforooz/t434/capsweep/w_0.1/scores",
        "w0.0": "/scratch/mforooz/t434/capsweep/w_0.0/scores"}
d = {}
for r in csv.DictReader(open(PUB)):
    e = r["cell_id"] + r["assay_id"]
    for m in M:
        d.setdefault((e, r["team"], m), {})[int(r["bootstraip_id"])] = float(r[m])
for name, p in OURS.items():
    for f in sorted(glob.glob(p + "/validation_C*M*.tsv")):
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["chrom_set"].startswith("boot"):
                for m in M:
                    d.setdefault((r["experiment"], "miniCANDI:" + name, m), {})[int(r["chrom_set"][4:])] = float(r[m])
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["experiment", "entry", "measure", "mean", "sd_boot", "n_boot"] + [f"b{i}" for i in range(10)])
for (e, t, m), v in sorted(d.items()):
    x = [v[b] for b in sorted(v) if v[b] == v[b]]
    if not x or m == "msevar" or t == "entry":
        continue
    w.writerow([e, t, m, f"{st.mean(x):.6g}", f"{(st.pstdev(x) if len(x) > 1 else 0):.4g}", len(x)] + [f"{v.get(b, float('nan')):.9g}" for b in range(10)])
