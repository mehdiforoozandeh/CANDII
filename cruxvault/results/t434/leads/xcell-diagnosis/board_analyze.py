"""Cross-cell diagnosis, confirmation: boards of the capped rendering.
Run from the repo root after pulling the score files:
  rsync -a -e 'ssh -o BatchMode=yes' fir:/scratch/mforooz/t434/leads/xcell-diagnosis/board/ <this folder>/board/ --include='*/' --include='validation_C*M*.tsv' --exclude='*'
  rsync -a -e 'ssh -o BatchMode=yes' fir:/scratch/mforooz/t434/leads/xcell-diagnosis/pilot/ <this folder>/pilot/
Genome-wide arms (frozen scorer): the field is the ten published entries plus one arm of ours, as room_diag/board_analysis.py.
Pilot arms: projected to the genome-wide board by the method on record (design lead's board_analyze.py): each genome-wide
bootstrap value of the reference arm is multiplied by pilot(arm) / pilot(reference) (errors) or shifted (correlations).
Writes board_gw.tsv, board_gw_per_experiment.tsv, board_gw_groups.tsv, board_pilot.tsv, board_check.tsv."""
import csv, glob, math, os, sys
import numpy as np, pandas as pd
H = "cruxvault/results/t434/leads/xcell-diagnosis/"; RD = "cruxvault/results/t434/room_diag/"
sys.path.insert(0, RD)
import board_analysis as BA
M8, HIB = BA.M8, BA.HIB
FIVE = ["C25M21", "C31M25", "C46M21", "C34M32", "C18M21"]; PE = "C25M26"
STORED = "miniCANDI:w1.0_model_only"
gw = sorted(os.path.basename(p) for p in glob.glob(H + "board/*") if len(glob.glob(p + "/scores/validation_C*M*.tsv")) >= 43)
part = {os.path.basename(p): len(glob.glob(p + "/scores/validation_C*M*.tsv")) for p in glob.glob(H + "board/*")}
print("genome-wide arms complete:", gw, "| files per arm:", part)
chk = []
for a in gw:
    for f in sorted(glob.glob(H + f"board/{a}/scores/validation_C*M*.tsv")):
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["chrom_set"].startswith("boot"):
                for m in M8:
                    BA.arr.setdefault((r["experiment"], "ours:" + a, m), np.full(10, np.nan))[int(r["chrom_set"][4:])] = float(r[m])
    for e in BA.exps:   # the two experiments filled with the plain average: as in the stored board
        for m in M8:
            if (e, "ours:" + a, m) not in BA.arr:
                BA.arr[(e, "ours:" + a, m)] = BA.arr[(e, STORED, m)]
if "rec_frozen" in gw:
    d = [abs(BA.arr[(e, "ours:rec_frozen", m)] / BA.arr[(e, STORED, m)] - 1).max() for e in BA.exps for m in M8]
    chk.append(dict(check="baseline on the new code path against the stored model-alone board, largest relative difference over experiments, measures and resamples", value=max(d)))
def summarize(key, label, kind):
    F = BA.field(key); me = F.groupby("entry").squashed.mean(); riv = me.drop(key)
    o = F[F.entry == key].set_index("experiment")
    return dict(arm=label, kind=kind, board_mean=me[key], rank=int((me < me[key]).sum()) + 1, best_rival=riv.idxmin(), best_rival_value=riv.min(),
                gap_to_best_rival=me[key] - riv.min(), avocado=me.get("Avocado_p0", np.nan)), o
rows, per = [], {}
r0, per["stored model alone"] = summarize(STORED, "stored model alone (recorded depth, frozen shrinkage)", "genome-wide, stored")
rows.append(r0)
for a in gw:
    r, per[a] = summarize("ours:" + a, a, "genome-wide, frozen scorer"); rows.append(r)
# pilot arms
pf = sorted(glob.glob(H + "pilot/C*M*.tsv"))
if pf:
    P = pd.concat([pd.read_csv(f, sep="\t") for f in pf]); P = P[P.chrom_set == "pooled"].set_index(["arm", "track"])
    tracks = sorted(P.loc["model_rec"].index); print("pilot experiments:", len(tracks))
    P.reset_index().to_csv(H + "board_pilot.tsv", sep="\t", index=False)
    def project(arm, ref_pilot, ref_gw, key):
        for e in BA.exps:
            for m in M8:
                base = BA.arr[(e, ref_gw, m)]
                if e not in tracks: BA.arr[(e, key, m)] = base; continue
                x, y = P.loc[(arm, e), m], P.loc[(ref_pilot, e), m]
                BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    for arm in sorted(P.index.get_level_values(0).unique()):
        project(arm, "model_rec", STORED, "proj:" + arm)
        r, per["projected " + arm] = summarize("proj:" + arm, arm, "pilot chromosomes, projected from the stored model-alone board"); rows.append(r)
    for a, pa in (("cap_frozen", "model_cap"), ("cap_train", "model_cap_train"), ("cap_none", "model_cap_none")):
        if a in gw:
            chk.append(dict(check=f"projection error: projected minus genome-wide board mean, {a}", value=per["projected " + pa].squashed.mean() * 0 + [x for x in rows if x["arm"] == pa][0]["board_mean"] - [x for x in rows if x["arm"] == a][0]["board_mean"]))
B = pd.DataFrame(rows)
base = per["rec_frozen"] if "rec_frozen" in per else per["stored model alone"]
ex = [e for e in base.index if e not in ("C34M02", "C50M02")]; oth = [e for e in ex if e not in FIVE]
def se(x): return x.std(ddof=1) / math.sqrt(len(x))
G = []
for i, r in B.iterrows():
    k = r.arm if r.arm in per else ("projected " + r.arm if "projected " + r.arm in per else "stored model alone")
    o = per[k]; d = o.squashed - base.squashed
    B.loc[i, "change_all43"] = d[ex].mean(); B.loc[i, "se_all43"] = se(d[ex]); B.loc[i, "n_better"] = int((d[ex] < -1e-9).sum()); B.loc[i, "n_worse"] = int((d[ex] > 1e-9).sum())
    B.loc[i, "change_five"] = d[FIVE].mean(); B.loc[i, "se_five"] = se(d[FIVE]); B.loc[i, "change_other38"] = d[oth].mean(); B.loc[i, "se_other38"] = se(d[oth])
    B.loc[i, "paired_end_H3K9ac_value"] = o.squashed[PE]; B.loc[i, "paired_end_H3K9ac_combined_rank"] = o.combined[PE]
    g = pd.Series({e: BA.group(e) for e in o.index})
    for gg in sorted(g.unique()):
        idx = g.index[g == gg]; G.append(dict(arm=r.arm, kind=r.kind, group=gg, n=len(idx), board_mean=o.squashed[idx].mean(), change=d[idx].mean(), se=se(d[idx]) if len(idx) > 1 else np.nan))
    per[k] = o.assign(arm=r.arm)
B.round(4).to_csv(H + "board_gw.tsv", sep="\t", index=False)
pd.DataFrame(G).round(4).to_csv(H + "board_gw_groups.tsv", sep="\t", index=False)
pd.concat([v.reset_index()[["arm", "experiment", "combined", "squashed"]] for k, v in per.items() if "arm" in v]).round(4).to_csv(H + "board_gw_per_experiment.tsv", sep="\t", index=False)
pd.DataFrame(chk).to_csv(H + "board_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 280); pd.set_option("display.max_colwidth", 70); pd.set_option("display.max_rows", 400)
print(B.round(4).to_string()); print(pd.DataFrame(chk).to_string())
print(pd.DataFrame(G).pivot_table(index="arm", columns="group", values="board_mean").round(3).to_string())
