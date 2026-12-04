"""Reduce the split audit tables into summary.json (numbers for SPLIT_A/B_BALANCE.md and the deck)."""
import json, os
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../../../.."))
C = os.path.join(REPO, "configs/epi4d_v1")
rd = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
s = rd(f"{C}/split.tsv"); ch = rd(f"{C}/split_changes.tsv")
last = ch.groupby("measurement_id").new_split.last()
s["split"] = [last.get(i, v) for i, v in zip(s.measurement_id, s.split)]
m = rd(f"{C}/measurements.tsv").merge(s[["measurement_id", "split"]])
ct = rd(f"{C}/cell_types.tsv")
m = m.merge(ct[["cell_key", "ontology_source"]], on="cell_key")
m["cancer"] = m.ontology_source.str.startswith("cancer_line")
ARMS = ["train", "test_a", "val_groups", "test_b", "val_tracks", "set_aside"]
out = {"catalogue": {"cell_types": int(ct.cell_key.nunique()), "assays": int(m.assay.nunique()),
                     "measurements": int(len(m)), "buildable": int(len(rd(f"{C}/build_spec.tsv"))), "in_arms": int((m.split != "set_aside").sum())}}
out["arms"] = {a: {"measurements": int((m.split == a).sum()),
                   "cell_types": int(m[m.split == a].cell_key.nunique()),
                   "cancer_share": round(float(m[m.split == a].cancer.mean()), 3)} for a in ARMS}
out["set_aside_by_rule"] = {"catalogue_A40": int(ch.reason.str.contains("A40").sum()) if "reason" in ch else None}
out["set_aside_donor"] = int(((ch.new_split == "set_aside") & ch.reason.str.startswith("donor")).groupby(ch.measurement_id).any().sum())
# per-assay counts in the test arms
out["per_assay"] = {a: {k: int(v) for k, v in m[m.split == a].assay.value_counts().items()} for a in ARMS[:5]}
# POLR2A example
p = m[m.assay == "POLR2A"]
out["polr2a_single_end"] = {a: [int((p[p.split == a].run_type == "SE").sum()), int((p.split == a).sum())] for a in ["train", "test_a"]}
# pooled vs within-assay max SMD per covariate per arm
pb = rd(f"{HERE}/pooled_balance.tsv"); wb = rd(f"{HERE}/within_assay_balance.tsv")
pb["smd"] = pd.to_numeric(pb.smd, errors="coerce"); wb["smd"] = pd.to_numeric(wb.smd, errors="coerce"); wb["n_arm"] = wb.n_arm.astype(int)
covs = ["run_type", "rl_bin", "log10_depth", "base_source", "lab", "platform"]
out["smd"] = {a: {c: {"pooled": round(float(pb[(pb.arm == a) & (pb["cov"] == c)].smd.max()), 2),
                      "within": round(float(wb[(wb.arm == a) & (wb["cov"] == c) & (wb.n_arm >= 10)].smd.max()), 2)}
                  for c in covs} for a in ["test_a", "val_groups", "test_b", "val_tracks"]}
nl = rd(f"{HERE}/within_assay_null.tsv")
nl["obs"] = nl.obs.astype(float); nl["null95_cluster"] = nl.null95_cluster.astype(float)
out["null_exceed"] = {a: int((nl[nl.arm == a].obs > nl[nl.arm == a].null95_cluster).sum()) for a in ["test_a", "val_groups", "test_b", "val_tracks"]}
out["null_cells"] = {a: int((nl.arm == a).sum()) for a in ["test_a", "val_groups", "test_b", "val_tracks"]}
nd = rd(f"{HERE}/neardup_groups.tsv"); nd["n"] = nd.n.astype(int)
out["near_dup"] = {a: [int(nd[(nd.arm == a) & (nd.has == "True")].n.sum()), out["arms"][a]["measurements"]] for a in ["test_a", "val_groups"]}
sb = rd(f"{HERE}/splitb_siblings.tsv"); sb["sg"] = sb.sg.astype(int); sb["sgd"] = sb.sgd.astype(int)
tb = sb[sb.arm == "test_b"]
out["test_b_sibling"] = {"cells": int(len(tb)), "with_same_group_same_assay": int((tb.sg > 0).sum()), "also_same_donor": int((tb.sgd > 0).sum())}
sn = rd(f"{HERE}/strict_neardup.tsv").merge(nd[["arm", "name", "n"]], on=["arm", "name"], how="left")
out["near_dup_strict"] = {"test_a": [int(sn.n.sum()), out["arms"]["test_a"]["measurements"]], "cell_types": int(len(sn)), "unmatched": sn[sn.n.isna()].name.tolist()}
tr = m[(m.split == "train") & (m.assay != "control")]
kept = tr.groupby("cell_key").assay.nunique().reindex(m[m.split == "test_b"].cell_key.unique()).fillna(0)
out["test_b_kept_assays"] = {"median": float(kept.median()), "min": int(kept.min()), "cell_types": int(len(kept)), "le3": int((kept <= 3).sum())}
json.dump(out, open(f"{HERE}/summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1)[:3000])
