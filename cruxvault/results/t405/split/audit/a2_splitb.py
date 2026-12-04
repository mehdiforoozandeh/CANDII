"""Checks 2 and 3: Split B per held-out cell vs same-assay train and same-cell-type train; near-duplicates; average-baseline support."""
from load import *
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
df, ct, g = load()
live = df[df.final != "set_aside"].copy()
tr = live[live.final == "train"]
trnc = tr[tr.assay != "control"]
COV = ["run_type", "rl_bin", "base_source", "source", "pipe", "lab", "platform"]
out = []
for arm in ["test_b", "val_tracks"]:
    for _, x in live[live.final == arm].iterrows():
        sa = tr[tr.assay == x.assay]
        sc = trnc[trnc.cell_key == x.cell_key]
        rec = dict(arm=arm, mid=x.measurement_id, cell=x.cell_key, assay=x.assay, group=x.group_id, n_assay_tr=len(sa), n_ct_tr=len(sc))
        for c in COV:
            rec[c] = x[c]
            rec[c + "_fa"] = (sa[c] == x[c]).mean() if len(sa) else np.nan
            rec[c + "_nc"] = int((sc[c] == x[c]).sum())
        # same assay in another train cell type of same group
        sg = sa[(sa.group_id == x.group_id) & (sa.cell_key != x.cell_key)]
        rec["n_same_group_same_assay_tr"] = len(sg)
        rec["n_same_group_ct_same_assay"] = sg.cell_key.nunique()
        # same donor same assay in train (other cell type)
        rec["same_donor_same_assay_tr"] = int(((sa.donor == x.donor) & (sa.donor != "") & (sa.cell_key != x.cell_key)).sum())
        out.append(rec)
B = pd.DataFrame(out)
B.to_csv(OUT + "splitb_cells.tsv", sep="\t", index=False)
for c in ["run_type", "rl_bin", "base_source", "source"]:
    rare = (B[c + "_fa"] < 0.10)
    novel_ct = B[c + "_nc"] == 0
    B["eic_" + c] = rare & novel_ct
    print(c, "rare(<10% of same-assay train) & absent in same cell type's train:",
          B.groupby("arm")["eic_" + c].sum().to_dict(), "| absent in cell type only:", B[novel_ct].groupby("arm").size().to_dict())
B["eic_any"] = B[["eic_run_type", "eic_rl_bin", "eic_base_source", "eic_source"]].any(axis=1)
B["eic_proc"] = B[["eic_run_type", "eic_rl_bin"]].any(axis=1)
print("any:", B.groupby("arm").eic_any.sum().to_dict(), "run_type or rl_bin:", B.groupby("arm").eic_proc.sum().to_dict(), "of", B.groupby("arm").size().to_dict())
print(B[B.eic_any][["arm", "cell", "assay", "run_type", "run_type_fa", "run_type_nc", "rl_bin", "rl_bin_fa", "rl_bin_nc", "base_source", "base_source_fa", "base_source_nc"]].round(2).to_string(index=False))
# run_type differs from every other training track of the cell type (looser)
print("\nrun_type absent among the cell type's training tracks:", B[B.run_type_nc == 0].groupby("arm").size().to_dict())
print(B[B.run_type_nc == 0].groupby(["arm", "run_type"]).size())
# near-duplicate: same group has another train cell type with same assay
cells = B.groupby(["arm", "cell", "assay"]).agg(nsg=("n_same_group_ct_same_assay", "max"), sd=("same_donor_same_assay_tr", "max")).reset_index()
print("\ncells:", cells.groupby("arm").size().to_dict())
print("cells with >=1 other train cell type of the same group with the same assay:", cells[cells.nsg > 0].groupby("arm").size().to_dict())
print("cells with same donor + same assay in another train cell type:", cells[cells.sd > 0].groupby("arm").size().to_dict())
print("distribution of nsg:", cells.groupby("arm").nsg.describe())
# assay support
print("\nmin same-assay training tracks for test_b rows:", B.groupby(["arm", "assay"]).n_assay_tr.first().unstack(0))
