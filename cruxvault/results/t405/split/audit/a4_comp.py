"""Checks 4, 6, 7 and characterisation."""
from load import *
from scipy.stats import chi2_contingency
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
df, ct, g = load()
live = df[df.final != "set_aside"]
tr = live[live.final == "train"]
ARMS = ["test_a", "val_groups", "test_b", "val_tracks"]


def sprop(pa, pt):
    d = np.sqrt((pa * (1 - pa) + pt * (1 - pt)) / 2)
    return abs(pa - pt) / d if d > 0 else 0.0


print("== check 7: measurements per assay per arm (non-control for B arms)")
t = pd.crosstab(live.assay, live.final)[["train"] + ARMS]
print(t.to_string())
cells = live[live.final.isin(["test_b", "val_tracks"])].groupby(["final", "assay"]).cell_key.nunique().unstack(0)
print("distinct held-out cells (cell type x assay) per assay:\n", cells.to_string())
print("test cell types per assay (test_a):", live[live.final == "test_a"].groupby("assay").cell_key.nunique().to_dict())
print("== check 4: assay composition chi2 and per-assay SMD")
for arm in ARMS:
    T = tr if arm in ("test_a", "val_groups") else tr[tr.assay != "control"]
    A = live[live.final == arm]
    tab = pd.crosstab(pd.concat([A.assay, T.assay]), ["arm"] * len(A) + ["train"] * len(T))
    c2, p, dof, _ = chi2_contingency(tab)
    sm = {a: round(sprop((A.assay == a).mean(), (T.assay == a).mean()), 2) for a in tab.index}
    worst = sorted(sm.items(), key=lambda x: -x[1])[:4]
    print(arm, f"chi2={c2:.1f} dof={dof} p={p:.2g}", "worst SMD:", worst)
    for c in ["cls", "lineage"]:
        tab = pd.crosstab(pd.concat([A[c], T[c]]), ["arm"] * len(A) + ["train"] * len(T))
        c2, p, dof, _ = chi2_contingency(tab)
        pr = (tab / tab.sum()).round(3)
        print("  ", c, f"chi2={c2:.1f} p={p:.2g}", pr.to_dict())
print("== Test B characterisation: training assays kept per held-out cell type")
kept = tr[tr.assay != "control"].groupby("cell_key").assay.nunique()
for arm in ["test_b", "val_tracks"]:
    ck = live[live.final == arm].cell_key.unique()
    k = kept.reindex(ck).fillna(0)
    cellsn = live[live.final == arm].groupby("cell_key").assay.nunique()
    print(arm, "cell types", len(ck), "kept-assay quantiles", k.quantile([0, .1, .25, .5, .75, 1]).to_dict(), "| cell types with <=3 kept:", int((k <= 3).sum()),
          "| held-out cells in cell types with >=8 kept:", int(cellsn[k[k >= 8].index].sum()), "of", int(cellsn.sum()))
# how characterised is each test_a cell type (number of non-control assays)
for arm in ["test_a", "val_groups"]:
    n = live[(live.final == arm) & (live.assay != "control")].groupby("cell_key").assay.nunique()
    print(arm, "assays per held-out cell type quantiles", n.quantile([0, .25, .5, .75, 1]).to_dict(), "| <=2:", int((n <= 2).sum()))
print("== check 6: set-aside composition vs all")
sa = df[df.final == "set_aside"]
for c in ["assay", "lineage", "cls", "source", "project", "lab", "run_type", "rl_bin", "base_source"]:
    p_sa = sa[c].value_counts(normalize=True); p_all = df[c].value_counts(normalize=True)
    frac = (sa[c].value_counts() / df[c].value_counts()).dropna().sort_values(ascending=False)
    big = frac[df[c].value_counts().reindex(frac.index) >= 20].head(5).round(3)
    print(c, "| highest set-aside fraction among levels with >=20:", big.to_dict())
print("set-aside by group (top):", sa.groupby("group_id").size().sort_values(ascending=False).head(8).to_dict())
print("set-aside cell types fully lost (no live measurement):", sorted(set(sa.cell_key) - set(live.cell_key)))
grp_lost = sa.groupby("group_id").size() / df.groupby("group_id").size()
print("groups losing >=40%:", grp_lost[grp_lost >= 0.4].round(2).to_dict())
