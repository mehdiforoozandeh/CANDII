"""Check 1: pooled and within-assay covariate balance, arm vs train."""
from load import *
df, ct, g = load()
live = df[df.final != "set_aside"].copy()
ARMS = ["test_a", "val_groups", "test_b", "val_tracks"]
CAT = ["run_type", "rl_bin", "lab", "source", "project", "platform", "pipe", "base_source", "assay_class", "assay", "centre"]


def sprop(pa, pt):
    d = np.sqrt((pa * (1 - pa) + pt * (1 - pt)) / 2)
    return abs(pa - pt) / d if d > 0 else 0.0


def snum(a, t):
    a, t = a.dropna(), t.dropna()
    if len(a) < 2 or len(t) < 2: return np.nan
    sd = np.sqrt((a.var() + t.var()) / 2)
    return abs(a.mean() - t.mean()) / sd if sd > 0 else 0.0


tr_all = live[live.final == "train"]
tr_nc = tr_all[tr_all.assay != "control"]
pooled = []
for arm in ARMS:
    A = live[live.final == arm]
    T = tr_all if arm in ("test_a", "val_groups") else tr_nc
    pooled.append(dict(cov="log10_depth", level="mean", arm=arm, n_arm=len(A), v_arm=A.log10_depth.mean(), v_tr=T.log10_depth.mean(), smd=snum(A.log10_depth, T.log10_depth)))
    for c in CAT:
        lv = set(T[c]) | set(A[c])
        for l in lv:
            pa, pt = (A[c] == l).mean(), (T[c] == l).mean()
            pooled.append(dict(cov=c, level=l, arm=arm, n_arm=len(A), n_lvl_arm=int((A[c] == l).sum()), n_lvl_tr=int((T[c] == l).sum()), v_arm=pa, v_tr=pt, smd=sprop(pa, pt)))
P = pd.DataFrame(pooled)
P.to_csv(OUT + "pooled_balance.tsv", sep="\t", index=False)

# within assay
rows = []
for arm in ARMS:
    A0 = live[live.final == arm]
    for assay, A in A0.groupby("assay"):
        T = tr_all[tr_all.assay == assay]
        rows.append(dict(arm=arm, assay=assay, cov="log10_depth", level="mean", n_arm=len(A), n_tr=len(T), n_lvl_arm=len(A), n_lvl_tr=len(T),
                         v_arm=A.log10_depth.mean(), v_tr=T.log10_depth.mean(), smd=snum(A.log10_depth, T.log10_depth)))
        for c in ["run_type", "rl_bin", "lab", "source", "project", "platform", "pipe", "base_source", "centre"]:
            for l in set(A[c]) | set(T[c]):
                na, nt = int((A[c] == l).sum()), int((T[c] == l).sum())
                pa, pt = na / len(A), (nt / len(T) if len(T) else np.nan)
                rows.append(dict(arm=arm, assay=assay, cov=c, level=l, n_arm=len(A), n_tr=len(T), n_lvl_arm=na, n_lvl_tr=nt,
                                 v_arm=pa, v_tr=pt, smd=sprop(pa, pt) if len(T) else np.nan))
W = pd.DataFrame(rows)
W.to_csv(OUT + "within_assay_balance.tsv", sep="\t", index=False)
W["flag_smd"] = (W.n_arm >= 10) & (W.smd > 0.25)
W["flag_absent"] = (W.n_lvl_arm > 0) & (W.n_lvl_tr < 5)
F = W[W.flag_smd | W.flag_absent]
F.to_csv(OUT + "within_assay_flags.tsv", sep="\t", index=False)
print("pooled >0.25 by arm:\n", P[P.smd > 0.25].groupby("arm").size())
print("within flags smd by arm/cov:\n", pd.crosstab(F[F.flag_smd].cov, F[F.flag_smd].arm))
print("within flags absent by arm/cov (n_lvl_arm counted):\n", F[F.flag_absent].groupby(["arm", "cov"]).n_lvl_arm.sum().unstack(0))
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
# worst cases: run_type, rl_bin, depth, base_source, pipe with n_arm>=10
for c in ["run_type", "log10_depth", "rl_bin", "base_source", "pipe", "source", "lab", "platform"]:
    x = W[(W["cov"] == c) & (W.n_arm >= 10)].sort_values("smd", ascending=False).head(12)
    print("\n==", c); print(x[["arm", "assay", "level", "n_arm", "n_tr", "n_lvl_arm", "n_lvl_tr", "v_arm", "v_tr", "smd"]].round(3).to_string(index=False))
