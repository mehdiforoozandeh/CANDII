"""Noise floor for within-assay SMD: permute arm labels within assay (measurement-level, and cell-type-level cluster permutation)."""
from load import *
rng = np.random.default_rng(0)
df, ct, g = load()
live = df[df.final != "set_aside"]
tr = live[live.final == "train"]
COV = ["run_type", "rl_bin", "base_source", "source", "lab", "platform", "pipe"]


def maxsmd(A, T, c):
    if c == "log10_depth":
        a, t = A[c].dropna(), T[c].dropna()
        sd = np.sqrt((a.var() + t.var()) / 2); return abs(a.mean() - t.mean()) / sd if sd > 0 else 0
    best = 0
    for l in set(A[c]) | set(T[c]):
        pa, pt = (A[c] == l).mean(), (T[c] == l).mean()
        d = np.sqrt((pa * (1 - pa) + pt * (1 - pt)) / 2)
        if d > 0: best = max(best, abs(pa - pt) / d)
    return best


rows = []
for arm in ["test_a", "val_groups", "test_b", "val_tracks"]:
    for assay, A in live[live.final == arm].groupby("assay"):
        if len(A) < 10: continue
        T = tr[tr.assay == assay]
        pool = pd.concat([A, T]); n = len(A)
        cts = pool.cell_key.unique()
        for c in ["run_type", "rl_bin", "log10_depth", "base_source", "lab", "platform"]:
            obs = maxsmd(A, T, c)
            null_m, null_c = [], []
            for _ in range(200):
                idx = rng.permutation(len(pool)); null_m.append(maxsmd(pool.iloc[idx[:n]], pool.iloc[idx[n:]], c))
                # cluster: draw whole cell types until >= n measurements
                order = rng.permutation(cts); sel = []; k = 0
                for cc in order:
                    sel.append(cc); k += (pool.cell_key == cc).sum()
                    if k >= n: break
                m = pool.cell_key.isin(sel); null_c.append(maxsmd(pool[m], pool[~m], c))
            rows.append(dict(arm=arm, assay=assay, cov=c, n=n, obs=obs, null95_meas=np.quantile(null_m, .95), null95_cluster=np.quantile(null_c, .95),
                             p_cluster=(np.array(null_c) >= obs).mean()))
R = pd.DataFrame(rows)
R.to_csv(OUT + "within_assay_null.tsv", sep="\t", index=False)
R["exceeds_cluster95"] = R.obs > R.null95_cluster
print(R.groupby(["arm", "cov"]).exceeds_cluster95.sum().unstack().to_string())
print("cells tested per arm:", R.groupby("arm").assay.nunique().to_dict())
pd.set_option("display.width", 250)
print(R[R.exceeds_cluster95 & R["cov"].isin(["run_type", "rl_bin", "log10_depth", "base_source"])].sort_values("obs", ascending=False).round(2).to_string(index=False))
