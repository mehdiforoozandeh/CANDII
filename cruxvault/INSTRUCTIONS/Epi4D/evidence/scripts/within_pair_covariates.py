"""Which covariates differ between kept measurements of the same unit and assay?
Unit: a cell type (ENCODE, EpiATLAS) or a cell state (ChIP-Atlas). Inputs are scratch outputs of
three_source_split.py and the measurement date table of the PI's supervisor (sprint 28).
usage: within_pair_covariates.py <all_kept_measurements.tsv> <dates_measurement_dates.tsv>
       <chipatlas_in_scope_experiments.tsv> <out_dir>"""
import sys, numpy as np, pandas as pd
kept, dates, ca, out = sys.argv[1:5]
K = pd.read_csv(kept, sep='\t', low_memory=False)
D = pd.read_csv(dates, sep='\t', low_memory=False)
D['id'] = D.source + '|' + D.exp_id
C = pd.read_csv(ca, sep='\t', low_memory=False).rename(columns={'exp_id': 'id'})
K = K.merge(D[['id', 'lab', 'donor', 'platform', 'rfa']], on='id', how='left').merge(C[['id', 'pct_dup', 'study']], on='id', how='left')
K['year'] = pd.to_datetime(K.date).dt.year
K['fam'] = np.where(K.source == 'ChIP-Atlas', 'ChIP-Atlas', 'ENCODE + EpiATLAS')

def differs(g, col):                       # categorical: more than one known value; NaN is ignored
    v = g[col].dropna().unique(); return len(v) > 1
def ratio(g, col):
    v = g[col].dropna(); v = v[v > 0]
    return v.max() / v.min() if len(v) > 1 else np.nan

CAT = {'ENCODE + EpiATLAS': ['source', 'lab', 'donor', 'platform', 'layout', 'read_length', 'year'],
       'ChIP-Atlas': ['layout', 'read_length', 'year']}
rows, detail = [], []
for scope, sel in [('train', K.band == 'train'), ('all splits', K.band.notna())]:
    for fam, cats in CAT.items():
        S = K[sel & (K.fam == fam)]
        G = [g for _, g in S.groupby(['unit', 'assay']) if len(g) > 1]
        n = len(G); nm = sum(len(g) for g in G)
        flags = pd.DataFrame({c: [differs(g, c) for g in G] for c in cats})
        r = pd.Series([ratio(g, 'reads') for g in G])
        flags['depth by 2x or more'] = (r >= 2).values
        flags['depth by 1.25x or more'] = (r >= 1.25).values
        known = {c: np.mean([g[c].notna().sum() > 1 for g in G]) for c in cats}
        known['depth by 2x or more'] = known['depth by 1.25x or more'] = r.notna().mean()
        base = dict(scope=scope, sources=fam, groups_with_2plus=n, measurements_in_them=nm,
                    all_groups=S.groupby(['unit', 'assay']).ngroups, all_measurements=len(S))
        for c in flags.columns:
            rows.append(dict(base, covariate=c, groups_differ=int(flags[c].sum()), share=round(flags[c].mean(), 3),
                             share_of_groups_with_2plus_known_values=round(known[c], 3)))
        core = [c for c in flags.columns if c != 'depth by 1.25x or more']
        nd = flags[core].sum(axis=1)
        pat = flags[core].apply(lambda x: ' + '.join([c for c in core if x[c]]) or 'none of these', axis=1)
        for p, k in pat.value_counts().head(6).items():
            detail.append(dict(scope=scope, sources=fam, pattern=p, groups=int(k), share=round(k / n, 3)))
        rows.append(dict(base, covariate='median depth ratio, max over min', groups_differ='', share=round(r.median(), 2),
                         share_of_groups_with_2plus_known_values=round(r.notna().mean(), 3)))
        rows.append(dict(base, covariate='no listed covariate differs', groups_differ=int((nd == 0).sum()), share=round((nd == 0).mean(), 3),
                         share_of_groups_with_2plus_known_values=''))
pd.DataFrame(rows).to_csv(out + '/within_pair_covariates.tsv', sep='\t', index=False)
pd.DataFrame(detail).to_csv(out + '/within_pair_patterns.tsv', sep='\t', index=False)
R = pd.DataFrame(rows)
for (sc, f), g in R.groupby(['scope', 'sources'], sort=False):
    print(f"\n== {sc} | {f}: {g.groups_with_2plus.iloc[0]} of {g.all_groups.iloc[0]} groups hold 2+ measurements ({g.measurements_in_them.iloc[0]} of {g.all_measurements.iloc[0]} measurements)")
    print(g[['covariate', 'groups_differ', 'share', 'share_of_groups_with_2plus_known_values']].to_string(index=False))
print(pd.DataFrame(detail).to_string(index=False))
