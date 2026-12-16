"""Which covariates differ between kept measurements of the same unit and assay?
Unit: a cell type (ENCODE, EpiATLAS) or a cell state (ChIP-Atlas). Inputs are scratch outputs of
three_source_split.py and the measurement date table of the PI's supervisor (sprint 28).
Source and lab are descriptive rows here; they are not keys of the cap. The clean-pair table compares the cap rule of
PI row 14 (same donor, technical contrast; columns `kept`) with the earlier rule (columns `kept_old`).
usage: within_pair_covariates.py <all_kept_measurements.tsv> <dates_measurement_dates.tsv>
       <chipatlas_in_scope_experiments.tsv> <encode_epiatlas_dated_pool.tsv> <out_dir>"""
import itertools, sys, numpy as np, pandas as pd
kept, dates, ca, eepool, out = sys.argv[1:6]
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

# ---- clean pairs: two measurements of one unit, assay and split, of the same known donor, that differ in run type,
# read-length bin (both values known) or depth by 2x or more. Noise-floor pair: same known donor, none of these differ.
UNK = {'unknown', '', 'nan', 'None'}
def tdiff(a, b, lenient=False):        # lenient: "unknown" counts as a value (the count quoted in PI row 14)
    d = [lab for k, lab in (('layout', 'run type'), ('rl_bin', 'read length'))
         if a[k] != b[k] and (lenient or (str(a[k]) not in UNK and str(b[k]) not in UNK))]
    if a['reads'] > 0 and b['reads'] > 0 and max(a['reads'], b['reads']) / min(a['reads'], b['reads']) >= 2: d.append('depth')
    return d
def same_donor(a, b): return str(a['donor']) not in UNK and a['donor'] == b['donor']
P = pd.read_csv(eepool, sep='\t', low_memory=False, dtype={'donor': str, 'layout': str, 'rl_bin': str})
Q = pd.read_csv(ca, sep='\t', low_memory=False, dtype={'layout': str})
Q = Q[Q.band != 'undated'].rename(columns={'state': 'unit'}); Q['donor'] = np.nan
Q['rl_bin'] = Q.read_length.map(lambda x: 'unknown' if pd.isna(x) else next((l for h, l in [(36, '<=36'), (50, '37-50'), (75, '51-75'), (100, '76-100'), (150, '101-150')] if x <= h), '>150'))
P = P.rename(columns={'cell_key': 'unit'})
crow = []
for fam, T in [('ENCODE + EpiATLAS', P), ('ChIP-Atlas', Q)]:
    for b in ['train', 'validation', 'test']:
        c = dict(pool=0, old=0, new=0); cl = dict(pool=0, old=0, new=0); tc = dict(pool=0, old=0, new=0); nf = dict(old=0, new=0); nfg = dict(old=0, new=0)
        kinds = dict.fromkeys(['run type', 'read length', 'depth'], 0); n2 = 0
        for _, g in T[T.band == b].groupby(['unit', 'assay']):
            if len(g) < 2: continue
            n2 += 1
            for sel, col in [('pool', None), ('old', 'kept_old'), ('new', 'kept')]:
                rs = g.to_dict('records') if col is None else g[g[col].astype(bool)].to_dict('records')
                prs = list(itertools.combinations(rs, 2))
                cp = [(x, y) for x, y in prs if same_donor(x, y) and tdiff(x, y)]
                c[sel] += bool(cp); cl[sel] += any(same_donor(x, y) and tdiff(x, y, True) for x, y in prs); tc[sel] += any(tdiff(x, y) for x, y in prs)
                if sel != 'pool':
                    f = [1 for x, y in prs if same_donor(x, y) and not tdiff(x, y)]
                    nf[sel] += len(f); nfg[sel] += bool(f)
                if sel == 'new':
                    for k in {t for x, y in cp for t in tdiff(x, y)}: kinds[k] += 1
        don = fam != 'ChIP-Atlas'; na = 'not defined (no donor recorded)'
        R = [('groups with 2 or more measurements', n2, n2, n2),
             ('groups with a technical difference, any donor', tc['pool'], tc['old'], tc['new']),
             ('groups with a clean pair (same donor, technical difference)', c['pool'] if don else na, c['old'] if don else na, c['new'] if don else na),
             ('groups with a clean pair, an unknown run type or read length counted as a value', cl['pool'] if don else na, cl['old'] if don else na, cl['new'] if don else na),
             ('groups with a noise-floor pair (same donor, no technical difference)', '', nfg['old'] if don else na, nfg['new'] if don else na),
             ('noise-floor pairs kept', '', nf['old'] if don else na, nf['new'] if don else na)]
        R += [(f'groups whose kept clean pairs differ in {k}', '', '', v if don else na) for k, v in kinds.items()]
        for k, a_, o_, n_ in R:
            crow.append(dict(split=b, sources=fam, measure=k, pool_before_cap=a_, kept_earlier_rule=o_, kept_same_donor_rule=n_))
CP = pd.DataFrame(crow); CP.to_csv(out + '/within_pair_clean_pairs.tsv', sep='\t', index=False)
print(CP.to_string(index=False))
