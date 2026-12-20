"""Epi4D build step C1: the build list, the redrawn split by date, and the CAM counts (BUILD_PLAN.md section 4).

Metadata only; runs on the laptop in about a minute.

    PYTHONPATH=src python tools/epi4d_build/c1_catalogue.py            # writes configs/epi4d_build/

Inputs (configs/epi4d_build/inputs/, provenance in inputs/README.md):
  chipatlas_in_scope_experiments.tsv.gz  per-experiment table of the R6 run of
                                         evidence/scripts/three_source_split.py (12,255 rows; its kept/band/state
                                         equal evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz, asserted)
  measurement_dates.tsv.gz               Max's sprint 28 ENCODE + EpiATLAS pool with dates (12,140 rows)
  leak_targets.tsv.gz                    ENCODE experiment and GEO sample ids of the Enformer and Borzoi target lists
  ena_run_metadata_c1.tsv                ENA run metadata (portal search) of route G tracks and tracks with no read length
Repo tables: the survey (BigDataSet-Dec01/metadata/1_survey_all_experiments.tsv.gz), the R6 tables, and
conversion_check/results/fresh2_kept_readlength.tsv (ENA layout, mean read length, Mint-ChIP-seq text flag).

Rules (VISION.md sections 4, 4a, 5, 12; DECISIONS rulings 3, 6, 12, 14, 20, 30, agent rows a, b, d, k, l, o, q, al, an):
  1. reproduce R6 exactly (scope and cap) before changing anything; assert it
  2. remove the 6 tracks of agent row al and every Mint-ChIP-seq experiment from the pool
  3. leak joins: a validation or test experiment whose ENCODE accession (EpiATLAS: through a read-set link to an
     ENCODE record) or GEO sample is in the Enformer or Borzoi targets leaves the pool
  4. scope again (3 or more non-control panel assays per cell state, over all dates), then the cap of 3 inside each
     band with contrast_cap (copied verbatim from three_source_split.py)
"""
import collections, itertools, json, os, re, sys
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
EPI = os.path.join(ROOT, 'cruxvault', 'INSTRUCTIONS', 'Epi4D')
OUT = os.path.join(ROOT, 'configs', 'epi4d_build')
INP = os.path.join(OUT, 'inputs')
T1, T2 = pd.Timestamp('2018-07-12'), pd.Timestamp('2020-01-01')
BANDS = ['train', 'validation', 'test']
PANEL = ['DNase-seq', 'ATAC-seq', 'H3K4me1', 'H3K4me3', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K9me3', 'H3K4me2',
         'H3K9ac', 'H3K79me2', 'H2AFZ', 'H4K20me1', 'CTCF', 'POLR2A', 'control']
ROUTE_G = {'ATAC-seq', 'DNase-seq'}
DROP_AL = {'SRX9350344', 'SRX9350345', 'SRX9350346', 'SRX4001798', 'SRX4001802', 'SRX4001804'}  # agent row al
MINT = re.compile(r'mint[- ]?chip', re.I)                                     # agent row ak text rule
LOG = []


def say(*a):
    s = ' '.join(str(x) for x in a); LOG.append(s); print(s, flush=True)


def band(d):
    return np.where(d.isna(), 'undated', np.where(d < T1, 'train', np.where(d < T2, 'validation', 'test')))


# ---------------------------------------------------------------- cap: copied verbatim from three_source_split.py
def rl_bin(x):
    if pd.isna(x): return 'unknown'
    for hi, lab in [(36, '<=36'), (50, '37-50'), (75, '51-75'), (100, '76-100'), (150, '101-150')]:
        if x <= hi: return lab
    return '>150'


TECH = ['layout', 'rl_bin', 'depth_bin']
UNKNOWN = {'unknown', '', 'nan', 'None', 'NA'}


def depth_bin(x):
    return 'unknown' if pd.isna(x) or x <= 0 else str(int(np.floor(np.log2(x))))


def tvals(r):
    return {(k, r[k]) for k in TECH if str(r[k]) not in UNKNOWN and not pd.isna(r[k])}


def tech_diff(a, b):
    d = [k for k in ('layout', 'rl_bin') if str(a[k]) not in UNKNOWN and str(b[k]) not in UNKNOWN and a[k] != b[k]]
    x, y = a['reads'], b['reads']
    if x > 0 and y > 0 and max(x, y) / min(x, y) >= 2: d.append('depth')
    return d


def known_donor(r):
    return 'donor' in r and str(r['donor']) not in UNKNOWN and not pd.isna(r['donor'])


def clean_pair(a, b):
    return known_donor(a) and known_donor(b) and a['donor'] == b['donor'] and bool(tech_diff(a, b))


def depth_ratio(rows):
    v = [r['reads'] for r in rows if r['reads'] > 0]
    return max(v) / min(v) if len(v) > 1 else 1.0


def contrast_cap(df, unit, cap=3, use_donor=True):
    keep = []
    for _, g in df.sort_values('id').groupby([unit, 'assay', 'band'], sort=True):
        if len(g) <= cap:
            keep += list(g.id); continue
        rows = g.to_dict('records'); picked = []
        ok = clean_pair if use_donor else (lambda a, b: bool(tech_diff(a, b)))
        by_d = collections.defaultdict(list)
        for r in rows:
            if not use_donor: by_d['the whole cell state'].append(r)
            elif known_donor(r): by_d[r['donor']].append(r)
        best = None
        for d, rs in by_d.items():
            if not any(ok(a, b) for a, b in itertools.combinations(rs, 2)): continue
            for sub in itertools.combinations(rs, min(cap, len(rs))):
                if not any(ok(a, b) for a, b in itertools.combinations(sub, 2)): continue
                sc = (-len(set().union(*(tvals(r) for r in sub))), -depth_ratio(sub), tuple(sorted(r['id'] for r in sub)))
                if best is None or sc < best[0]: best = (sc, list(sub))
        if best is not None:
            picked = best[1]
        elif use_donor and not any(tech_diff(a, b) for a, b in itertools.combinations(rows, 2)):
            big = [(-len(rs), min(r['id'] for r in rs), d) for d, rs in by_d.items() if len(rs) >= 2]
            if big:
                d = min(big)[2]; picked = sorted(by_d[d], key=lambda r: r['id'])[:cap]
            else:
                picked = sorted(rows, key=lambda r: r['id'])[:cap]
        while len(picked) < cap:
            have = set().union(*(tvals(r) for r in picked)) if picked else set()
            donors = {r['donor'] for r in picked if use_donor and known_donor(r)}
            pid = {r['id'] for r in picked}
            nxt = min((r for r in rows if r['id'] not in pid),
                      key=lambda r: (-len(tvals(r) - have), not (use_donor and known_donor(r) and r['donor'] in donors), r['id']))
            picked.append(nxt)
        keep += [r['id'] for r in picked]
    return set(keep)


# ---------------------------------------------------------------- the two pipelines (ChIP-Atlas, ENCODE + EpiATLAS)
def ca_select(cs, removed_ids):
    """scope (3+ non-control panel assays per state, over all dates, undated included) then the cap inside each band."""
    p = cs[~cs.exp_id.isin(removed_ids)].copy()
    n_as = p[p.assay != 'control'].groupby('state').assay.nunique()
    scope = set(n_as[n_as >= 3].index)
    p['in_scope'] = p.state.isin(scope)
    d = p[p.in_scope & (p.band != 'undated')].copy()
    kept = contrast_cap(d, 'state', use_donor=False)
    p['kept'] = p.exp_id.isin(kept)
    return p


def ep_select(pool, removed_ids):
    p = pool[~pool.id.isin(removed_ids)].copy()
    d = p[p.band != 'undated'].copy()
    p['kept'] = p.id.isin(contrast_cap(d, 'cell_key'))
    return p


def main():
    # ---------------------------------------------------------------- load
    cs = pd.read_csv(os.path.join(INP, 'chipatlas_in_scope_experiments.tsv.gz'), sep='\t')
    cs['date'] = pd.to_datetime(cs.date); cs['id'] = cs.exp_id
    cs['rl_bin'] = cs.read_length.map(rl_bin); cs['depth_bin'] = cs.reads.map(depth_bin)
    r6 = pd.read_csv(os.path.join(EPI, 'evidence', 'tables', 'R6_chipatlas_in_scope_experiments.tsv.gz'), sep='\t')
    r6s = pd.read_csv(os.path.join(EPI, 'evidence', 'tables', 'R6_chipatlas_in_scope_states.tsv.gz'), sep='\t')
    r6 = r6.merge(r6s, on='state_id')
    j = r6.merge(cs[['exp_id', 'state', 'band', 'kept']], on='exp_id', suffixes=('', '_in'))
    assert len(j) == len(r6) == len(cs) == 12255
    assert (j.state == j.state_in).all() and (j.band == j.band_in).all() and (j.kept == j.kept_in.astype(int)).all()
    sid = dict(zip(r6s.state, r6s.state_id))

    pool = pd.read_csv(os.path.join(INP, 'measurement_dates.tsv.gz'), sep='\t', low_memory=False)
    pool['date'] = pd.to_datetime(pool.date); pool['band'] = band(pool.date)
    pool['id'] = pool.source + '|' + pool.exp_id
    pool['depth_reads'] = pd.to_numeric(pool.depth_reads, errors='coerce'); pool['read_length'] = pd.to_numeric(pool.read_length, errors='coerce')
    for c in ['lab', 'layout', 'rl_bin', 'donor']: pool[c] = pool[c].fillna('unknown')
    pool['reads'] = pool.depth_reads; pool['depth_bin'] = pool.reads.map(depth_bin)

    surv = pd.read_csv(os.path.join(EPI, '..', 'BigDataSet-Dec01', 'metadata', '1_survey_all_experiments.tsv.gz'), sep='\t', low_memory=False)
    sca = surv[surv.source == 'ChIP-Atlas'].drop_duplicates('exp_id').set_index('exp_id')
    rl = pd.read_csv(os.path.join(EPI, 'conversion_check', 'results', 'fresh2_kept_readlength.tsv'), sep='\t').set_index('experiment_accession')

    # ---------------------------------------------------------------- step 1: reproduce R6
    base_ca = ca_select(cs, set())
    assert (base_ca.set_index('exp_id').kept == cs.set_index('exp_id').kept.astype(bool)).all()
    base_ep = ep_select(pool, set())
    cnt = base_ep[base_ep.kept].groupby('band').size().to_dict()
    assert cnt == {'train': 4051, 'validation': 601, 'test': 1320}, cnt
    say('step 1: R6 reproduced: ChIP-Atlas kept', int(base_ca.kept.sum()), '; ENCODE + EpiATLAS kept', cnt)

    # ---------------------------------------------------------------- step 2: drops (row al, Mint-ChIP-seq)
    removed = {}                                    # exp id -> reason
    for x in DROP_AL:
        removed[x] = 'agent row al: runs of strongly variable read length (mean read length >5% off the listed length)'
    text = sca.reindex(cs.exp_id).ena_blob.astype(str)
    mint_ids = set(cs.exp_id[text.str.contains(MINT).values]) | set(rl.index[rl.mint_text == 1])
    for x in mint_ids:
        removed[x] = 'ruling 20: Mint-ChIP-seq (text rule of agent row ak)'
    say('step 2: Mint-ChIP-seq experiments among the 12,255 in scope:', len(mint_ids), sorted(mint_ids)[:20])

    # ---------------------------------------------------------------- step 3: leak joins
    lt = pd.read_csv(os.path.join(INP, 'leak_targets.tsv.gz'), sep='\t')
    enc_t = set(lt[lt.kind == 'ENCSR'].id); gsm_t = set(lt[lt.kind == 'GSM'].id)
    # ENCODE accession join; EpiATLAS through the read-set component of the survey
    comp = surv.groupby('component').uid.agg(list)
    uid_comp = dict(zip(surv.uid, surv.component))

    def enc_accs(uid):
        return {u.split('|', 1)[1] for u in comp.get(uid_comp.get(uid, uid), [uid]) if u.startswith('ENCODE|')}

    pool['leak_ids'] = pool.id.map(lambda u: ';'.join(sorted(enc_accs(u) & enc_t)))
    cs['gsms'] = sca.reindex(cs.exp_id).gsm.astype(str).values
    cs['leak_ids'] = cs.gsms.map(lambda g: ';'.join(sorted({x for x in g.split(';') if x in gsm_t})))
    LEAK = collections.OrderedDict()
    for name, df in [('ENCODE + EpiATLAS', pool), ('ChIP-Atlas', cs)]:
        for b in BANDS + ['undated']:
            LEAK[f'{name} {b}: experiments in a target list'] = int(((df.band == b) & (df.leak_ids != '')).sum())
    LEAK['ENCODE + EpiATLAS validation/test with a date before 2018-07-12 (date fallback)'] = 0  # by construction of the bands
    LEAK['Borzoi CATlas snATAC targets (222) and FANTOM5/recount3: no ENCODE or GEO id; ChIP-Atlas single-cell libraries are out of scope'] = 'not joinable'
    for df, key in [(pool, 'id'), (cs, 'exp_id')]:
        for x in df[(df.leak_ids != '') & df.band.isin(['validation', 'test'])][key]:
            removed[x] = 'leak join: in the Enformer or Borzoi training targets (VISION section 12)'
    say('step 3: leak joins', json.dumps(LEAK))

    # ---------------------------------------------------------------- step 4: redraw
    new_ca = ca_select(cs, set(removed))
    new_ep = ep_select(pool, set(removed))

    # ---------------------------------------------------------------- ChIP-Atlas build list
    k = new_ca[new_ca.kept].copy()
    k['srx'] = k.exp_id
    k['state_id'] = k.state.map(sid)
    k['route'] = np.where(k.assay.isin(ROUTE_G), 'G', 'F')
    lay_ena = rl.library_layout.reindex(k.exp_id).values
    lay_ca = k.layout.map({'SE': 'SINGLE', 'PE': 'PAIRED'}).values
    k['layout'] = np.where(pd.isna(lay_ena), lay_ca, lay_ena)
    k['layout_source'] = np.where(pd.isna(lay_ena), 'ChIP-Atlas/ENA survey', 'ENA filereport (fresh2_kept_readlength)')
    k['read_length_listed'] = k.read_length
    k['read_length_ena_mean'] = rl.mean_mate_length.reindex(k.exp_id).values
    k['variable_read_length'] = rl.variable_read_length.reindex(k.exp_id).values
    k['runs'] = sca.reindex(k.exp_id).runs.values
    k['gsm'] = k.gsms.replace('nan', '')
    k['date'] = k.date.dt.strftime('%Y-%m-%d')
    k['band_r6'] = cs.set_index('exp_id').band.reindex(k.exp_id).values
    k['kept_r6'] = cs.set_index('exp_id').kept.reindex(k.exp_id).astype(bool).values
    # ENA run metadata of this step (one batched portal search, inputs/ena_run_metadata_c1.tsv): route G tracks, kept
    # tracks with no read length in fresh2_kept_readlength, and any track that enters the kept list in this redraw
    new_ids = set(k.exp_id[~k.kept_r6])
    k['ena_fastq_public'] = (rl.runs_with_reads.reindex(k.exp_id).fillna(0) > 0).astype(int).values
    k['note'] = ''
    fr = pd.read_csv(os.path.join(INP, 'ena_run_metadata_c1.tsv'), sep='\t')
    missing = (new_ids | set(k.exp_id[k.route == 'G']) | set(k.exp_id[k.read_length_ena_mean.isna()])) - set(fr.experiment_accession)
    assert not missing, ('run the ENA pass for', sorted(missing))
    fr = fr[fr.experiment_accession.isin(set(k.exp_id))]
    pos = fr.read_count > 0
    fr['rl'] = np.where(pos, fr.base_count / fr.read_count.where(pos, 1) / np.where(fr.library_layout == 'PAIRED', 2, 1), np.nan)
    fr['var'] = pos & ((fr.base_count % fr.read_count.where(pos, 1)) != 0)
    g = fr.groupby('experiment_accession').agg(lay=('library_layout', 'first'), rl=('rl', 'mean'), var=('var', 'max'),
                                               pub=('read_count', lambda v: int((v > 0).any())))
    m = k.exp_id.isin(g.index)
    k.loc[m, 'layout'] = g.lay.reindex(k.exp_id[m]).values
    k.loc[m, 'layout_source'] = 'ENA portal search (this step)'
    k.loc[m, 'read_length_ena_mean'] = g.rl.reindex(k.exp_id[m]).round(3).values
    k.loc[m, 'variable_read_length'] = g['var'].reindex(k.exp_id[m]).astype(int).values
    k.loc[m, 'ena_fastq_public'] = g.pub.reindex(k.exp_id[m]).values
    nofq = (k.ena_fastq_public == 0)
    k.loc[nofq & (k.route == 'F'), 'note'] = 'ENA lists the run with 0 reads: no stream (d by route C); no read length in ChIP-Atlas or ENA'
    k.loc[nofq & (k.route == 'G'), 'note'] = 'ENA lists the run with 0 reads: FASTQ route cannot run'
    bad = k.exp_id.isin(new_ids) & (k.variable_read_length == 1)
    assert not bad.any(), ('a new entry has variable read length; check agent row al', sorted(k.exp_id[bad]))
    # controls <-> ChIP experiments: ChIP-Atlas calls peaks with no control (R1 section 2), so it records no pairing.
    # Pair inside the exact cell state (agent row k): same layout first, then the nearest read length, then the
    # nearest SRX number (experiments deposited together), then the smaller id.
    srxn = lambda s: int(re.sub(r'\D', '', s) or 0)

    def best(row, cands):
        if cands.empty: return ''
        sc = cands.apply(lambda c: ((c.layout != row.layout), abs(np.nan_to_num(c.read_length_listed) - np.nan_to_num(row.read_length_listed)),
                                    abs(srxn(c.srx) - srxn(row.srx)), c.srx), axis=1)
        return cands.srx.loc[sc.sort_values().index[0]]

    chip = k[(k.route == 'F') & (k.assay != 'control')]; ctl = k[k.assay == 'control']
    by_state_chip = dict(tuple(chip.groupby('state'))); by_state_ctl = dict(tuple(ctl.groupby('state')))
    k['input_control_srx'] = ''; k['all_controls_of_state'] = ''; k['d_from_chip_srx'] = ''; k['chip_srxs_naming_it'] = ''
    for i, r in k.iterrows():
        if r.route != 'F': continue
        if r.assay == 'control':
            c = by_state_chip.get(r.state, chip.iloc[:0])
            k.at[i, 'd_from_chip_srx'] = best(r, c)
        else:
            c = by_state_ctl.get(r.state, ctl.iloc[:0])
            k.at[i, 'input_control_srx'] = best(r, c)
            k.at[i, 'all_controls_of_state'] = ';'.join(sorted(c.srx))
    naming = k[k.input_control_srx != ''].groupby('input_control_srx').srx.agg(lambda v: ';'.join(sorted(v)))
    m = k.assay == 'control'
    k.loc[m, 'chip_srxs_naming_it'] = k.loc[m, 'srx'].map(naming).fillna('').values
    cols = ['srx', 'route', 'assay', 'state_id', 'state', 'cell_key', 'cell_type', 'study', 'condition', 'gsm', 'runs', 'date',
            'band_r6', 'band', 'kept_r6', 'layout', 'layout_source', 'read_length_listed', 'read_length_ena_mean', 'variable_read_length',
            'reads', 'ena_fastq_public', 'note', 'input_control_srx', 'all_controls_of_state', 'chip_srxs_naming_it', 'd_from_chip_srx']
    k = k.rename(columns={})[cols].sort_values(['route', 'state_id', 'assay', 'srx'])
    k['kept_r6'] = k.kept_r6.astype(int)
    k.to_csv(os.path.join(OUT, 'build_list_chipatlas.tsv'), sep='\t', index=False)

    # ---------------------------------------------------------------- removed.tsv (from the R6 kept list)
    r6k = cs[cs.kept.astype(bool)]
    gone = r6k[~r6k.exp_id.isin(set(k.srx))].copy()
    st_new = new_ca.groupby('state').in_scope.first()
    gone['reason'] = [removed.get(x, 'cell state below the scope rule after the removals above (3+ non-control panel assays)'
                                  if not st_new.get(s, False) else 'cap: another experiment of the group was kept')
                      for x, s in zip(gone.exp_id, gone.state)]
    rm = gone.assign(source='ChIP-Atlas', id=gone.exp_id)[['source', 'id', 'assay', 'state', 'band', 'reason']]
    ep_r6 = set(base_ep[base_ep.kept].id); ep_new = set(new_ep[new_ep.kept].id)
    epg = base_ep[base_ep.id.isin(ep_r6 - ep_new)]
    rm = pd.concat([rm, pd.DataFrame(dict(source=epg.source, id=epg.exp_id, assay=epg.assay, state=epg.cell_key, band=epg.band,
                                          reason=[removed.get(x, 'cap: another experiment of the group was kept') for x in epg.id]))])
    # in-scope experiments removed by a rule that were not kept in R6 (for the record)
    extra = [x for x in removed if x not in set(rm.id) and not x.startswith(('ENCODE|', 'EpiATLAS|'))]
    ex = cs[cs.exp_id.isin(extra)]
    rm = pd.concat([rm, pd.DataFrame(dict(source='ChIP-Atlas', id=ex.exp_id, assay=ex.assay, state=ex.state, band=ex.band,
                                          reason=[removed[x] + ' (not kept in R6)' for x in ex.exp_id]))])
    rm.sort_values(['source', 'reason', 'id']).to_csv(os.path.join(OUT, 'removed.tsv'), sep='\t', index=False)

    # ---------------------------------------------------------------- split.tsv over the whole corpus
    E = new_ep[new_ep.kept]
    sp = pd.concat([
        pd.DataFrame(dict(measurement_id=(E.source + '.' + E.exp_id.str.replace(r'[^A-Za-z0-9._-]', '_', regex=True) + '.pooled'),
                          source=E.source, exp_id=E.exp_id, unit=E.cell_key, cell_type_name=E.cell_key, assay=E.assay,
                          date=E.date.dt.strftime('%Y-%m-%d'), date_kind=E.date_kind, split=E.band, leak_ids=E.leak_ids)),
        pd.DataFrame(dict(measurement_id='ChIP-Atlas.' + k.srx + '.pooled', source='ChIP-Atlas', exp_id=k.srx,
                          unit=k.state_id.map(lambda i: 'CA%04d' % i), cell_type_name=k.cell_key, assay=k.assay, date=k.date,
                          date_kind='geo_public', split=k.band, leak_ids=''))], ignore_index=True)
    sp['rule'] = 'date: train < 2018-07-12 <= validation < 2020-01-01 <= test; cap 3 per unit x assay inside each band'
    sp = sp.sort_values(['source', 'unit', 'assay', 'exp_id'])
    sp.to_csv(os.path.join(OUT, 'split.tsv'), sep='\t', index=False)
    old = pd.concat([pd.DataFrame(dict(source=base_ep[base_ep.kept].source, exp_id=base_ep[base_ep.kept].exp_id, assay=base_ep[base_ep.kept].assay, split=base_ep[base_ep.kept].band)),
                     pd.DataFrame(dict(source='ChIP-Atlas', exp_id=r6k.exp_id, assay=r6k.assay, split=r6k.band))])
    ch = old.merge(sp[['source', 'exp_id', 'split']], on=['source', 'exp_id'], how='outer', suffixes=('_r6', '_new'), indicator=True)
    ch = ch[(ch._merge != 'both') | (ch.split_r6 != ch.split_new)].copy()
    ch['split_r6'] = ch.split_r6.fillna('not kept'); ch['split_new'] = ch.split_new.fillna('removed')
    rr = dict(zip(rm.id, rm.reason))
    ch['reason'] = [rr.get(x, 'cap: enters the kept set after a removal in its group' if n != 'removed' else '')
                    for x, n in zip(ch.exp_id, ch.split_new)]
    ch['date'] = '2026-12-20'
    ch[['date', 'source', 'exp_id', 'assay', 'split_r6', 'split_new', 'reason']].sort_values(['source', 'exp_id']).to_csv(
        os.path.join(OUT, 'split_changes.tsv'), sep='\t', index=False)

    # ---------------------------------------------------------------- counts.tsv (CAM terms) and per-assay testable status
    def cam(df, unitcol):
        nc = df[df.assay != 'control']
        return dict(units=df[unitcol].nunique(), cell_type_names_exact=df.cell_key.nunique(), assay_types=nc.assay.nunique(), measurements=len(df), controls=int((df.assay == 'control').sum()))

    def table(ep, ca):
        rows = []
        for b in BANDS:
            for s in ['ENCODE', 'EpiATLAS', 'ChIP-Atlas']:
                d = ca[ca.band == b] if s == 'ChIP-Atlas' else ep[(ep.band == b) & (ep.source == s)]
                rows.append(dict(band=b, source=s, **cam(d, 'state' if s == 'ChIP-Atlas' else 'cell_key')))
            a = pd.concat([ep[ep.band == b].assign(u=ep.cell_key), ca[ca.band == b].assign(u=ca.state)])
            c = cam(a, 'u'); c['units'] = ep[ep.band == b].cell_key.nunique() + ca[ca.band == b].state.nunique()
            rows.append(dict(band=b, source='all three (plain sum of units)', **c))
        return pd.DataFrame(rows)

    t_old = table(base_ep[base_ep.kept], base_ca[base_ca.kept]); t_new = table(new_ep[new_ep.kept], new_ca[new_ca.kept])
    ct = t_new.merge(t_old, on=['band', 'source'], suffixes=('', '_r6'))
    ct['measurements_change_pct'] = (100 * (ct.measurements - ct.measurements_r6) / ct.measurements_r6).round(3)
    ct.to_csv(os.path.join(OUT, 'counts.tsv'), sep='\t', index=False)

    def per_assay(ep, ca):
        te = pd.concat([ep[ep.band == 'test'].assign(u=ep.cell_key), ca[ca.band == 'test'].assign(u=ca.state)])
        r = te.groupby('assay').agg(test_measurements=('u', 'size'), test_units=('u', 'nunique')).reindex(PANEL).fillna(0).astype(int)
        r['testable'] = (r.test_measurements >= 10) & (r.test_units >= 5)
        return r

    pa = per_assay(new_ep[new_ep.kept], new_ca[new_ca.kept]).join(per_assay(base_ep[base_ep.kept], base_ca[base_ca.kept]), rsuffix='_r6')
    pa.to_csv(os.path.join(OUT, 'per_assay_testable.tsv'), sep='\t')

    # ---------------------------------------------------------------- CP2 and summary
    tot = ct[ct.source.str.startswith('all three')]
    cp2 = dict(split_totals=dict(zip(tot.band, [f'{a} (R6 {b}, {c:+.3f}%)' for a, b, c in zip(tot.measurements, tot.measurements_r6, tot.measurements_change_pct)])),
               any_total_moves_over_5pct=bool((tot.measurements_change_pct.abs() > 5).any()),
               assays_changing_testable_status=list(pa.index[pa.testable != pa.testable_r6]))
    summary = dict(cp2=cp2, leak=LEAK, removed_by_reason=rm.reason.value_counts().to_dict(),
                   chipatlas_kept_by_route=k.route.value_counts().to_dict(), chipatlas_new_entries=sorted(new_ids),
                   controls_without_chip_in_state=int(((k.assay == 'control') & (k.d_from_chip_srx == '')).sum()),
                   chip_without_control_in_state=int(((k.route == 'F') & (k.assay != 'control') & (k.input_control_srx == '')).sum()),
                   log=LOG)
    json.dump(summary, open(os.path.join(OUT, 'c1_summary.json'), 'w'), indent=1)
    print(json.dumps({x: summary[x] for x in summary if x != 'log'}, indent=1))
    print(ct.to_string()); print(pa.to_string())


if __name__ == '__main__':
    main()
