"""Epi4D three-source split: ENCODE, EpiATLAS and ChIP-Atlas under one set of rules (report R6).

Metadata only. No read file and no bigWig is opened.

Inputs (paths as arguments):
  --survey   1_survey_all_experiments.tsv.gz  (branch origin/data-acquisition/t405-epi4d-build,
             cruxvault/INSTRUCTIONS/BigDataSet-Dec01/metadata/). ChIP-Atlas rows: one per experiment, with the
             cell-type name, assay, SRA study, GEO sample, title text, ENA layout and read length, and the
             read-set component that links records with shared reads.
  --geo      geo_chipatlas.tsv  (gsm, pdat). GEO public date per GEO sample, from NCBI E-utilities, fetched
             with the request of Max's fetch_dates.py (sprint 28_2026-12-09_epi4d_split).
  --explist  experimentList.tab of ChIP-Atlas (column 8 = reads, % mapped, % duplicates, peaks). Optional.
  --dates    measurement_dates.tsv of Max's sprint 28 (the ENCODE + EpiATLAS pool of 12,140 with dates).
  --maxstates  output/chipatlas/states.tsv of Max's sprint 28 (only for the reproduction check).
  --out      folder for the reduced tables.   --scratch  folder for the per-experiment tables.

Rules (the same for the three sources):
  redundancy  one measurement per set of reads; the BAM-backed copy wins (ENCODE, then EpiATLAS, then ChIP-Atlas)
  scope       a cell state with 3 or more non-control panel assays (counted over all dates)
  split       by the date of each experiment; undated experiments are left out
  cap         at most 3 measurements per cell state x assay, inside each time band. Which 3: contrast_cap (PI row 14,
              "same donor, technical contrast"); the earlier greedy_cap is run for the comparison only

The ChIP-Atlas cell state is Max's (cell-type name, study, condition) triple; the parsing code below is copied
from his chipatlas_states.py so that his state table is reproduced.
"""
import argparse, collections, csv, gzip, itertools, json, os, re
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for a in ['survey', 'geo', 'dates', 'maxstates', 'out', 'scratch']:
    ap.add_argument('--' + a, required=True)
ap.add_argument('--explist', default=None)
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True); os.makedirs(A.scratch, exist_ok=True)

T1, T2 = pd.Timestamp('2018-07-12'), pd.Timestamp('2020-01-01')
BANDS = ['train', 'validation', 'test']
PANEL = ['DNase-seq', 'ATAC-seq', 'H3K4me1', 'H3K4me3', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K9me3', 'H3K4me2',
         'H3K9ac', 'H3K79me2', 'H2AFZ', 'H4K20me1', 'CTCF', 'POLR2A', 'control']
ENC_STUDIES = {'PRJNA63443', 'PRJNA34535', 'PRJNA63447', 'PRJNA30709', 'PRJNA63441'}  # Max, plot_by_assay.py
LOG = []


def say(*a):
    s = ' '.join(str(x) for x in a); LOG.append(s); print(s, flush=True)


def band(d):
    return np.where(d.isna(), 'undated', np.where(d < T1, 'train', np.where(d < T2, 'validation', 'test')))


def rl_bin(x):
    if pd.isna(x): return 'unknown'
    for hi, lab in [(36, '<=36'), (50, '37-50'), (75, '51-75'), (100, '76-100'), (150, '101-150')]:
        if x <= hi: return lab
    return '>150'


TECH = ['layout', 'rl_bin', 'depth_bin']                # the technical covariates of the cap (PI row 14)
UNKNOWN = {'unknown', '', 'nan', 'None', 'NA'}


def depth_bin(x):
    """depth bin by factors of 2: floor(log2(reads)); unknown when the read count is missing or 0."""
    return 'unknown' if pd.isna(x) or x <= 0 else str(int(np.floor(np.log2(x))))


def tvals(r):
    """the known technical values of one measurement, as (covariate, value) pairs; an unknown value is no value."""
    return {(k, r[k]) for k in TECH if str(r[k]) not in UNKNOWN and not pd.isna(r[k])}


def tech_diff(a, b):
    """technical covariates in which two measurements differ: run type, read-length bin (both known), depth by 2x or more."""
    d = [k for k in ('layout', 'rl_bin') if str(a[k]) not in UNKNOWN and str(b[k]) not in UNKNOWN and a[k] != b[k]]
    x, y = a['reads'], b['reads']
    if x > 0 and y > 0 and max(x, y) / min(x, y) >= 2: d.append('depth')
    return d


def known_donor(r):
    return 'donor' in r and str(r['donor']) not in UNKNOWN and not pd.isna(r['donor'])


def clean_pair(a, b):
    """same known donor (a pooled donor string counts as its own donor) and at least one technical difference."""
    return known_donor(a) and known_donor(b) and a['donor'] == b['donor'] and bool(tech_diff(a, b))


def depth_ratio(rows):
    v = [r['reads'] for r in rows if r['reads'] > 0]
    return max(v) / min(v) if len(v) > 1 else 1.0


def contrast_cap(df, unit, cap=3, use_donor=True):
    """The cap rule of PI row 14, "same donor, technical contrast". At most `cap` rows per (unit, assay, band).
    A group at or under the cap keeps all rows. For a group over the cap:
      (a) if a clean pair exists (two rows of one known donor that differ in run type, read-length bin, or depth
          by 2x or more), take the same-donor set of min(cap, rows of that donor) rows that holds a clean pair and has
          the most distinct technical values (run type, read-length bin, depth bin by factors of 2); ties go to the
          larger depth ratio, then to the smallest sorted ids;
      (b) fill the remaining picks one at a time with the row that adds the most technical values not yet picked;
          ties go to a row whose donor is already picked, then to the smallest id;
      (c) if no clean pair exists and no two rows differ in a technical covariate, take up to `cap` rows of the known
          donor with the most rows (2 or more; ties by smallest id), which are noise-floor pairs, then fill by (b);
          with no such donor, take the smallest ids. If rows differ technically but never inside one donor, use (b).
    With use_donor=False (ChIP-Atlas: no donor is recorded, and a cell state lies inside one study) the whole cell
    state takes the place of one donor in (a): a pair qualifies by its technical difference alone; (c) is not used.
    Lab and source are not keys. An unknown value never makes a difference."""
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


def greedy_cap(df, unit, keys, cap=3):
    """The earlier cap rule, kept for the comparison only (tools/epi4d/scope.py greedy_cap): at most `cap` rows per
    (unit, assay, band), spread over `keys` in priority order, ties by id."""
    keep = []
    for _, g in df.sort_values('id').groupby([unit, 'assay', 'band'], sort=True):
        if len(g) <= cap:
            keep += list(g.id); continue
        rows = g.to_dict('records'); seen = {k: set() for k in keys}; picked = []
        while len(picked) < cap:
            best = max((r for r in rows if r['id'] not in picked),
                       key=lambda r: (tuple(r[k] not in seen[k] for k in keys), [-ord(c) for c in r['id']]))
            picked.append(best['id'])
            for k in keys: seen[k].add(best[k])
        keep += picked
    return set(keep)


def save(df, name, index=False):
    p = os.path.join(A.out, name); df.to_csv(p, sep='\t', index=index); return p


# ====================================================================== 1. ChIP-Atlas per-experiment table
s1 = pd.read_csv(A.survey, sep='\t', low_memory=False)
comp_src = s1.groupby('component').source.agg(lambda x: '+'.join(sorted(set(x))))
pool = pd.read_csv(A.dates, sep='\t', low_memory=False)
pool_uid = set(pool.source + '|' + pool.exp_id)
comp_in_pool = set(s1[s1.uid.isin(pool_uid)].component)
ca = s1[(s1.source == 'ChIP-Atlas') & s1.assay.isin(PANEL)].copy()
geo = pd.read_csv(A.geo, sep='\t')
gdate = dict(zip(geo.gsm, pd.to_datetime(geo.pdat, errors='coerce')))


def ca_date(g):
    ds = [gdate.get(x) for x in str(g).split(';') if x.startswith('GSM')]
    ds = [d for d in ds if d is not None and not pd.isna(d)]
    return min(ds) if ds else pd.NaT


ca['date'] = pd.to_datetime(ca.gsm.map(ca_date))
ca['unnamed'] = ca.cell_type.isin(['Unclassified', 'NA']) | ca.cell_type.isna()


def title(b):
    b = str(b); m = re.match(r'GSM\d+:\s*([^;]*);', b)
    return (m.group(1) if m else b.split(' Illumina')[0].split(';')[0]).lower()


ca['title'] = ca.ena_blob.map(title)
SC = re.compile(r'single[- ]?cell|\bsc[a-z-]*seq|\bscatac|\bsnatac|icell8|\bplate\d*|\bsingles?\b|10x|droplet|\bcell\d+\b|barcode|well', re.I)
ca['sc_kw'] = ca.title.str.contains(SC) | ca.ena_blob.astype(str).str.contains('single-cell|single cell', case=False)
big = (ca.groupby(['study', 'cell_key', 'assay']).exp_id.transform('size') > 50) & \
    (ca.groupby(['study', 'cell_key']).assay.transform('nunique') <= 2)
ca['single_cell'] = ca.sc_kw | big
ASSAY_WORDS = r'h3k\d+(me\d|ac)|h2a\.?z|h2afz|h4k20me1|h3k79me2|ctcf|pol\s?ii|polr2a|rnapii|rna pol\w*|rnap2|8wg16|input|igg|wce|control|chip[- ]?seq|chip|atac[- ]?seq|atac|dnase[- ]?seq|dnase|dhs|mnase|cut&?run|cut&?tag|cutntag'
LAB_WORDS = (r'\b(bernstein|broad|uw|ucdavis|usc|haib|sydh|stanford|yale|uchicago|uta|duke|openchrom|ucsd|sanger|ncbi|'
             r'illumina|hiseq|nextseq|novaseq|miseq|genome|analyzer|iix|ii|paired|single|end|sequencing|seq|from|of|in|the|cells?|homo|sapiens)\b')


def condition(row):
    t = row.title
    for w in re.split(r'[\s_\-]+', str(row.cell_type).lower()):
        if len(w) > 2: t = t.replace(w, ' ')
    t = re.sub(ASSAY_WORDS, ' ', t); t = re.sub(LAB_WORDS, ' ', t)
    t = re.sub(r'\b(rep|replicate|r|biol|tech|bio|br|tr|s|n)\s?\d+\b|\b\d{6,8}\b|gsm\d+|\bsrx\d+|\benc\w+', ' ', t)
    t = re.sub(r'[^a-z0-9.+]+', ' ', t); t = re.sub(r'\b\d\b', ' ', t)
    return ' '.join(sorted(set(t.split()))) or 'baseline'


ca['condition'] = ca.apply(condition, axis=1)
ca.loc[ca.single_cell, 'condition'] = 'single-cell library'
ca['state'] = ca.cell_key.astype(str) + ' | ' + ca.study.astype(str) + ' | ' + ca.condition
ca['band'] = band(ca.date)

# ---- redundancy flags
blob = ca.ena_blob.astype(str)
ca['r_study'] = ca.study.isin(ENC_STUDIES)                                   # ENCODE or Roadmap deposit, by study
ca['r_title'] = blob.str.contains(r'\bENC(?:SR|LB|BS)\w+')                    # ENCODE accession in the title text
ca['r_encref'] = ca.enc_refs.notna()                                         # ENCODE accession in the sample attributes
src = ca.component.map(comp_src)
ca['r_link_encode'] = src.str.contains('ENCODE')                             # read-set link to an ENCODE record
ca['r_link_epiatlas'] = src.str.contains('EpiATLAS')                         # read-set link to an EpiATLAS record
ca['r_link'] = ca.r_link_encode | ca.r_link_epiatlas
ca['r_acc'] = ca.r_title | ca.r_encref | ca.r_link                           # any accession-level evidence
ca['redundant'] = ca.r_study | ca.r_acc
ca['twin_in_pool'] = ca.component.isin(comp_in_pool)                         # the linked record is in the 12,140 pool
ca['kw_consortium'] = blob.str.contains(r'blueprint|roadmap|\bihec\b|\bcemt\b|ceehrc|epihk|reference epigenome', case=False)

# ---- read counts from the ChIP-Atlas experiment list (optional)
ca['reads'] = np.nan; ca['pct_dup'] = np.nan
if A.explist:
    rd = {}
    with open(A.explist, encoding='utf-8', errors='replace') as f:
        for line in f:
            p = line.split('\t', 9)
            if len(p) > 7 and p[1] == 'hg38':
                q = p[7].split(',')
                try: rd[p[0]] = (float(q[0]), float(q[2]))
                except Exception: pass
    ca['reads'] = ca.exp_id.map(lambda x: rd.get(x, (np.nan, np.nan))[0])
    ca['pct_dup'] = ca.exp_id.map(lambda x: rd.get(x, (np.nan, np.nan))[1])
    say('experimentList hg38 rows with a read count:', len(rd), '; panel experiments matched:', int(ca.reads.notna().sum()), 'of', len(ca))

# ---- reproduction of Max's state table and of the R3 numbers
named = ca[~ca.unnamed]; nc = named[named.assay != 'control']
st = nc.groupby('state').agg(cell_key=('cell_key', 'first'), study=('study', 'first'), assays=('assay', 'nunique'),
                             experiments=('exp_id', 'size'), first=('date', 'min'), single_cell=('single_cell', 'first'))
mx = pd.read_csv(A.maxstates, sep='\t', index_col=0, low_memory=False); mx['first'] = pd.to_datetime(mx['first'])
j = st.join(mx, rsuffix='_max', how='outer')
chk = collections.OrderedDict()
chk['panel experiments (Max 115,504)'] = len(ca)
chk['states rebuilt / in Max table / same key'] = f"{len(st)} / {len(mx)} / {int(j.assays.notna().sum() and (j.assays.notna() & j.assays_max.notna()).sum())}"
chk['states with the same assay count and experiment count'] = int(((j.assays == j.assays_max) & (j.experiments == j.experiments_max)).sum())
chk['states with the same first date'] = int(((j['first'] == j['first_max']) | (j['first'].isna() & j['first_max'].isna())).sum())
nb = st[~st.single_cell & ~st.study.isin(ENC_STUDIES)]; nb3 = nb[nb.assays >= 3]
b3 = pd.Series(band(nb3['first'])).value_counts()
chk['R3: bulk states with 3+ assays, ENCODE/Roadmap studies removed (2,014)'] = len(nb3)
chk['R3: those states by band of first experiment (627 / 257 / 1,082; 48 undated)'] = f"{b3.get('train',0)} / {b3.get('validation',0)} / {b3.get('test',0)}; {b3.get('undated',0)} undated"
chk['R3: experiments in those states, controls not counted (3,352 / 1,227 / 5,829)'] = ' / '.join(
    str(int(nb3[band(nb3['first']) == b].experiments.sum())) for b in BANDS)

# ---- redundancy counts
R = collections.OrderedDict()
R['ChIP-Atlas panel experiments'] = len(ca)
R['flagged by study (ENCODE or Roadmap deposit)'] = int(ca.r_study.sum())
R['flagged by accession (ENCODE accession in text, or read-set link)'] = int(ca.r_acc.sum())
R['... read-set link to ENCODE'] = int(ca.r_link_encode.sum())
R['... read-set link to EpiATLAS'] = int(ca.r_link_epiatlas.sum())
R['... read-set link to EpiATLAS and not to ENCODE'] = int((ca.r_link_epiatlas & ~ca.r_link_encode).sum())
R['... ENCODE accession in title or attributes, no read-set link'] = int(((ca.r_title | ca.r_encref) & ~ca.r_link).sum())
R['both methods'] = int((ca.r_study & ca.r_acc).sum())
R['study only (no accession evidence)'] = int((ca.r_study & ~ca.r_acc).sum())
R['accession only (outside the 5 studies)'] = int((~ca.r_study & ca.r_acc).sum())
R['removed by the redundancy rule (union)'] = int(ca.redundant.sum())
R['removed, with a read-set link to a record of the 12,140 pool'] = int((ca.redundant & ca.twin_in_pool).sum())
R['removed, with a read-set link to ENCODE or EpiATLAS outside the pool'] = int((ca.redundant & ca.r_link & ~ca.twin_in_pool).sum())
R['removed, with no read-set link (no verified BAM-backed copy)'] = int((ca.redundant & ~ca.r_link).sum())
R['removed and single-cell'] = int((ca.redundant & ca.single_cell).sum())
R['kept experiments with a consortium keyword (BLUEPRINT, Roadmap, IHEC, CEEHRC, EpiHK)'] = int((~ca.redundant & ca.kw_consortium).sum())
R['kept, in scope, with a consortium keyword'] = int((~ca.redundant & ca.kw_consortium & ~ca.single_cell & ~ca.unnamed & ca.state.isin(set(st[st.assays >= 3].index))).sum())
R['EpiATLAS records in the survey / with public SRA or ENCODE read accessions'] = f"{int((s1.source=='EpiATLAS').sum())} / {int(((s1.source=='EpiATLAS') & s1.runs.notna()).sum())}"
R['EpiATLAS BLUEPRINT records / with a public read accession'] = f"{int(((s1.source=='EpiATLAS') & (s1.project=='BLUEPRINT')).sum())} / {int(((s1.source=='EpiATLAS') & (s1.project=='BLUEPRINT') & s1.runs.notna()).sum())}"

# ---- scope after the redundancy rule
keep = ca[~ca.redundant & ~ca.single_cell & ~ca.unnamed].copy()
n_as = keep[keep.assay != 'control'].groupby('state').assay.nunique()
scope_states = set(n_as[n_as >= 3].index)
keep['in_state_scope'] = keep.state.isin(scope_states)
cs = keep[keep.in_state_scope].copy()                                  # every experiment of an in-scope state
# controls with no exact state match, in a (cell-type name, study) that holds an in-scope state
ns = keep[keep.in_state_scope].groupby(['cell_key', 'study']).size().index
fb = keep[(keep.assay == 'control') & ~keep.in_state_scope & pd.MultiIndex.from_frame(keep[['cell_key', 'study']]).isin(ns)]
studies_scope = set(cs.study)
anyctl_study = set(ca[(ca.assay == 'control') & ~ca.redundant].study)
SCOPE = collections.OrderedDict()
SCOPE['bulk, named, not redundant experiments'] = len(keep)
SCOPE['their cell states (non-control)'] = int(len(n_as))
SCOPE['cell states with 3+ panel assays, before the redundancy rule (Max: 2,286)'] = int(((st.assays >= 3) & ~st.single_cell).sum())
SCOPE['cell states with 3+ panel assays, study flag only (R3: 2,014)'] = len(nb3)
SCOPE['cell states with 3+ panel assays, after the redundancy rule'] = len(scope_states)
SCOPE['experiments of those states, non-control'] = int((cs.assay != 'control').sum())
SCOPE['controls with the same (name, study, condition) as an in-scope state'] = int((cs.assay == 'control').sum())
SCOPE['in-scope states with such a control'] = int(cs[cs.assay == 'control'].state.nunique())
SCOPE['controls of the same (name, study) with another condition text (not counted)'] = len(fb)
SCOPE['in-scope studies / with any ChIP-Atlas control in the study'] = f"{len(studies_scope)} / {len(studies_scope & anyctl_study)}"
SCOPE['cell-type names in scope'] = int(cs.cell_key.nunique())
SCOPE['in-scope experiments by date band (pre-cap)'] = json.dumps(cs.band.value_counts().to_dict())
SCOPE['in-scope states with an undated experiment / all experiments undated'] = f"{int(cs[cs.band=='undated'].state.nunique())} / {int((cs.groupby('state').band.agg(lambda b: set(b)=={'undated'})).sum())}"

cs['id'] = cs.exp_id; cs['rl_bin'] = cs.read_length.map(rl_bin)
cs['depth_bin'] = cs.reads.map(depth_bin)
csd = cs[cs.band != 'undated'].copy()
# ChIP-Atlas records no donor, and a cell state lies inside one study: technical spread only (rule (b) of contrast_cap)
csd['kept'] = csd.id.isin(contrast_cap(csd, 'state', use_donor=False))
csd['kept_old'] = csd.id.isin(greedy_cap(csd, 'state', ['layout', 'rl_bin']))
cs['kept'] = cs.id.isin(set(csd[csd.kept].id))

# ====================================================================== 2. ENCODE + EpiATLAS
pool['date'] = pd.to_datetime(pool.date); pool['band'] = band(pool.date)
pool['id'] = pool.source + '|' + pool.exp_id
pool['depth_reads'] = pd.to_numeric(pool.depth_reads, errors='coerce'); pool['read_length'] = pd.to_numeric(pool.read_length, errors='coerce')
for c in ['lab', 'layout', 'rl_bin', 'donor']: pool[c] = pool[c].fillna('unknown')
pool['reads'] = pool.depth_reads; pool['depth_bin'] = pool.reads.map(depth_bin)
pd_ = pool[pool.band != 'undated'].copy()
pd_['kept'] = pd_.id.isin(contrast_cap(pd_, 'cell_key'))                      # PI row 14: same donor, technical contrast
pd_['kept_old'] = pd_.id.isin(greedy_cap(pd_, 'cell_key', ['lab', 'layout', 'rl_bin', 'donor', 'source']))  # earlier rule
# the rule changes which measurements are kept, never how many: min(n, 3) per (unit, assay, band) under both rules
for df_, u in [(pd_, 'cell_key'), (csd, 'state')]:
    gk = df_.groupby([u, 'assay', 'band'])
    assert (gk.kept.sum() == gk.kept_old.sum()).all() and (gk.kept.sum() == gk.size().clip(upper=3)).all()
pd_[['id', 'source', 'cell_key', 'assay', 'band', 'donor', 'lab', 'layout', 'rl_bin', 'read_length', 'reads', 'depth_bin',
     'kept', 'kept_old']].to_csv(os.path.join(A.scratch, 'encode_epiatlas_dated_pool.tsv'), sep='\t', index=False)
old = pool[pool.in_epi4d.astype(str).isin(['True', '1']) & (pool.band != 'undated')]
chk['R3: ENCODE + EpiATLAS pool rows / dated (12,140 / 11,796)'] = f"{len(pool)} / {len(pd_)}"
chk['R3: pool per band (8,232 / 862 / 2,702)'] = ' / '.join(str(int((pd_.band == b).sum())) for b in BANDS)
chk['R3: set capped over all dates, per band (3,773 / 373 / 994)'] = ' / '.join(str(int((old.band == b).sum())) for b in BANDS)
chk['ENCODE + EpiATLAS capped inside each band'] = ' / '.join(str(int(((pd_.band == b) & pd_.kept).sum())) for b in BANDS)
moved = {b: int(((pd_.band == b) & pd_.kept).sum()) - int((old.band == b).sum()) for b in BANDS}
chk['change from the cap over all dates'] = json.dumps(moved)

# ====================================================================== 3. one long table of kept measurements
E = pd_[pd_.kept]
C = csd[csd.kept]
ALL = pd.concat([
    pd.DataFrame(dict(source=E.source, id=E.id, unit=E.cell_key, name=E.cell_key, assay=E.assay, date=E.date, band=E.band,
                      layout=E.layout, read_length=E.read_length, reads=E.depth_reads)),
    pd.DataFrame(dict(source='ChIP-Atlas', id=C.id, unit=C.state, name=C.cell_key, assay=C.assay, date=C.date, band=C.band,
                      layout=C.layout, read_length=C.read_length, reads=C.reads))], ignore_index=True)
ALL['group'] = np.where(ALL.source == 'ChIP-Atlas', 'ChIP-Atlas', 'ENCODE + EpiATLAS')
ALL['nc'] = ALL.assay != 'control'
ALL.to_csv(os.path.join(A.scratch, 'all_kept_measurements.tsv'), sep='\t', index=False)
cs['kept_old'] = cs.id.isin(set(csd[csd.kept_old].id))
cs_out = cs[['exp_id', 'state', 'cell_key', 'cell_type', 'study', 'condition', 'assay', 'date', 'band', 'layout', 'read_length', 'reads', 'pct_dup', 'kept', 'kept_old']]
cs_out.to_csv(os.path.join(A.scratch, 'chipatlas_in_scope_experiments.tsv'), sep='\t', index=False)
ca[['exp_id', 'state', 'cell_key', 'study', 'assay', 'date', 'band', 'single_cell', 'unnamed', 'r_study', 'r_title', 'r_encref', 'r_link_encode',
    'r_link_epiatlas', 'redundant', 'twin_in_pool', 'layout', 'read_length', 'reads']].to_csv(os.path.join(A.scratch, 'chipatlas_panel_experiments.tsv.gz'), sep='\t', index=False)
# reduced in-scope list for the repository: state as an integer, kept flag
sid = {s: i for i, s in enumerate(sorted(scope_states))}
red = pd.DataFrame(dict(exp_id=cs.exp_id, state_id=cs.state.map(sid), assay=cs.assay, date=cs.date.dt.strftime('%Y-%m-%d'), band=cs.band, kept=cs.kept.astype(int)))
red.sort_values(['state_id', 'assay', 'exp_id']).to_csv(os.path.join(A.out, 'R6_chipatlas_in_scope_experiments.tsv.gz'), sep='\t', index=False)
pd.DataFrame(dict(state_id=list(sid.values()), state=list(sid.keys()))).to_csv(os.path.join(A.out, 'R6_chipatlas_in_scope_states.tsv.gz'), sep='\t', index=False)

# ---- data matrix (for the assay x unit figure): one row per (unit, assay, split) with a kept measurement
names_ee = set(pool.cell_key); names_ca = set(cs.cell_key)
BEF = pd.concat([pd.DataFrame(dict(unit=pd_.cell_key, assay=pd_.assay, band=pd_.band, group='ENCODE + EpiATLAS')),
                 pd.DataFrame(dict(unit=csd.state, assay=csd.assay, band=csd.band, group='ChIP-Atlas'))])
nbef = BEF.groupby(['group', 'unit', 'assay', 'band']).size()
uid_ca = {s: 'CA%04d' % i for s, i in sid.items()}
ALL['unit_id'] = np.where(ALL.group == 'ChIP-Atlas', ALL.unit.map(uid_ca), ALL.unit)
pname = dict(zip(pool.cell_key, pool.name))
ALL['unit_name'] = np.where(ALL.group == 'ChIP-Atlas', ALL.unit, ALL.unit.map(pname))
DM = ALL.groupby(['group', 'unit', 'unit_id', 'unit_name', 'assay', 'band']).agg(
    source_set=('source', lambda v: '+'.join(sorted(set(v)))), n_measurements=('id', 'size')).reset_index()
DM['n_before_cap'] = [int(nbef[(g, u, a, b)]) for g, u, a, b in zip(DM.group, DM.unit, DM.assay, DM.band)]
DM = DM.rename(columns={'band': 'split'})
DM[['unit_id', 'unit_name', 'source_set', 'assay', 'split', 'n_measurements', 'n_before_cap']].to_csv(os.path.join(A.out, 'data_matrix.tsv.gz'), sep='\t', index=False)
U = ALL.groupby(['group', 'unit', 'unit_id', 'unit_name', 'name']).agg(
    sources=('source', lambda v: '+'.join(sorted(set(v)))), n_assays=('assay', lambda v: len(set(v) - {'control'})),
    has_control=('assay', lambda v: int('control' in set(v))), n_measurements=('id', 'size'), first_date=('date', 'min'),
    splits=('band', lambda v: '+'.join(b for b in BANDS if b in set(v)))).reset_index()
U['first_date'] = U.first_date.dt.strftime('%Y-%m-%d')
ca_by_name = U[U.group == 'ChIP-Atlas'].groupby('name').size()
U['name_key'] = U.name
U['exact_name_match'] = np.where(U.group == 'ChIP-Atlas', np.where(U.name.isin(set(E.cell_key)), U.name, ''),
                                 np.where(U.name.isin(set(C.cell_key)), U.name, ''))
U['n_matching_units_other_sources'] = np.where(U.group == 'ChIP-Atlas', U.name.isin(set(E.cell_key)).astype(int),
                                               U.name.map(ca_by_name).fillna(0).astype(int))
U.rename(columns={'group': 'source_group'})[['unit_id', 'unit_name', 'source_group', 'sources', 'name_key', 'n_assays', 'has_control', 'n_measurements',
    'first_date', 'splits', 'exact_name_match', 'n_matching_units_other_sources']].to_csv(os.path.join(A.out, 'data_matrix_units.tsv'), sep='\t', index=False)

# ---- headline
NM = collections.OrderedDict()
NM['ENCODE + EpiATLAS cell types (pool)'] = len(names_ee)
NM['ChIP-Atlas cell-type names in scope'] = len(names_ca)
NM['exact matches after normalization'] = len(names_ee & names_ca)
NM['ChIP-Atlas in-scope states under a matching name'] = int(cs[cs.cell_key.isin(names_ee)].state.nunique())
NM['ChIP-Atlas kept measurements under a matching name'] = int(C.cell_key.isin(names_ee).sum())
rows = []
for b in BANDS:
    x = ALL[ALL.band == b]
    for src in ['ENCODE', 'EpiATLAS', 'ENCODE + EpiATLAS', 'ChIP-Atlas', 'all three']:
        d = x if src == 'all three' else x[(x.source == src) | (x.group == src)]
        ee = d[d.group != 'ChIP-Atlas']; cc = d[d.group == 'ChIP-Atlas']
        rows.append(dict(split=b, source=src, cell_types_encode_epiatlas=ee.unit.nunique(), cell_states_chipatlas=cc.unit.nunique(),
                         chipatlas_cell_type_names=cc.name.nunique(), units_plain_sum=ee.unit.nunique() + cc.unit.nunique(),
                         cell_type_names_merged=d.name.nunique(), assay_types=d[d.nc].assay.nunique(), measurements=len(d),
                         controls=int((~d.nc).sum())))
HEAD = pd.DataFrame(rows); save(HEAD, 'R6_headline.tsv')

# ---- per assay x split x source
pa = ALL.groupby(['assay', 'band', 'source']).size().unstack(['band', 'source']).reindex(PANEL).fillna(0).astype(int)
pa = pa.reindex(columns=pd.MultiIndex.from_product([BANDS, ['ENCODE', 'EpiATLAS', 'ChIP-Atlas']]), fill_value=0)
pa.columns = [f'{b}_{s}' for b, s in pa.columns]
for b in BANDS: pa[f'{b}_total'] = pa[[f'{b}_{s}' for s in ['ENCODE', 'EpiATLAS', 'ChIP-Atlas']]].sum(axis=1)
te = ALL[ALL.band == 'test']
pa['test_units_encode_epiatlas'] = te[te.group != 'ChIP-Atlas'].groupby('assay').unit.nunique().reindex(PANEL).fillna(0).astype(int)
pa['test_units_chipatlas'] = te[te.group == 'ChIP-Atlas'].groupby('assay').unit.nunique().reindex(PANEL).fillna(0).astype(int)
pa['testable_bam_sources_only'] = ((pa.test_ENCODE + pa.test_EpiATLAS >= 10) & (pa.test_units_encode_epiatlas >= 5))
pa['testable_three_sources'] = ((pa.test_total >= 10) & (pa.test_units_encode_epiatlas + pa.test_units_chipatlas >= 5))
va = ALL[ALL.band == 'validation']
pa['validation_units'] = va.groupby('assay').unit.nunique().reindex(PANEL).fillna(0).astype(int)
save(pa, 'R6_per_assay.tsv', index=True)

# ---- per year x source (kept), and undated in scope
ALL['year'] = ALL.date.dt.year
py = ALL.groupby(['year', 'source']).size().unstack('source').reindex(index=range(2009, 2025), columns=['ENCODE', 'EpiATLAS', 'ChIP-Atlas']).fillna(0).astype(int)
py['total'] = py.sum(axis=1); save(py, 'R6_per_year.tsv', index=True)
outside = {f'{s} {int(y)}': int(n) for (s, y), n in ALL[(ALL.year < 2009) | (ALL.year > 2024)].groupby(['source', 'year']).size().items()}
und = collections.OrderedDict()
und['ENCODE, undated in the pool'] = int(((pool.band == 'undated') & (pool.source == 'ENCODE')).sum())
und['EpiATLAS, undated in the pool'] = int(((pool.band == 'undated') & (pool.source == 'EpiATLAS')).sum())
und['ChIP-Atlas, undated in scope'] = int((cs.band == 'undated').sum())
und['ChIP-Atlas, undated in scope, non-control'] = int(((cs.band == 'undated') & (cs.assay != 'control')).sum())
und['ChIP-Atlas panel experiments with no GEO date (all)'] = int(ca.date.isna().sum())
und['ChIP-Atlas panel experiments with no GEO sample'] = int(ca.gsm.isna().sum())
und['kept measurements outside 2009 to 2024'] = json.dumps(outside)
pyp = pd.concat([pd_.assign(y=pd_.date.dt.year).groupby(['y', 'source']).size().unstack('source'),
                 csd.assign(y=csd.date.dt.year).groupby('y').size().rename('ChIP-Atlas')], axis=1).reindex(range(2009, 2025)).fillna(0).astype(int)
save(pyp, 'R6_per_year_before_cap.tsv', index=True)

# ---- strata: known = cell-type name (and pair) present in train of any source
tr = ALL[ALL.band == 'train']; trn = set(tr.name); trp = set(zip(tr.name, tr.assay)); tru = set(tr.unit)
trn_own = {g: set(d.name) for g, d in tr.groupby('group')}; trp_own = {g: set(zip(d.name, d.assay)) for g, d in tr.groupby('group')}
rows = []
for b in ['validation', 'test']:
    x = ALL[(ALL.band == b) & ALL.nc]
    for src in ['ENCODE', 'EpiATLAS', 'ChIP-Atlas', 'all three']:
        d = x if src == 'all three' else x[x.source == src]
        newc = ~d.name.isin(trn); rep = np.array([p in trp for p in zip(d.name, d.assay)], dtype=bool)
        r = dict(split=b, source=src, non_control=len(d), new_cell_type=int(newc.sum()), new_cell_type_names=int(d[newc].name.nunique()),
                 new_cell_type_units=int(d[newc].unit.nunique()), new_assay_in_known=int((~newc & ~rep).sum()), repeat_of_training_pair=int(rep.sum()))
        if src == 'ChIP-Atlas':
            r['known_name_but_state_not_in_train'] = int((~newc & ~d.unit.isin(tru)).sum())
        if src != 'all three':
            g = 'ChIP-Atlas' if src == 'ChIP-Atlas' else 'ENCODE + EpiATLAS'
            own_new = ~d.name.isin(trn_own[g]); own_rep = np.array([p in trp_own[g] for p in zip(d.name, d.assay)], dtype=bool)
            r['own_sources_only_new/new_assay/repeat'] = f"{int(own_new.sum())} / {int((~own_new & ~own_rep).sum())} / {int(own_rep.sum())}"
        rows.append(r)
STR = pd.DataFrame(rows); save(STR, 'R6_strata.tsv')

# ---- straddling
strad = collections.OrderedDict()
for g, d in ALL.groupby('group'):
    bs = d.groupby('unit').band.agg(lambda v: tuple(b for b in BANDS if b in set(v)))
    strad[g] = {' + '.join(k): int(v) for k, v in bs.value_counts().items()}
# in-scope ChIP-Atlas states whose in-band assay count is below 3
ab = csd[csd.assay != 'control'].groupby(['state', 'band']).assay.nunique()
strad['ChIP-Atlas (state, band) cells with fewer than 3 assays in the band'] = f"{int((ab < 3).sum())} of {len(ab)}"
abp = pd_[pd_.assay != 'control'].groupby(['cell_key', 'band']).assay.nunique()
strad['ENCODE + EpiATLAS (cell type, band) cells with fewer than 3 assays in the band'] = f"{int((abp < 3).sum())} of {len(abp)}"

# ---- processing shift
rows = []
for b in BANDS:
    x = ALL[ALL.band == b]
    for src in ['ENCODE', 'EpiATLAS', 'ChIP-Atlas', 'all three']:
        d = x if src == 'all three' else x[x.source == src]
        if not len(d): rows.append(dict(split=b, source=src, n=0)); continue
        rows.append(dict(split=b, source=src, n=len(d), paired_end_pct=round(100 * (d.layout == 'PE').mean(), 1),
                         layout_unknown_pct=round(100 * (~d.layout.isin(['PE', 'SE'])).mean(), 1),
                         read_length_le36_pct=round(100 * (d.read_length.dropna() <= 36).mean(), 1), read_length_median=d.read_length.median(),
                         read_length_known_pct=round(100 * d.read_length.notna().mean(), 1),
                         median_reads_million=round(d.reads.median() / 1e6, 1), reads_known_pct=round(100 * d.reads.notna().mean(), 1)))
SH = pd.DataFrame(rows); save(SH, 'R6_processing_shift.tsv')

# ====================================================================== 4. second method: recount from the written tables
cnt = collections.Counter(); raw = collections.Counter()
with open(os.path.join(A.scratch, 'chipatlas_in_scope_experiments.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['band'] != 'undated': raw[('ChIP-Atlas', r['band'], r['state'], r['assay'])] += 1
with open(A.dates) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['date']:
            d = r['date'][:10]; b = 'train' if d < '2018-07-12' else 'validation' if d < '2020-01-01' else 'test'
            raw[(r['source'], b, r['cell_key'], r['assay'])] += 1
ee = collections.Counter()
for (s, b, u, a), n in raw.items():
    if s == 'ChIP-Atlas': cnt[(s, b)] += min(n, 3)
    else: ee[(b, u, a)] += n
for (b, u, a), n in ee.items(): cnt[('ENCODE + EpiATLAS', b)] += min(n, 3)
second = {f'{s} {b}': cnt[(s, b)] for s in ['ENCODE + EpiATLAS', 'ChIP-Atlas'] for b in BANDS}
first = {f'{s} {b}': int(HEAD[(HEAD.source == s) & (HEAD.split == b)].measurements.iloc[0]) for s in ['ENCODE + EpiATLAS', 'ChIP-Atlas'] for b in BANDS}
chk['second method (csv recount, min(n, 3) per unit x assay x band) equals the headline'] = str(first == second) + ' ' + json.dumps(second)
assert first == second
# the headline totals of 2026-12-16 do not depend on which measurements the cap keeps
assert second == {'ENCODE + EpiATLAS train': 4051, 'ENCODE + EpiATLAS validation': 601, 'ENCODE + EpiATLAS test': 1320,
                  'ChIP-Atlas train': 3325, 'ChIP-Atlas validation': 1395, 'ChIP-Atlas test': 6446}, second
assert [int(HEAD[(HEAD.source == 'all three') & (HEAD.split == b)].measurements.iloc[0]) for b in BANDS] == [7376, 1996, 7766]
assert len(ALL) == 17138

summary = dict(checks=chk, redundancy=R, scope=SCOPE, names=NM, undated=und, straddling=strad, cutoffs=[str(T1.date()), str(T2.date())], log=LOG)
json.dump(summary, open(os.path.join(A.out, 'R6_summary.json'), 'w'), indent=1)
pd.crosstab([ca.r_study.rename('study_flag'), ca.r_acc.rename('accession_evidence')], [ca.r_link_encode.rename('link_ENCODE'), ca.r_link_epiatlas.rename('link_EpiATLAS')]).to_csv(os.path.join(A.out, 'R6_redundancy_crosstab.tsv'), sep='\t')
for k, v in summary.items():
    if isinstance(v, dict):
        print('\n##', k)
        for a, b in v.items(): print(f'  {a}: {b}')
for t in [HEAD, pa, py, STR, SH]: print(t.to_string(), '\n')
