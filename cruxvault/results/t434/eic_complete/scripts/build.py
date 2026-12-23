import json, os, collections, re, pandas as pd
exec(open('ana.py').read())
FIX='/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/tests/fixtures/eic_published_accessions.tsv'
p=pd.read_csv(FIX,sep='\t',comment='#')
m=pd.read_csv('t/measurements.tsv',sep='\t',dtype=str); m['arm']=m.measurement_id.str.split('.',n=3).str[3]
b=pd.read_csv('bl/m_uncapped.tsv',sep='\t',dtype=str); b['arm']=b.measurement_id.str.split('.',n=3).str[3]
b['on_disk']=~b.counts_path.str.contains('NOT_BUILT')   # verified on Nibi: only non-placeholder base paths exist
m['on_disk']=True                                       # verified on Fir: 2780/2780 counts_path exist
B=pd.read_csv('eic/build_list.tsv',sep='\t',dtype=str)
store=set(open('store_exps.txt').read().split())
ARMS=['depth0.50','depth0.25','depth0.125','nodedup','mapq0']

def vnum(t):
    mm=re.search(r'v(\d+)\.(\d+)\.(\d+)',t or ''); return tuple(int(x) for x in mm.groups()) if mm else (0,0,0)
def count_of(f):
    for q in f.get('quality_metrics',[]):
        if not isinstance(q,dict): continue
        t=q['@type'][0]
        if t in ('ChipAlignmentQualityMetric','AtacAlignmentQualityMetric') and 'mapped_reads' in q:
            return q['mapped_reads'], q.get('paired_reads',0)
        if t=='SamtoolsStatsQualityMetric' and 'reads mapped' in q:
            return q['reads mapped'], q.get('reads mapped and paired',q.get('reads paired',0))
    return None, None
def aligns(e):
    """per bio rep: best GRCh38 filtered and unfiltered alignment; ENCODE4 released first."""
    x=exp_info(e)
    if x is None: return {}
    out=collections.defaultdict(dict)
    for f in x['bams']:
        if len(f['biological_replicates'])!=1: continue
        r=f['biological_replicates'][0]; kind={'alignments':'filt','unfiltered alignments':'unfilt','redacted alignments':'filt_redacted','redacted unfiltered alignments':'unfilt_redacted'}.get(f['output_type'])
        if not kind: continue
        t=ana_titles(f)
        rank=(f['status']=='released', 'ENCODE4' in t, vnum(t))
        cur=out[r].get(kind)
        if cur is None or rank>cur[0]: out[r][kind]=(rank,f)
    return {r:{k:v[1] for k,v in d.items()} for r,d in out.items()}
def fdesc(f, pre):
    if f is None: return {pre+'_accession':'',pre+'_status':'',pre+'_analysis':'',pre+'_size':'',pre+'_md5':'',pre+'_read_length':'',pre+'_run_type':'',pre+'_mapped_reads':'',pre+'_mapped_pairs':'',pre+'_mapped_unpaired_reads':''}
    n,pe=count_of(f); rt=f.get('mapped_run_type','')
    return {pre+'_accession':f['accession'],pre+'_status':f['status'],pre+'_analysis':ana_titles(f),pre+'_size':f['file_size'],pre+'_md5':f['md5sum'],
            pre+'_read_length':f.get('mapped_read_length',''),pre+'_run_type':rt,pre+'_mapped_reads':'' if n is None else n,
            pre+'_mapped_pairs':('' if n is None else pe//2), pre+'_mapped_unpaired_reads':('' if n is None else n-pe)}
def exp_meta(e):
    x=exp_info(e); d=x['d']
    reps={k:sorted(v) for k,v in x['reps'].items()}
    return dict(status=x['status'],superseded_by=','.join(x['superseded_by']),
        donors=','.join(sorted({v[2] for vv in x['reps'].values() for v in vv})),
        biosamples=','.join(sorted({v[1] for vv in x['reps'].values() for v in vv})),
        libraries=';'.join(f"rep{k}:"+','.join(v[0] for v in reps[k]) for k in sorted(reps)),
        tissue=d['biosample_ontology']['term_name'] if isinstance(d['biosample_ontology'],dict) else '',
        controls=','.join(x['controls']))
def rel_reps(e):
    x=exp_info(e); s={r for a,v in x['fq'].items() if v[0]=='released' for r in v[1]}
    if not s: s={r for a,v in x['fq'].items() for r in v[1]}   # archived experiment: reps with any reads
    return sorted(s)

census=[]; gaps=[]
for _,r in p.iterrows():
    split={'training_data':'train','validation_data':'val','blind_data':'blind'}[r.data_type]
    e=r.experiment; T=b if split=='blind' else m
    s=T[(T.experiment==e)&(T.in_eic==split)]
    base=s[(s.unit=='pooled')&(s.arm=='base')&(s.layer!='testbed')]
    base_ok=bool(len(base)) and base.on_disk.all()
    exp_reps=rel_reps(e); x=exp_info(e)
    pipe=';'.join(B[(B.experiment==e)&(B.unit=='pooled')&(B.arm=='base')].pipeline)
    if 'native' in pipe: exp_reps=sorted(x['reps'])
    br=s[(s.arm=='base')&s.unit.str.match(r'^br\d+$')]
    br_ok={int(u[2:]) for u,o in zip(br.unit,br.on_disk) if o}
    br_listed={int(u[2:]) for u in br.unit}
    need_br=exp_reps if len(exp_reps)>1 else []
    miss_br=[k for k in need_br if k not in br_ok]
    arms_present=sorted(set(s[(s.unit=='pooled')&s.on_disk&(s.layer!='testbed')].arm)&set(ARMS))
    # reads used by the pooled base vs portal
    used=set(str(B[(B.experiment==e)&(B.unit=='pooled')&(B.arm=='base')].fastq_files.head(1).squeeze() if len(B[(B.experiment==e)&(B.unit=='pooled')&(B.arm=='base')]) else '').split(';'))-{''}
    used_reps=sorted({rr for a in used if a in x['fq'] for rr in x['fq'][a][1]}) if 'native' not in pipe else sorted(x['reps'])
    if split=='blind':
        used_reps=sorted(exp_reps) # blind pooled built by EIC_REPRO recipe; reps not traceable from this table
    classes=[]
    if not base_ok: classes.append('base_view_absent')
    if base_ok and split!='blind' and len(exp_reps)>1 and set(used_reps)<set(exp_reps): classes.append('pooled_view_omits_replicate')
    if miss_br: classes.append('replicate_views_absent')
    if split!='blind' and base_ok and len(arms_present)<5:
        exp_arms={t.split(':')[0].split('.',3)[3] for t in ';'.join(B[B.experiment==e].expected_measurements.fillna('')).split(';') if t.count('.')>=3}
        if set(ARMS)&exp_arms-set(arms_present): classes.append('derived_views_absent')
    if x['status']!='released': classes.append('named_experiment_archived')
    meta=exp_meta(e)
    census.append(dict(split=split,track=r.filename,cell=r.cell_type,assay=r.assay,experiment=e,portal_status=meta['status'],superseded_by=meta['superseded_by'],
        donor=meta['donors'],portal_bio_reps=','.join(map(str,sorted(x['reps']))),reps_with_released_reads=','.join(map(str,rel_reps(e))) if x['status']=='released' else '',
        in_corpus_store_eic=e in store, table=('eic_v1_4 (fir)' if split!='blind' else 'eic_v1_3_blind_t399 (nibi)'),
        n_table_rows=len(s), pooled_base_present=base_ok, base_layer=','.join(sorted(set(base.layer))),
        replicate_views_present=','.join(f'br{k}' for k in sorted(br_ok)), replicate_views_listed_not_built=','.join(f'br{k}' for k in sorted(br_listed-br_ok)),
        replicate_views_needed=','.join(f'br{k}' for k in need_br), derived_views_present=','.join(arms_present),
        build_pipeline=pipe, reps_in_pooled_reads=','.join(map(str,used_reps)), gap_classes=';'.join(classes)))
    if not classes: continue
    # one manifest row per missing unit
    units=[]
    if 'base_view_absent' in classes: units.append(('pooled','base_view_absent'))
    if 'pooled_view_omits_replicate' in classes: units.append(('pooled','pooled_view_omits_replicate'))
    for k in miss_br: units.append((f'br{k}','replicate_views_absent'))
    if 'derived_views_absent' in classes: units.append(('pooled','derived_views_absent'))
    if not units and 'named_experiment_archived' in classes: units.append(('pooled','named_experiment_archived_only'))
    srcs=[(e,'named')]+[(sx,'successor') for sx in meta['superseded_by'].split(',') if sx]
    for unit,cls in units:
        for se,role in srcs:
            A=aligns(se); sm=exp_meta(se)
            if unit=='pooled' or role=='named':
                reps_for=sorted(A) if unit=='pooled' else [int(unit[2:])]
            else:   # successor: the rep that shares a library with the named rep, else every rep
                nl=set(v[0] for v in x['reps'].get(int(unit[2:]),[])); sx=exp_info(se)
                hit=[k for k,v in sx['reps'].items() if nl & {w[0] for w in v}]
                reps_for=sorted(hit) if hit else sorted(A)
            for rr in reps_for or [None]:
                a=A.get(rr,{}) if rr is not None else {}
                ctl=[]
                for c in sm['controls'].split(','):
                    if not c: continue
                    ca=aligns(c)
                    ctl.append(c+'['+(';'.join(f"rep{k}:{v['filt'].accession if False else v['filt']['accession']}({ana_titles(v['filt'])},{v['filt']['status']})" for k,v in sorted(ca.items()) if 'filt' in v) or 'no GRCh38 filtered alignment')+']')
                row=dict(split=split,track=r.filename,cell=r.cell_type,assay=r.assay,published_experiment=e,gap=cls,missing_unit=unit,
                    source_experiment=se,source_role=role,source_status=sm['status'],source_donor=sm['donors'],source_biosample=sm['biosamples'],source_libraries=sm['libraries'],
                    bio_rep=rr if rr is not None else '')
                row.update(fdesc(a.get('filt') or a.get('filt_redacted'),'filtered'))
                row.update(fdesc(a.get('unfilt') or a.get('unfilt_redacted'),'unfiltered'))
                row['control_experiments']=' '.join(ctl)
                srep=exp_info(se)['reps'].get(rr,[]) if rr is not None else []
                nlib={v[0] for vv in x['reps'].values() for v in vv}
                row['rep_libraries']=','.join(sorted(v[0] for v in srep))
                row['shares_library_with_named']=bool(nlib & {v[0] for v in srep}) if role!='named' else ''
                row['our_control_measurement']=';'.join(sorted(set(base.control_measurement_id.dropna()))) if len(base) else ''
                f=a.get('filt'); 
                row['released_encode4_filtered']= bool(f and f['status']=='released' and 'ENCODE4' in ana_titles(f))
                gaps.append(row)
C=pd.DataFrame(census); G=pd.DataFrame(gaps)
C.to_csv('CENSUS.tsv',sep='\t',index=False); G.to_csv('MANIFEST_GAPS.tsv',sep='\t',index=False)
print(C.groupby('split').apply(lambda d: pd.Series(dict(n=len(d),in_store=d.in_corpus_store_eic.sum(),base=d.pooled_base_present.sum(),gapfree=(d.gap_classes=='').sum()))))
print(C[C.gap_classes!=''].groupby(['split','assay','gap_classes']).size().to_string())
print(len(G))

# fill route per (track, gap, unit): named = the named experiment carries a released ENCODE4 GRCh38
# alignment for every replicate the unit needs (unfiltered for derived views, filtered otherwise);
# successor_only = only its successor does (a different library: the verification step decides).
def ok(d,col): return (d[col+'_status']=='released')&d[col+'_analysis'].fillna('').str.contains('ENCODE4')
G['_f']=ok(G,'filtered'); G['_u']=ok(G,'unfiltered'); route={}
for k,d in G.groupby(['track','gap','missing_unit']):
    need='_u' if k[1]=='derived_views_absent' else '_f'
    n=d[d.source_role=='named']; s=d[d.source_role=='successor']
    route[k]='named' if len(n) and n[need].all() else 'successor_only' if len(s) and s[need].all() else 'none'
G['fill_route']=[route[(a,b,c)] for a,b,c in zip(G.track,G.gap,G.missing_unit)]
G.drop(columns=['_f','_u']).to_csv('MANIFEST_GAPS.tsv',sep='\t',index=False)
