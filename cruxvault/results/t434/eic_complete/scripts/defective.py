exec(open('build.py').read().split("census=[]")[0])
o=json.load(open('defective_search.json'))
cell_donor={'C02':'ENCDO451RUA','C17':'ENCDO000AAW','C24':'ENCDO000AAD','C35':'ENCDO271OUW','C39':'ENCDO339AAA','C47':'ENCDO793LXB','C49':'ENCDO793LXB'}
rows=[]
for t,v in o.items():
    e=v['exp']; xn=exp_info(e); nd={w[2] for vv in xn['reps'].values() for w in vv}; nlib={w[0] for vv in xn['reps'].values() for w in vv}
    nbs={w[1] for vv in xn['reps'].values() for w in vv}
    sup=set(xn['superseded_by'])
    for h in v['hits']:
        c=h['accession']; xc=exp_info(c)
        if xc is None: continue
        d=xc['d']; cd={w[2] for vv in xc['reps'].values() for w in vv}
        role='named' if c==e else 'successor' if c in sup else 'other'
        if role=='other':
            if not (cd & (nd|{cell_donor[t[:3]]})): continue
            pass
            pert=d.get('perturbed') or any((rr['library']['biosample'].get('treatments') or rr['library']['biosample'].get('genetic_modifications')) for rr in d['replicates'])
            if pert: continue
        why=[]
        if cd & nd: why.append('same donor as named experiment')
        if cell_donor[t[:3]] in cd: why.append('donor of the other EIC tracks of this cell')
        A=aligns(c)
        for rr in sorted(xc['reps']) :
            a=A.get(rr,{}); libs={w[0] for w in xc['reps'][rr]}; bss={w[1] for w in xc['reps'][rr]}
            row=dict(track=t,cell=t[:3],published_experiment=e,candidate_experiment=c,candidate_role=role,candidate_status=d['status'],
                superseded_by=','.join(xc['superseded_by']),lab=(d['lab'] or {}).get('title','') if isinstance(d['lab'],dict) else d['lab'],
                date_released=d.get('date_released',''),tissue=d['biosample_ontology']['term_name'],biosample_summary=d.get('biosample_summary',''),
                donor=','.join(sorted(cd)),why_listed='; '.join(why) or role,bio_rep=rr,rep_libraries=','.join(sorted(libs)),rep_biosamples=','.join(sorted(bss)),
                shares_library_with_named=bool(libs&nlib),shares_biosample_with_named=bool(bss&nbs))
            row.update(fdesc(a.get('filt'),'filtered')); row.update(fdesc(a.get('unfilt'),'unfiltered'))
            rows.append(row)
D=pd.DataFrame(rows).sort_values(['track','candidate_role','candidate_experiment','bio_rep'],key=lambda s: s.map({'named':0,'successor':1,'other':2}) if s.name=='candidate_role' else s)
D.to_csv('DEFECTIVE_CANDIDATES.tsv',sep='\t',index=False)
print(D.groupby(['track','candidate_role']).candidate_experiment.nunique().to_string())
print(D[D.candidate_role!='other'][['track','candidate_experiment','candidate_role','donor','bio_rep','rep_libraries','rep_biosamples','shares_biosample_with_named','filtered_accession','filtered_analysis','filtered_read_length','filtered_run_type']].to_string())
print(D[D.candidate_role=='other'].groupby('track').candidate_experiment.apply(lambda s: ','.join(sorted(set(s)))).to_string())
