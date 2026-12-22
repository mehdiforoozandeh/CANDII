# gaze2 look 7: blind target METADATA only (no signal file is opened): covariate shift and available inputs
import csv, collections, statistics as st
T='/scratch/mforooz/t434/holiday_blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M/measurements.tsv'
rows=list(csv.DictReader(open(T),delimiter='\t'))
print(collections.Counter((r['in_eic'],r['layer'],r['unit'],r['arm_knob']) for r in rows if r['in_eic']=='blind').most_common(12))
def tracks(sp):
    d={}
    for r in rows:
        if r['in_eic']!=sp or r['unit']!='pooled': continue
        k=r['eic_track'] or r['experiment']
        # prefer the unmodified base row; for blind take the row with arm_knob '' else first
        if k not in d or (r['arm_knob']=='' and d[k]['arm_knob']!=''): d[k]=r
    return list(d.values())
tr,va,bl=tracks('train'),tracks('val'),tracks('blind')
tr=[r for r in tr if r['arm_knob']=='']; va=[r for r in va if r['arm_knob']=='']
print(len(tr),len(va),len(bl)); print('blind arm of chosen rows',collections.Counter((r['layer'],r['arm_knob'],r['arm_value']) for r in bl))
def desc(name,S):
    S=[r for r in S if r['assay_class']!='control']
    dep=sorted(float(r['depth_reads'])/1e6 for r in S if r['depth_reads'])
    q=lambda p: round(dep[int(p*(len(dep)-1))],1)
    print('==',name,len(S),'depth M q10/50/90/max',q(.1),q(.5),q(.9),dep[-1])
    for k in ('run_type','read_length','lab','platform','pipeline','dedup','assay_class'):
        print('  ',k,dict(collections.Counter(r[k][:22] for r in S).most_common(9)))
    print('   class x run',dict(collections.Counter((r['assay_class'],r['run_type'][:6]) for r in S)))
    return S
tr=desc('train',tr); va=desc('val',va); bl=desc('blind',bl)
# for each scored target: training experiments that share (class, run type), (class, run type, lab), and depth within 2x
def support(S,pool,name):
    res=collections.Counter(); ex=[]
    for r in S:
        same=[t for t in pool if t['assay_class']==r['assay_class'] and t['run_type']==r['run_type'] and t['measurement_id']!=r['measurement_id']]
        samelab=[t for t in same if t['lab']==r['lab']]
        d=float(r['depth_reads']); near=[t for t in same if 0.5<=float(t['depth_reads'])/d<=2]
        sa=[t for t in pool if t['assay']==r['assay'] and t['run_type']==r['run_type']]
        ex.append((len(same),len(samelab),len(near),len(sa)))
    for i,lab in enumerate(('same class+run type','..+same lab','..+depth within 2x','same ASSAY+run type')):
        v=[e[i] for e in ex]; print(f'  {name}: train experiments with {lab}: median {st.median(v)}, n targets with 0: {sum(x==0 for x in v)}, with <=4: {sum(x<=4 for x in v)} of {len(v)}')
support(va,tr,'val'); support(bl,tr+va,'blind (train+val pool)')
# availability
def avail(S,pool,name):
    ca=collections.defaultdict(set); ac=collections.defaultdict(set)
    for t in pool: ca[t['cell']].add(t['assay']); ac[t['assay']].add(t['cell'])
    na=[len(ca[r['cell']]-{r['assay']}) for r in S]; nc=[len(ac[r['assay']]-{r['cell']}) for r in S]
    print(f'  {name}: same-cell input assays: min/q25/med/q75/max',min(na),sorted(na)[len(na)//4],st.median(na),sorted(na)[3*len(na)//4],max(na),'| hist bins <=3:',sum(x<=3 for x in na),'4-9:',sum(4<=x<=9 for x in na),'>=10:',sum(x>=10 for x in na))
    print(f'  {name}: cells with the target assay: min/med/max',min(nc),st.median(nc),max(nc),'| <=5:',sum(x<=5 for x in nc))
    print(f'  {name}: DNase or ATAC among inputs:',sum(bool({"DNase-seq","ATAC-seq"}&(ca[r["cell"]]-{r["assay"]})) for r in S),'of',len(S))
    return na
avail(va,tr,'val (train pool)'); nb=avail(bl,tr+va,'blind (train+val pool)'); avail(tr,tr,'train as its own target')
print('blind by assay',dict(collections.Counter(r['assay'] for r in bl)))
print('blind by cell',dict(collections.Counter(r['cell'] for r in bl)))
print('blind low-input targets',[(r['eic_track'],r['assay'],n) for r,n in zip(bl,nb) if n<=3])
