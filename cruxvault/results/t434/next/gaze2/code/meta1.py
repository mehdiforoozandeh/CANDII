# gaze2 look 1-3: loss curves, covariate shift (metadata only), available-assay counts
import json, csv, collections, statistics as st, sys
R='/scratch/mforooz/t434/final/runs/final_mm_nd_trainonly/seed%d/log.jsonl'
out={}
for s in (0,1,2):
    rows=[json.loads(l) for l in open(R%s)]
    n=len(rows)
    def seg(a,b,key):
        v=[ (r['parts'][key] if key in r.get('parts',{}) else r[key]) for r in rows[int(a*n):int(b*n)] if (key in r.get('parts',{}) or key in r)]
        return round(st.mean(v),4) if v else None
    d={}
    for (a,b) in ((0.1,0.25),(0.25,0.5),(0.5,0.75),(0.75,0.9),(0.9,1.0)):
        d['%.2f-%.2f'%(a,b)]={k:seg(a,b,k) for k in ('loss','impute','correct','same','heldout_loss')}
    out['seed%d'%s]=d
    print('seed',s,json.dumps(d))
    hk=[(r['step'],r['heldout_loss']) for r in rows if 'heldout_loss' in r]
    print(' heldout pts',len(hk),hk[:3],hk[-3:])
T='/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34/measurements.tsv'
rows=list(csv.DictReader(open(T),delimiter='\t'))
print('in_eic',collections.Counter(r['in_eic'] for r in rows))
print('layer',collections.Counter(r['layer'] for r in rows))
print('unit',collections.Counter(r['unit'] for r in rows))
print('arm_knob',collections.Counter(r['arm_knob'] for r in rows))
base=[r for r in rows if r['unit']=='pooled' and r['arm_knob']=='' ]
print('pooled base rows',len(base),collections.Counter((r['in_eic'],r['layer']) for r in base))
# one row per eic_track: prefer layer order
seen={}
for r in base:
    k=r['eic_track'] or r['experiment']
    if k not in seen or (r['layer']!='uniform' and seen[k]['layer']=='uniform' and False): seen.setdefault(k,r)
tr=list(seen.values())
print('tracks',len(tr),collections.Counter(r['in_eic'] for r in tr))
for sp in sorted(set(r['in_eic'] for r in tr)):
    S=[r for r in tr if r['in_eic']==sp]
    dep=sorted(float(r['depth_reads'])/1e6 for r in S if r['depth_reads'])
    q=lambda p: round(dep[int(p*(len(dep)-1))],1) if dep else None
    print('==',sp,len(S),'depthM q10/50/90',q(.1),q(.5),q(.9))
    print('  run_type',dict(collections.Counter(r['run_type'] for r in S)))
    print('  read_len',dict(collections.Counter(r['read_length'] for r in S)))
    print('  lab',dict(collections.Counter(r['lab'][:18] for r in S)))
    print('  class',dict(collections.Counter(r['assay_class'] for r in S)))
    print('  runtype x class',dict(collections.Counter((r['run_type'][:6],r['assay_class']) for r in S)))
    print('  dedup',dict(collections.Counter(r['dedup'] for r in S)),'pipeline',dict(collections.Counter(r['pipeline'] for r in S)))
# availability: per target track, n training assays in same cell, n training cells with same assay
trn=[r for r in tr if r['in_eic']=='train']
cell_assays=collections.defaultdict(set); assay_cells=collections.defaultdict(set)
for r in trn: cell_assays[r['cell']].add(r['assay']); assay_cells[r['assay']].add(r['cell'])
for sp in sorted(set(r['in_eic'] for r in tr)):
    S=[r for r in tr if r['in_eic']==sp]
    na=[len(cell_assays[r['cell']]-{r['assay']}) for r in S]; nc=[len(assay_cells[r['assay']]-{r['cell']}) for r in S]
    print('avail',sp,'n same-cell train assays: hist',sorted(collections.Counter(na).items()))
    print('     ',sp,'n train cells with assay: min/med/max',min(nc),st.median(nc),max(nc))
    print('      has DNase in cell',sum('DNase-seq' in cell_assays[r['cell']]-{r['assay']} for r in S),'has ATAC',sum('ATAC-seq' in cell_assays[r['cell']]-{r['assay']} for r in S),'of',len(S))
print('train cells',len(cell_assays),'assays per train cell hist',sorted(collections.Counter(len(v) for v in cell_assays.values()).items()))
