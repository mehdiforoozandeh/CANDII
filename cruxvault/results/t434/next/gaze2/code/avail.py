# gaze2 look 8: per scored target, the count of same-cell input assays (metadata only), and the training-mask regime
import csv, collections, random, statistics as st
T='/scratch/mforooz/t434/holiday_blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M/measurements.tsv'
rows=[r for r in csv.DictReader(open(T),delimiter='\t') if r['unit']=='pooled' and r['arm_knob']=='' and r['assay_class']!='control']
d={}
for r in rows: d.setdefault((r['in_eic'],r['eic_track'] or r['experiment']),r)
tr=[r for (s,_),r in d.items() if s=='train']; va=[r for (s,_),r in d.items() if s=='val']; bl=[r for (s,_),r in d.items() if s=='blind']
def table(S,pool,split):
    ca=collections.defaultdict(set); ac=collections.defaultdict(set)
    for t in pool: ca[t['cell']].add(t['assay']); ac[t['assay']].add(t['cell'])
    for r in S:
        inp=sorted(ca[r['cell']]-{r['assay']})
        print('\t'.join(map(str,(split,r['eic_track'],r['cell'],r['assay'],r['assay_class'],r['run_type'],r['read_length'],r['lab'][:12],len(inp),len(ac[r['assay']]-{r['cell']}),int('DNase-seq' in inp),','.join(inp) if len(inp)<=3 else ''))))
print('split\ttrack\tcell\tassay\tassay_class\trun_type\tread_length\tlab\tn_input_assays\tn_cells_with_assay\tdnase_input\tinputs_if_le3')
table(va,tr,'val'); table(bl,tr+va,'blind')
# training-mask regime: uniform scheme, p ~ U(0.2,0.8), each non-control track of the cell masked with p (dataset.py DEFAULTS mask_prob_range)
random.seed(0); n_by_cell=collections.Counter(r['cell'] for r in tr)
for how in ('cell-uniform','track-uniform'):
    cells=list(n_by_cell); w=[1]*len(cells) if how=='cell-uniform' else [n_by_cell[c] for c in cells]
    vis=[]
    for _ in range(200000):
        c=random.choices(cells,w)[0]; n=n_by_cell[c]; p=random.uniform(0.2,0.8)
        m=[random.random()<p for _ in range(n)]
        k=n-sum(m)
        vis+= [k]*sum(m)   # one entry per masked (imputation target) track
    h=collections.Counter(min(v,10) for v in vis); tot=len(vis)
    print('#SIM',how,'share of imputation targets with visible same-cell assays = 0:',round(h[0]/tot,3),'1:',round(h[1]/tot,3),'2-3:',round((h[2]+h[3])/tot,3),'4-9:',round(sum(h[i] for i in range(4,10))/tot,3),'>=10:',round(h[10]/tot,3))
print('#train cells by n assays',sorted(collections.Counter(n_by_cell.values()).items()))
