# gaze2 look 9: the blend's gain over the model alone on validation, by assay set and by count of input assays
import csv, statistics as st, math
gap={r['track']:r for r in csv.DictReader(open('rows_gap.tsv'),delimiter='\t')}
av={r['track']:r for r in csv.DictReader(open('avail.tsv'),delimiter='\t') if r['split']=='val'}
CORE={'H3K4me3','H3K4me1','H3K27ac','H3K27me3','H3K9me3','H3K36me3'}; ACC={'DNase-seq','ATAC-seq'}
R=[dict(gap[t],**av[t]) for t in gap if t in av]
print('joined',len(R))
def line(name,S):
    if len(S)<2: print(name,'n=',len(S)); return
    f=lambda k:[float(r[k]) for r in S]
    d=[float(r['r_blend'])-float(r['r_model']) for r in S]; d2=[float(r['r_ridge'])-float(r['r_model']) for r in S]
    se=lambda v: st.stdev(v)/math.sqrt(len(v))
    print(f"{name:44s} n={len(S):2d} r_model={st.mean(f('r_model')):.3f} r_ridge={st.mean(f('r_ridge')):.3f} r_blend={st.mean(f('r_blend')):.3f} | blend-model r: {st.mean(d):+.4f} (SE {se(d):.4f}), better in {sum(x>0 for x in d)} | ridge-model r: {st.mean(d2):+.4f} (SE {se(d2):.4f}) | log mse model/blend: {st.mean(f('lmse_model_vs_blend')):+.3f} (SE {se(f('lmse_model_vs_blend')):.3f})")
line('all validation',R)
line('blind-type histone (6 core marks)',[r for r in R if r['assay'] in CORE])
line('DNase-seq',[r for r in R if r['assay'] in ACC])
line('other histone (not on the blind board)',[r for r in R if r['assay'] not in CORE|ACC])
for lo,hi in ((0,3),(4,9),(10,99)): line(f'input assays {lo}-{hi}',[r for r in R if lo<=int(r['n_input_assays'])<=hi])
for lo,hi in ((0,3),(4,9),(10,99)): line(f'core marks, input assays {lo}-{hi}',[r for r in R if r['assay'] in CORE and lo<=int(r['n_input_assays'])<=hi])
line('core marks, cells with assay >=12',[r for r in R if r['assay'] in CORE and int(r['n_cells_with_assay'])>=12])
print('other-histone tracks:',sorted((r['track'],r['assay'],r['n_input_assays'],r['n_cells_with_assay']) for r in R if r['assay'] not in CORE|ACC))
