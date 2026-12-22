# gaze2 look 13 (second method for the input-count lead): share of the half-split ceiling reached by the model alone, count space, by count of input assays
import json, csv, sys, statistics as st, math
D=json.load(open(sys.argv[1])); av={r['track']:r for r in csv.DictReader(open('avail.tsv'),delimiter='\t') if r['split']=='val'}
CORE={'H3K4me3','H3K4me1','H3K27ac','H3K27me3','H3K9me3','H3K36me3'}
def frac(r,k):
    s=r['scales'][k]; c=math.sqrt(max(2*s['r_halves']/(1+s['r_halves']),1e-9)); return s['r_model']/c, s['r_ridge']/c
def line(name,S):
    if len(S)<2: print(name,'n',len(S)); return
    o=[]
    for k,bp in (('1','25 bp'),('40','1 kb'),('1000','25 kb')):
        m=[frac(r,k)[0] for r in S]; q=[frac(r,k)[1] for r in S]
        o.append(f"{bp}: model {st.mean(m):.3f} (SE {st.stdev(m)/math.sqrt(len(m)):.3f}), ridge {st.mean(q):.3f}")
    print(f"{name:40s} n={len(S):2d} | "+' | '.join(o))
H=[r for r in D if r['cls']!='accessibility_dnase']
line('all histone',H)
for lo,hi in ((0,3),(4,9),(10,99)): line(f'histone, input assays {lo}-{hi}',[r for r in H if lo<=int(av[r['track']]['n_input_assays'])<=hi])
C=[r for r in H if r['assay'] in CORE]; line('core marks',C); line('non-core marks',[r for r in H if r['assay'] not in CORE])
for lo,hi in ((0,5),(6,99)): line(f'core marks, input assays {lo}-{hi}',[r for r in C if lo<=int(av[r['track']]['n_input_assays'])<=hi])
x=[int(av[r['track']]['n_input_assays']) for r in H]; y=[frac(r,'40')[0] for r in H]
rk=lambda v:[sorted(v).index(a) for a in v]; a,b=rk(x),rk(y); ma,mb=st.mean(a),st.mean(b)
print('spearman(n input assays, model r / ceiling at 1 kb), histone n=%d: %.3f'%(len(H),sum((i-ma)*(j-mb) for i,j in zip(a,b))/math.sqrt(sum((i-ma)**2 for i in a)*sum((j-mb)**2 for j in b))))
xc=[int(av[r['track']]['n_input_assays']) for r in C]; yc=[frac(r,'40')[0] for r in C]; a,b=rk(xc),rk(yc); ma,mb=st.mean(a),st.mean(b)
print('same, core marks n=%d: %.3f'%(len(C),sum((i-ma)*(j-mb) for i,j in zip(a,b))/math.sqrt(sum((i-ma)**2 for i in a)*sum((j-mb)**2 for j in b))))
