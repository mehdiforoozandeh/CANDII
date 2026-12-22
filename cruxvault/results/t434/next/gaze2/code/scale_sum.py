# gaze2 look 6 summary: accuracy of the model alone and of the ridge by block size; share of the half-split ceiling; shared error
import json, sys, statistics as st, math
D=json.load(open(sys.argv[1])); KS=['1','8','40','200','1000','4000']; BP={'1':'25 bp','8':'200 bp','40':'1 kb','200':'5 kb','1000':'25 kb','4000':'100 kb'}
CORE={'H3K4me3','H3K4me1','H3K27ac','H3K27me3','H3K9me3','H3K36me3'}
BROADLONG={'H3K9me3','H3K27me3','H3K36me3','H3K79me2','H4K20me1','H3K79me1'}
def grp(name,S):
    print(f'\n{name} (n={len(S)})')
    print('| block | r model | r ridge | ridge - model (SE) | r model vs ridge | r halves | ceiling r | model r / ceiling | corr of the two residuals | residual variance kept, model | same, ridge | same, half difference | R2 model | R2 model+ridge |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for k in KS:
        g=lambda key:[r['scales'][k][key] for r in S]
        d=[b-a for a,b in zip(g('r_model'),g('r_ridge'))]; se=st.stdev(d)/math.sqrt(len(d)) if len(d)>1 else float('nan')
        ceil=[math.sqrt(max(2*h/(1+h),1e-9)) for h in g('r_halves')]   # r of the pooled track with the noise-free signal (Spearman-Brown)
        frac=[m/c for m,c in zip(g('r_model'),ceil)]
        keep=lambda key:[r['scales'][k][key]/r['scales']['1'][key] for r in S]
        print(f"| {BP[k]} | {st.mean(g('r_model')):.3f} | {st.mean(g('r_ridge')):.3f} | {st.mean(d):+.3f} ({se:.3f}) | {st.mean(g('r_model_ridge')):.3f} | {st.mean(g('r_halves')):.3f} | {st.mean(ceil):.3f} | {st.mean(frac):.3f} | {st.mean(g('corr_res_model_ridge')):.3f} | {st.mean(keep('var_res_model')):.3f} | {st.mean(keep('var_res_ridge')):.3f} | {st.mean(keep('var_half_diff')):.4f} | {st.mean([x*x for x in g('r_model')]):.3f} | {st.mean(g('r2_both')):.3f} |")
grp('All validation experiments',D)
for c in ('narrow_histone','broad_histone','accessibility_dnase'): grp(c,[r for r in D if r['cls']==c])
grp('Blind-type core histone marks',[r for r in D if r['assay'] in CORE])
grp('Long-domain marks (H3K9me3, H3K27me3, H3K36me3, H3K79me1/2, H4K20me1)',[r for r in D if r['assay'] in BROADLONG])
grp('Histone marks not on the blind board',[r for r in D if r['assay'] not in CORE and r['cls']!='accessibility_dnase'])
print('\nControl-fold strata at 25 bp (mean over experiments)')
for name in D[0]['ctl_strata']:
    g=lambda key:[r['ctl_strata'][name][key] for r in D if r['ctl_strata'][name][key] is not None]
    print(f"| {name} | bins {st.mean(g('share_bins')):.4f} | squared residual share, model {st.mean(g('share_sqres_model')):.4f} | ridge {st.mean(g('share_sqres_ridge')):.4f} | mean residual model {st.mean(g('mean_res_model')):+.3f} | ridge {st.mean(g('mean_res_ridge')):+.3f} |")
