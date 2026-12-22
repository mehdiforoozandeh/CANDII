# gaze2 look 12 summary
import json, sys, statistics as st, math
D=json.load(open(sys.argv[1])); BP={'200':'5 kb','1000':'25 kb','4000':'100 kb'}
rows=[r for r in D['rows'] if r['has_control']]
print('experiments with their own control:',len(rows),'of',len(D['rows']))
print('| block | corr(model residual, own control) mean [min, max] | share with |corr| > 0.2 | same for the ridge residual | corr(truth, control) | corr(model, control) | R2 model | R2 model + control | gain (SE) | R2 ridge | R2 ridge + control |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for k in BP:
    g=lambda key:[r['k'][k][key] for r in rows]
    c=g('corr_res_model_control'); gain=[b-a for a,b in zip(g('r2_model'),g('r2_model_plus_control'))]
    print(f"| {BP[k]} | {st.mean(c):+.3f} [{min(c):+.3f}, {max(c):+.3f}] | {sum(abs(x)>0.2 for x in c)}/{len(c)} | {st.mean(g('corr_res_ridge_control')):+.3f} | {st.mean(g('corr_truth_control')):+.3f} | {st.mean(g('corr_model_control')):+.3f} | {st.mean(g('r2_model')):.3f} | {st.mean(g('r2_model_plus_control')):.3f} | {st.mean(gain):+.4f} ({st.stdev(gain)/math.sqrt(len(gain)):.4f}) | {st.mean(g('r2_ridge')):.3f} | {st.mean(g('r2_ridge_plus_control')):.3f} |")
for cls in ('narrow_histone','broad_histone'):
    S=[r for r in rows if r['cls']==cls]; k='4000'
    c=[r['k'][k]['corr_res_model_control'] for r in S]; gain=[r['k'][k]['r2_model_plus_control']-r['k'][k]['r2_model'] for r in S]
    print(cls,'100 kb: n',len(S),'corr(model residual, control) mean',round(st.mean(c),3),'R2 gain',round(st.mean(gain),4))
top=sorted(rows,key=lambda r:-abs(r['k']['4000']['corr_res_model_control']))[:8]
print('largest |corr| at 100 kb:',[(r['track'],r['assay'],round(r['k']['4000']['corr_res_model_control'],2)) for r in top])
print('\nCorrelation between the model residuals of two validation experiments')
print('| block | pair type | pairs | model residual: mean | median [q25, q75] | ridge residual: mean |'); print('|---|---|---|---|---|---|')
for k in BP:
    for n,v in D['pairs'][k].items(): print(f"| {BP[k]} | {n} | {v['n_pairs']} | {v['model_mean']:+.3f} | {v['model_median']:+.3f} [{v['model_q25']:+.3f}, {v['model_q75']:+.3f}] | {v['ridge_mean']:+.3f} |")
