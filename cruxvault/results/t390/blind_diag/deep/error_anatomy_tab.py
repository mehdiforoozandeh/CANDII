import json,glob,sys,os
S=sys.argv[1]
A={'M01':'ATAC','M02':'DNase','M16':'K27ac','M17':'K27me3','M18':'K36me3','M20':'K4me1','M22':'K4me3','M29':'K9me3'}
rows=[]
for f in sorted(glob.glob(S+'/*/*.json')):
    r=json.load(open(f)); rows.append(r)
def g(x): return f"{x:.3g}"
print("exp assay board | r rS r_log1p | nmse bestaff_nmse | bias2 sdmis decor (frac of mse) | sse_top0.01/0.1/1 by pred | by truth | cov_top 0.1/1 pred | cov 0.1/1 truth | r-drop0.1pred r-drop0.1truth | overpred share")
for r in rows:
    s=r['shares']; m=r['mse']
    print(r['exp'],A.get(r['exp'][3:],'?'),r['board'],'|',g(r['pearson']),g(r['spearman']),g(r['pearson_log1p']),'|',g(r['nmse']),g(r['nmse_best_affine']),'|',
      g(r['mse_bias2']/m),g(r['mse_sd_mismatch']/m),g(r['mse_decorrelation']/m),'|',
      *[g(s[f'top{q}pct_by_pred']['sse_share']) for q in ('0.01','0.1','1')],'|',
      *[g(s[f'top{q}pct_by_truth']['sse_share']) for q in ('0.01','0.1','1')],'|',
      *[g(s[f'top{q}pct_by_pred']['cov_share']) for q in ('0.1','1')],'|',
      *[g(s[f'top{q}pct_by_truth']['cov_share']) for q in ('0.1','1')],'|',
      g(r['pearson_drop_top0.1pct_pred']),g(r['pearson_drop_top0.1pct_truth']),'|',g(r['sse_share_overpred']))
print()
print("exp board | chr21: r raw aff iso iso_in | nmse raw aff iso iso_in | gw alt split: r raw iso, nmse raw aff iso")
for r in rows:
    c=r['chr9_to_chr21']; d=r['gw_alt_chrom_split']
    print(r['exp'],r['board'],'|',*[g(c[k]) for k in ('pearson_raw','pearson_affine','pearson_iso','pearson_iso_insample')],'|',*[g(c[k]) for k in ('nmse_raw','nmse_affine','nmse_iso','nmse_iso_insample')],'|',g(d['pearson_raw']),g(d['pearson_iso']),g(d['pearson_iso_insample']),'|',g(d['nmse_raw']),g(d['nmse_affine']),g(d['nmse_iso']), 'coef',[round(x,3) for x in d['affine_coef']])
print()
print("exp board | pred q50 q90 q99 q99.9 max | truth q50 q90 q99 q99.9 max | top0.1%pred: mean pred/truth | top0.1%truth: mean pred/truth")
for r in rows:
    q=r['quantiles']; s=r['shares']
    print(r['exp'],r['board'],'|',*[g(x) for x in q['pred']],'|',*[g(x) for x in q['truth']],'|',g(s['top0.1pct_by_pred']['mean_pred']),g(s['top0.1pct_by_pred']['mean_truth']),'|',g(s['top0.1pct_by_truth']['mean_pred']),g(s['top0.1pct_by_truth']['mean_truth']))
