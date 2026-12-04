import h5py,numpy as np,csv,sys
cov={r["track"]:r for r in csv.DictReader(open("/scratch/mforooz/eicx_blind/entry/cov_blind.tsv"),delimiter="\t")}
for t in sys.argv[1:]:
  g=h5py.File(cov[t]["observed_counts"],"r"); h=h5py.File(f"/scratch/mforooz/eicx_blind/tv_blindavg/counts/{t}.h5","r")
  for ch in ["chr9","chr21"]:
    o=g[ch][:].astype(float); m=h["mu"][ch][:].astype(float); nb=h["n"][ch][:].astype(float); n=min(len(o),len(m)); o,m,nb=o[:n],m[:n],nb[:n]
    r=np.corrcoef(o,m)[0,1]; rl=np.corrcoef(np.log1p(o),np.log1p(m))[0,1]
    top=np.argsort(m)[-6:]
    print(t,ch,"r %.3f rlog %.3f | mu q50/q99/q999/max %.1f/%.1f/%.1f/%.0f | obs %.1f/%.1f/%.1f/%.0f"%(r,rl,*np.quantile(m,[.5,.99,.999]),m.max(),*np.quantile(o,[.5,.99,.999]),o.max()))
    print("   top mu bins (bin, mu, obs, n):",[(int(i),round(m[i]),int(o[i]),round(nb[i],2)) for i in top])
    big=m>np.quantile(m,.999); print("   share of sum(mu^2) in top 0.1%% bins: %.2f; obs there mean %.1f vs mu mean %.1f"%((m[big]**2).sum()/(m**2).sum(),o[big].mean(),m[big].mean()))
