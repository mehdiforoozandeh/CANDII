import h5py,numpy as np,csv,sys
cov={r["track"]:r for r in csv.DictReader(open("/scratch/mforooz/eicx_blind/entry/cov_blind.tsv"),delimiter="\t")}
for t in ["C05M17","C05M18","C05M20","C05M29"]:
    pass
    new=h5py.File(f"/scratch/mforooz/eicx_blind/reprompt40m/counts/{t}.h5","r")["mu"]["chr21"][:].astype(float)
    old=h5py.File(f"/scratch/mforooz/eicx_blind/tv_blindavg/counts/{t}.h5","r")["mu"]["chr21"][:].astype(float)
    obs=h5py.File(cov[t]["observed_counts"],"r")["chr21"][:].astype(float)
    n=min(len(new),len(old),len(obs)); new,old,obs=new[:n],old[:n],obs[:n]
    f=40e6/float(cov[t]["depth_reads"])
    print(t,"f=%.3f sum new/old %.3f | new/(obs*f) %.2f old/obs %.2f | r(new,obs) %.3f r(old,obs) %.3f | q999 new/(f*old) %.2f max new %.0f"%(f,new.sum()/old.sum(),new.sum()/(obs.sum()*f),old.sum()/obs.sum(),np.corrcoef(new,obs)[0,1],np.corrcoef(old,obs)[0,1],np.quantile(new,.999)/(f*np.quantile(old,.999)),new.max()))
