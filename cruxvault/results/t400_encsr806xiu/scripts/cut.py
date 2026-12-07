import h5py,sys,numpy as np
f=h5py.File(sys.argv[1],'r'); g=h5py.File(sys.argv[2],'r')
for c in ["chr9","chr10","chr11"]:
    a=f[c][:].astype(np.int64); b=g[c][:].astype(np.int64)
    nz=np.nonzero(a)[0]; n=len(a)
    # cumulative coverage profile in 1 Mb windows: br1/br2 ratio
    w=40000; k=n//w
    ra=a[:k*w].reshape(k,w).sum(1); rb=b[:k*w].reshape(k,w).sum(1)
    last=np.nonzero(ra>0.2*rb.mean()*1.3)[0]
    print(c, "bins",n,"nonzero bins",len(nz), "last 1Mb window with normal br1 depth:", (last.max()+1 if len(last) else None),"of",k, "->", f"{(last.max()+1)*w*25/1e6:.1f} Mb" if len(last) else "")
    print("   br1/br2 per-1Mb ratio around end:", np.round(ra/np.maximum(rb,1),2)[max(0,(last.max() if len(last) else 0)-3):(last.max() if len(last) else 0)+4])
