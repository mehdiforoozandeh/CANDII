import h5py,sys,numpy as np
C=[f"chr{i}" for i in range(1,23)]+["chrX"]
rows=[]
for p in sys.argv[1:]:
    with h5py.File(p,'r') as f:
        m=[f[c][:].astype(np.float64).mean() for c in C]
    lo=np.mean(m[0:10]); hi=np.mean(m[10:22])
    print(p.split('/')[-2][:40].ljust(42), p.split('/')[-1].ljust(9), " ".join(f"{x:5.2f}" for x in m), f"| ratio chr1-10/chr11-22 {lo/hi:.2f}")
print("cols:", " ".join(C))
