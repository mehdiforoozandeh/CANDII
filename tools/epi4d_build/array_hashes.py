"""sha256 of every array of converted npz files (dtype, shape and bytes), for the cross-cluster identity gate CP1b.
usage: array_hashes.py OUT.tsv A.npz [B.npz ...]"""
import hashlib
import os
import sys

import numpy as np

with open(sys.argv[1], "w") as f:
    f.write("track\tkey\tdtype\tshape\tsha256\n")
    for p in sys.argv[2:]:
        z = np.load(p)
        for k in sorted(z.files):
            a = np.ascontiguousarray(z[k])
            f.write(f"{os.path.basename(p)[:-4]}\t{k}\t{a.dtype}\t{'x'.join(map(str, a.shape))}\t"
                    f"{hashlib.sha256(a.tobytes()).hexdigest()}\n")
