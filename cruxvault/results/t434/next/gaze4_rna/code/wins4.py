"""gaze4: choose the prediction windows = tiles of L bins that hold gene loci (annotation only, no signal statistic).

    python wins4.py [max_gene_len_bp]
A tile is kept if it overlaps TSS +-5 kb of a protein-coding gene, or the whole locus (TSS-5 kb .. TES+5 kb) of a
protein-coding gene no longer than max_gene_len_bp (default 80 kb). Chromosomes: chr8, chr21 (discovery), chr12, chr17 (confirmation).
Writes cache/wins.json {"L": 1024, "wins": {chrom: [start bins]}, "n_genes_full": {...}}.
"""
import json, sys
import numpy as np
import g4

L = 1024
mx = int(sys.argv[1]) if len(sys.argv) > 1 else 80_000
out = {"L": L, "wins": {}, "stats": {}}
for c in ("chr8", "chr21", "chr12", "chr17"):
    g = g4.genes(c); g = g[g.gtype == "protein_coding"]; nb = g4.mat("valid", c).shape[0]
    keep = np.zeros(nb // L, bool)
    full = 0
    for tss, tes, ln in zip(g.tss.values, g.tes.values, g.len.values):
        lo, hi = tss - 5000, tss + 5000
        if ln <= mx:
            lo, hi = min(tss, tes) - 5000, max(tss, tes) + 5000; full += 1
        a, b = max(lo // 25 // L, 0), min(hi // 25 // L, nb // L - 1)
        keep[a:b + 1] = True
    if c == "chr21":
        keep[: 400_000 // L + 1] = False
    out["wins"][c] = [int(k * L) for k in np.flatnonzero(keep)]
    out["stats"][c] = {"n_pc_genes": int(len(g)), "n_full_locus": full, "n_tiles": int(keep.sum()), "frac_chrom": float(keep.mean())}
(g4.CACHE4 / "wins.json").write_text(json.dumps(out))
print(json.dumps(out["stats"], indent=1), sum(s["n_tiles"] for s in out["stats"].values()))
