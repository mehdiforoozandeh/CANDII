"""Height-shift diagnosis: distances between trained checkpoints over the tensors they share.
usage: wdist.py <out tsv>. Reads ckpt.pt files only."""
import itertools, sys
import torch
O = "/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly"
L = "/scratch/mforooz/t434/leads"
CK = {"base_s0": f"{O}/seed0", "base_s1": f"{O}/seed1", "base_s2": f"{O}/seed2",
      "embed": f"{L}/xcell-embed/runs/base_mm_nd_cellemb/seed0",
      "dna": f"{L}/dna-encoder/runs/base_mm_nd_dnaenc/seed0",
      "coarsefx": f"{L}/coarse-loss/runs/base_mm_nd_trainonly_coarse_fixed/seed0",
      "coarse": f"{L}/coarse-loss/runs/base_mm_nd_trainonly_coarse/seed0",
      "xs_ms": f"{L}/xcell-stats/runs/base_mm_nd_xstats_meanstd/seed0",
      "xs_mi": f"{L}/xcell-stats/runs/base_mm_nd_xstats_medianiqr/seed0",
      "masking": f"{L}/masking/runs/base_mm_nd_leave_one/seed0",
      "hpo_s0": f"{L}/hpo/runs/r0_1/seed0", "hpo_s1": f"{L}/hpo/runs/r0_2/seed1"}
sd = {}
for k, p in CK.items():
    try:
        ck = torch.load(p + "/ckpt.pt", map_location="cpu", weights_only=False)
        sd[k] = {n: t.double() for n, t in ck["state_dict"].items() if torch.is_tensor(t) and t.is_floating_point()}
        print(k, len(sd[k]), sum(t.numel() for t in sd[k].values()), flush=True)
    except Exception as e:
        print("SKIP", k, repr(e)[:200], flush=True)
rows = ["a\tb\tshared_tensors\tshared_params\trel_dist\tcosine"]
for a, b in itertools.combinations(sd, 2):
    keys = [n for n in sd[a] if n in sd[b] and sd[a][n].shape == sd[b][n].shape]
    d2 = sum(float(((sd[a][n] - sd[b][n]) ** 2).sum()) for n in keys)
    na = sum(float((sd[a][n] ** 2).sum()) for n in keys)
    nb = sum(float((sd[b][n] ** 2).sum()) for n in keys)
    dot = sum(float((sd[a][n] * sd[b][n]).sum()) for n in keys)
    rows.append(f"{a}\t{b}\t{len(keys)}\t{sum(sd[a][n].numel() for n in keys)}\t{(d2 ** 0.5) / ((na * nb) ** 0.25):.5f}\t{dot / (na * nb) ** 0.5:.5f}")
open(sys.argv[1], "w").write("\n".join(rows) + "\n")
# per-tensor view of the last layers: baseline seed 0 against each same-start run
rows = ["tensor\tshape\tnorm_base_s0\t" + "\t".join(f"rel_{k}" for k in sd if k != "base_s0")]
for n, t in sd.get("base_s0", {}).items():
    r = [n, "x".join(map(str, t.shape)), f"{float(t.norm()):.4f}"]
    for k in sd:
        if k == "base_s0":
            continue
        u = sd[k].get(n)
        r.append("" if u is None or u.shape != t.shape else f"{float((u - t).norm() / (t.norm() + 1e-12)):.4f}")
    rows.append("\t".join(r))
open(sys.argv[1].replace(".tsv", "_by_tensor.tsv"), "w").write("\n".join(rows) + "\n")
print("WDIST DONE", flush=True)
