"""gaze3: does the pilot model correct the lab-specific GC bias when the cell's own assays are hidden?

Conditions: full inputs | no same-cell inputs | no same-cell inputs and DNA replaced by N.
Per target and 1 kb GC class (< 0.40 | 0.40-0.52 | > 0.52): n, truth counts, predicted counts,
sum of squared residual in arcsinh(count / mean). Output out/thin_<tag>.json.
(Adapted from dna_abl.py; original docstring follows.)


    python dna_abl.py --chroms chr8,chr21 --tag disc [--every 7]

For each validation target and every 7th of the model's dumped windows: three forward passes,
(a) intact, (b) DNA replaced by N, (c) DNA taken from another window of the batch (a real
sequence from the wrong locus). Scores in arcsinh(count / track mean) against the truth, on valid
bins, in total and per region (CpG island | promoter without island | island shore | other).
Output out/dna_abl_<tag>.json. CPU job; run from the t434_iter code folder.
"""
import argparse, json, sys, tempfile, time
from pathlib import Path
import numpy as np
import torch

from minicandi import contract as C
from minicandi import iterative as IT
from minicandi.predict import Predictor
from minicandi.dataset import tables_sha256
from tools.t434.iter_pilot import load
import g3, lens

D = "/project/compbio-lab/mfa76/t434_iter"
ap = argparse.ArgumentParser()
ap.add_argument("--chroms", default="chr8,chr21"); ap.add_argument("--tag", default="disc")
ap.add_argument("--every", type=int, default=7); ap.add_argument("--seeds", default="seed0,seed1")
a = ap.parse_args()
torch.set_num_threads(g3.NCPU)
tables = f"{D}/pt_full/tables/eic"
ev = json.loads(Path(f"{D}/pt_full/eval/eic/evalset.json").read_text()); ev["tables_sha256"] = tables_sha256(tables)
tmp = Path(tempfile.mkdtemp()); (tmp / "e.json").write_text(json.dumps(ev))
typical = IT.typical_cout(tables); spec = IT.parse_spec("k=1")
IDX = g3.index(); MEANS = g3.meta()["means"]; ROW = {r["measurement_id"]: i for i, r in enumerate(IDX)}
REG, VALID = {}, {}
for c in a.chroms.split(","):
    L_ = lens.lenses(c); cgi = L_["cpg_island"][0]; tss = np.abs(np.asarray(g3.ann("tss_dist", c)))
    REG[c] = np.digitize(L_["gc_1kb"][0], [3, 6]); VALID[c] = np.load(g3.CACHE / c / "valid.npy")
out = {"rows": []}; t0 = time.time()
for seed in a.seeds.split(","):
    run = f"{D}/runs/c1_base/{seed}"
    model, cfg = load(run, f"{D}/root_tr=/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root", "cpu")
    p = Predictor(run, tables, tmp / "e.json", split="val", out=tmp / ("o" + seed), model=model, config=cfg, device="cpu", log=lambda *m: None)
    L = p.L; wins = json.loads((g3.PRED / "seed0" / "windows.json").read_text())["wins"]
    for ji, job in enumerate(p.jobs):
        row = p.ds.rows[job["target"]]; t = C.TRACK_INDEX[row["assay"]]; i = ROW[row["measurement_id"]]; m = np.float32(MEANS[i])
        S = {k: np.zeros((3, 4)) for k in ("full", "noinputs", "noinputs_dnaN")}   # GC class x (n, sum r^2, truth counts, predicted counts)
        for c in a.chroms.split(","):
            if c not in wins:                       # e.g. chr1, the pilot's training chromosome: fresh seeded windows
                from minicandi.predict import tiles
                st = [w for w, _, _ in tiles(p.ds.n_bins[c], L, L)]
                wins[c] = sorted(int(w) for w in np.random.default_rng(7).choice(st, 700, replace=False))
            todo = wins[c][:: a.every]
            for b0 in range(0, len(todo), 16):
                part = todo[b0:b0 + 16]
                y = np.stack([p.ds.read(job["target"], c, w, L) for w in part]).astype(np.float32)
                pos = (np.array(part)[:, None] + np.arange(L)[None]); ok = VALID[c][pos]; reg = REG[c][pos]
                for name in S:
                    with p._hidden_target(job):
                        batch = C.collate([p.ds.window(c, w, job["inputs"] if name == "full" else [], [job["target"]]) for w in part])
                    if name == "noinputs_dnaN":
                        batch["x_dna"] = torch.full_like(batch["x_dna"], 4)
                    with torch.no_grad():
                        mu = IT.FillIterator(model, spec, typical)(batch)["mu"][:, :, t].float().numpy()
                    r2 = (np.arcsinh(y / m) - np.arcsinh(mu / m)) ** 2
                    for k in range(3):
                        s_ = ok & (reg == k)
                        S[name][k] += [s_.sum(), r2[s_].sum(), y[s_].sum(), mu[s_].sum()]
        out["rows"].append({"seed": seed, "track": job["track"], "row": i, "n_inputs": len(job["inputs"]), "assay": row["assay"], "cell": row["cell"],
                            **{k: v.tolist() for k, v in S.items()}})
        print(seed, job["track"], ji + 1, {k: round(float(v[:, 1].sum() / v[:, 0].sum()), 4) for k, v in S.items()}, int(time.time() - t0), flush=True)
        g3.dump(f"thin_{a.tag}.json", out)
print("DONE")
