"""Time one training step (forward, backward, optimizer) of the base model and of the staged-encoder
model on the same random batch of 8 windows of 25.6 kb, with the job's CPU threads.
usage: time_step.py <kit> <out json>
The batch is random numbers, so this measures the network only (no data loading)."""
import json, os, pathlib, sys, tempfile, time
import torch

KIT, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, KIT + "/tools")
from minicandi import contract as C
from minicandi.registry import build_model

cfg = json.loads(pathlib.Path(KIT, "tools/minicandi/configs/t434/base_mm_nd_trainonly.json").read_text())
tmp = pathlib.Path(tempfile.mkdtemp()) / "tracks.tsv"
tmp.write_text("measurement_id\textsize\tremoval_reads\nm1\t200\t20000000\n")
cfg = dict(cfg, mm_track_table=str(tmp))
B, L, A, KM = 8, 1024, C.A, C.K_META
g = torch.Generator().manual_seed(0)
xa = torch.rand(B, A, generator=g) < 0.4
bm = (torch.rand(B, L, A, generator=g) < 0.25) & xa[:, None, :]
xc = torch.randint(0, 20, (B, L, A), generator=g, dtype=torch.int32)
xc = torch.where(bm | ~xa[:, None, :], torch.zeros_like(xc), xc)
c = torch.zeros(B, A, KM); c[..., 0] = 24.5; c[..., 2] = 76; c[..., 3] = 1; c[..., 4] = 30
batch = dict(x_counts=xc, x_avail=xa, x_bin_mask=bm,
             x_dna=torch.randint(0, 4, (B, L * C.RES), generator=g, dtype=torch.uint8),
             c_in=c * xa[..., None], c_out=c,
             y_counts=torch.randint(0, 20, (B, L, A), generator=g, dtype=torch.int32),
             y_avail=torch.ones(B, A, dtype=torch.bool),
             y_kind=torch.where(xa, torch.tensor(3), torch.tensor(1)).to(torch.uint8),
             avg=torch.rand(B, L, A, generator=g), meta=[{"measurements_out": ["m1"] * A}] * B)
torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "8")))
out = {"threads": torch.get_num_threads(), "host": os.uname().nodename}
for name, extra in (("base", {}), ("staged", {"dna_encoder": "staged"})):
    torch.manual_seed(0)
    m = build_model({**cfg, **extra}).train()
    opt = torch.optim.AdamW(m.parameters(), 1e-3)
    ts = []
    for _ in range(12):
        t = time.time()
        loss = m(batch)["mu"].log().pow(2).mean()
        opt.zero_grad(); loss.backward(); opt.step()
        ts.append(time.time() - t)
    out[name] = {"params": m.param_count(), "dna_params": sum(p.numel() for p in m.dna.parameters()),
                 "median_step_s": sorted(ts)[len(ts) // 2]}
out["ratio"] = out["staged"]["median_step_s"] / out["base"]["median_step_s"]
pathlib.Path(OUT).write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
