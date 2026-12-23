"""Laptop check of every gz2 config (CPU, synthetic tables; no cluster data).

    python cruxvault/results/t434/gz2/build_check.py tools/minicandi/configs/t434/gz2 [variant ...]

Per config: (1) it loads and passes losses.check_config; (2) the model builds at the config's real
context length and runs two forward and backward steps with finite loss and gradients on a
synthetic batch tiled to that length; (3) tools/minicandi/train.py trains 2 steps at the real
context length and batch size on synthetic tables (--max-windows), then a second call resumes from
ckpt.pt + train_state.pt for 2 more steps and writes DONE. Data-side keys of the real tables
(nodedup_base_view, train_on_validation, final_model, average_h5) are dropped: the synthetic
tables have no such rows; without average_h5 the dataset builds the Average from the other cells.
"""
import json, subprocess, sys, tempfile, time
from pathlib import Path
import numpy as np, torch
from minicandi import synth
from minicandi import registry as R
from minicandi.dataset import OnionDataset
from minicandi.losses import total_loss, check_config

root = Path(sys.argv[1]); only = sys.argv[2:]
REPO = Path(__file__).resolve().parents[4]
names = sorted({p.name.rsplit("_", 1)[0] for p in root.glob("*_trainonly.json")})
tmp = Path(tempfile.mkdtemp())
small = synth.make_synthetic_tables(tmp / "small")
big = synth.make_synthetic_tables(tmp / "big", chrom_bins={"chr1": 32768, "chr2": 16384})
ok = True
for v in names:
    if only and v not in only:
        continue
    for role in ("trainonly", "trainval"):
        cfg = json.loads((root / f"{v}_{role}.json").read_text())
        L, B = int(cfg["context_bins"]), int(cfg["batch_size"])
        for k in ("nodedup_base_view", "train_on_validation", "final_model", "average_h5"):
            cfg.pop(k, None)
        try:
            check_config(cfg)
            table = tmp / "mm_tracks.tsv"; table.write_text("measurement_id\textsize\tremoval_reads\n")
            cfg["mm_track_table"] = str(table)
            c1 = dict(cfg); c1.pop("heldout_loss", None)
            ds = OnionDataset(small, "train", dict(c1, context_bins=64), 0)
            batch = ds.batch(2, np.random.default_rng(0))
            rep = L // 64
            def grow(x):
                if torch.is_tensor(x) and x.dim() >= 2 and x.shape[1] % 64 == 0 and x.shape[1] // 64 in (1, 25, 100):
                    return x.repeat(1, rep, *([1] * (x.dim() - 2)))
                return x
            batch = {k: grow(x) for k, x in batch.items()}
            if "avg" not in batch:
                batch["avg"] = torch.rand(batch["x_counts"].shape, generator=torch.Generator().manual_seed(1))
            torch.manual_seed(0)
            m = R.build_model(c1).train()
            opt = torch.optim.AdamW(m.parameters(), lr=1e-3); losses = []
            for _ in range(2):
                out = m(batch); loss = total_loss(out, batch, c1)[0]
                opt.zero_grad(); loss.backward()
                g = [p.grad for p in m.parameters() if p.grad is not None]
                assert torch.isfinite(loss) and all(torch.isfinite(x).all() for x in g)
                opt.step(); losses.append(float(loss))
            npar = sum(p.numel() for p in m.parameters())
            # (3) the training script itself, with a resume
            c2 = dict(cfg, windows_seen=4 * B, heldout_loss={"batches": 1, "every": 1})
            c2.pop("heldout_loss")      # the synthetic tables have no eval set for held-out batches
            cp = tmp / f"{v}_{role}.json"; cp.write_text(json.dumps(c2))
            run = tmp / f"run_{v}_{role}"
            cmd = [sys.executable, str(REPO / "tools/minicandi/train.py"), "--config", str(cp), "--tables", str(big),
                   "--seed", "0", "--out", str(run), "--device", "cpu", "--log-every", "1"]
            t0 = time.time()
            a = subprocess.run(cmd + ["--max-windows", str(2 * B)], capture_output=True, text=True)
            assert a.returncode == 0, a.stderr[-600:]
            assert (run / "ckpt.pt").exists() and (run / "train_state.pt").exists()
            b = subprocess.run(cmd, capture_output=True, text=True)
            assert b.returncode == 0, b.stderr[-600:]
            r = json.loads((run / "run.json").read_text())
            assert (run / "DONE").exists() and not (run / "CAPPED").exists()
            assert r["windows_seen"] == 4 * B and r["steps"] == 4, (r["windows_seen"], r["steps"])
            print(f"OK   {v}_{role}: L {L} batch {B} params {npar:,} loss {losses[0]:.4f} -> {losses[1]:.4f}; "
                  f"train.py 2 steps + resume 2 steps DONE, n_resumes {r.get('n_resumes')}, {time.time() - t0:.0f} s", flush=True)
        except Exception as e:
            ok = False; print(f"FAIL {v}_{role}: {type(e).__name__}: {str(e)[-900:]}", flush=True)
sys.exit(0 if ok else 1)
