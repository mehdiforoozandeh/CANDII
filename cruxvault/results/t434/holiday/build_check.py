"""One forward and one backward step of every holiday config on a tiny synthetic batch (laptop, CPU)."""
import json, sys, tempfile
from pathlib import Path
import numpy as np, torch
from minicandi import contract as C, synth
from minicandi import registry as R
from minicandi.dataset import OnionDataset
from minicandi.losses import total_loss, check_config
root = Path(sys.argv[1]); L = 64
td = synth.make_synthetic_tables(Path(tempfile.mkdtemp()))
table = td / "mm_tracks.tsv"; table.write_text("measurement_id\textsize\tremoval_reads\n")
ok = True
for v in ("base", "peakw", "lxs", "coarse_ms", "avgpool", "labfilm"):
    for role in ("trainonly", "trainval"):
        cfg = json.loads((root / f"{v}_{role}.json").read_text())
        full_keys = sorted(k for k in cfg if not k.startswith("_"))
        cfg.update(context_bins=L, mm_track_table=str(table)); cfg.pop("average_h5", None)
        for k in ("nodedup_base_view", "train_on_validation", "final_model", "heldout_loss"):
            cfg.pop(k, None)                      # data-side keys; the synthetic tables have no such rows
        try:
            check_config(cfg)
            ds = OnionDataset(td, "train", cfg, 0)
            batch = ds.batch(4, np.random.default_rng(0))
            if "avg" not in batch:
                batch["avg"] = torch.rand(batch["x_counts"].shape, generator=torch.Generator().manual_seed(1))
            torch.manual_seed(0)
            m = R.build_model(cfg).train()
            opt = torch.optim.AdamW(m.parameters(), lr=1e-3)
            losses = []
            for _ in range(2):
                out = m(batch); r = total_loss(out, batch, cfg); loss = r[0]
                opt.zero_grad(); loss.backward()
                g = [p.grad for p in m.parameters() if p.grad is not None]
                assert torch.isfinite(loss) and all(torch.isfinite(x).all() for x in g)
                opt.step(); losses.append(float(loss))
            m.eval()
            with torch.no_grad():
                o = m(batch); assert torch.isfinite(o["mu"]).all() and torch.isfinite(o["n"]).all()
            print(f"OK   {v}_{role}: params {sum(p.numel() for p in m.parameters()):,} loss {losses[0]:.4f} -> {losses[1]:.4f} grads {len(g)}")
        except Exception as e:
            ok = False; print(f"FAIL {v}_{role}: {type(e).__name__}: {e}")
sys.exit(0 if ok else 1)
