import json, sys, tempfile, time
from pathlib import Path
import numpy as np, torch
from minicandi import synth
from minicandi import registry as R
from minicandi.dataset import OnionDataset
from minicandi.losses import total_loss, check_config
td = synth.make_synthetic_tables(Path(tempfile.mkdtemp()))
table = td / "mm_tracks.tsv"; table.write_text("measurement_id\textsize\tremoval_reads\n")
base = json.loads(Path(sys.argv[1]).read_text())
for name, over in (("baseline L=1024, 4 levels", {}), ("L=4096, 5 levels", {"n_levels": 5}), ("L=4096, 4 levels", {})):
    cfg = dict(base); cfg.update(over); cfg.update(mm_track_table=str(table)); cfg.pop("average_h5", None)
    for k in ("nodedup_base_view", "train_on_validation", "final_model", "heldout_loss"): cfg.pop(k, None)
    Lreal = 1024 if name.startswith("baseline") else 4096
    try:
        check_config(cfg); torch.manual_seed(0)
        cfg_small = dict(cfg, context_bins=64); ds = OnionDataset(td, "train", cfg_small, 0); batch = ds.batch(2, np.random.default_rng(0))
        m = R.build_model(dict(cfg, context_bins=Lreal)).train(); n = sum(p.numel() for p in m.parameters())
        # tile the 64-bin synthetic batch along the length axis to the real window length
        rep = Lreal // 64
        def grow(v):
            if torch.is_tensor(v) and v.dim() >= 2 and v.shape[1] % 64 == 0 and v.shape[1] != 64 and v.shape[1] // 64 in (25, 100): return v.repeat(1, rep, *([1] * (v.dim() - 2)))
            if torch.is_tensor(v) and v.dim() >= 2 and v.shape[1] == 64: return v.repeat(1, rep, *([1] * (v.dim() - 2)))
            return v
        big = {k: grow(v) for k, v in batch.items()}
        if name.startswith("baseline"): print({k: tuple(v.shape) for k, v in batch.items() if torch.is_tensor(v)})
        if "avg" not in big: big["avg"] = torch.rand(big["x_counts"].shape)
        t = time.time(); out = m(big); loss = total_loss(out, big, cfg)[0]; loss.backward(); dt = time.time() - t
        ok = bool(torch.isfinite(loss)) and all(torch.isfinite(p.grad).all() for p in m.parameters() if p.grad is not None)
        print(f"OK={ok} {name}: params {n:,} loss {float(loss):.4f} forward+backward {dt:.1f} s for 2 windows; mu shape {tuple(out['mu'].shape)}")
    except Exception as e:
        print(f"FAIL {name}: {type(e).__name__}: {str(e)[:300]}")
