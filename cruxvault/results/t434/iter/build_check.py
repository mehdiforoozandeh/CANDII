"""Laptop checks of the iterative variants on a tiny synthetic batch (CPU). Run from the repo root:
PYTHONPATH=src:tools:. python cruxvault/results/t434/iter/build_check.py"""
import copy, json, sys, tempfile
from pathlib import Path
import numpy as np, torch
from minicandi import contract as C, synth, iterative as IT
from minicandi import registry as R
from minicandi.dataset import OnionDataset
from minicandi.losses import total_loss, check_config
from minicandi.train import check_config_keys
root = Path("tools/minicandi/configs/t434"); L = 64
td = synth.make_synthetic_tables(Path(tempfile.mkdtemp()))
table = td / "mm_tracks.tsv"; table.write_text("measurement_id\textsize\tremoval_reads\n")
def small(cfg):
    cfg = dict(cfg); cfg.update(context_bins=L, mm_track_table=str(table)); cfg.pop("average_h5", None)
    for k in ("nodedup_base_view", "train_on_validation", "final_model", "heldout_loss"): cfg.pop(k, None)
    return cfg
base = small(json.loads((root / "holiday/base_trainonly.json").read_text()))
ds = OnionDataset(td, "train", base, 0)
batch = ds.batch(4, np.random.default_rng(0))
batch["avg"] = torch.rand(batch["x_counts"].shape, generator=torch.Generator().manual_seed(1))
torch.manual_seed(0); m0 = R.build_model(base).eval()
init_sd = {k: v.clone() for k, v in m0.state_dict().items()}
with torch.no_grad():        # the head starts at zero: move every weight so that inputs matter
    for prm in m0.parameters(): prm.add_(0.05 * torch.randn(prm.shape, generator=torch.Generator().manual_seed(7)))
with torch.no_grad(): o0 = m0(batch)
ok = True
def check(name, cond, note=""):
    global ok; ok &= bool(cond); print(("OK   " if cond else "FAIL ") + name + (" " + note if note else ""))
# ---- family A: the fill iterator on the unchanged model
typ = IT.typical_cout(td)
check("typical C' has finite rows", int(torch.isfinite(typ).all(-1).sum()) > 0, f"{int(torch.isfinite(typ).all(-1).sum())} of {C.A} tracks")
for text, passes in (("k=1", 1), ("k=2", 2), ("k=4", 4), ("k=3,fill=sample", 3), ("k=4,order=conf", 4),
                     ("k=3,order=conf,frac=0.5", 3), ("k=2,self=1", 2), ("k=3,self=1,order=conf,fill=sample", 3)):
    w = IT.FillIterator(m0, IT.parse_spec(text), typ).eval()
    with torch.no_grad(): o = w(batch)
    fin = all(torch.isfinite(o[k]).all() for k in ("mu", "n"))
    if text == "k=1":
        check("fill " + text + ": bit-exact plain forward", all(torch.equal(o[k], o0[k]) for k in ("mu", "n", "core")))
    else:
        d = float((o["mu"] - o0["mu"]).abs().max())
        check("fill " + text, fin and w.passes == passes and d > 0, f"passes {w.passes} max |mu - plain| {d:.3g}")
w = IT.FillIterator(m0, IT.parse_spec("k=3,ctl_plain=1"), typ).eval()
b2 = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in batch.items()}
b2["y_avail"][:, C.CONTROL_INDEX] = True; b2["y_kind"][:, C.CONTROL_INDEX] = C.KIND_IMPUTE
with torch.no_grad():
    w(batch); n1 = w.passes; oc = w(b2); n2 = w.passes; op = m0(b2)
check("ctl_plain: the control call is one plain pass", n1 == 3 and n2 == 4 and torch.equal(oc["mu"], op["mu"]))
wd = C.wiring_check(IT.FillIterator(m0, IT.parse_spec("k=3"), typ).eval(), batch)
check("fill k=3: wiring check (no hidden value read)", wd["pass"], str(wd["max_rel_change"]))
# ---- family B: self-conditioning configs
for name in sorted(p.name for p in (root / "iter").glob("*.json")):
    full = json.loads((root / "iter" / name).read_text())
    try:
        check_config_keys(full)
        cfg = small(full); check_config(cfg)
        torch.manual_seed(0); m = R.build_model(cfg)
        if "selfcond" not in str(full.get("model_file", "")):      # a plain same-size control
            m.train(); out = m(batch); loss = total_loss(out, batch, cfg)[0]; loss.backward()
            check(f"{name}: plain model builds, one finite training step", bool(torch.isfinite(loss)), f"{sum(p.numel() for p in m.parameters())} parameters at the test size")
            continue
        sized = dict(base, param_budget=cfg["param_budget"])      # the plain model of the same size
        torch.manual_seed(0); init_sd = {k: v.clone() for k, v in R.build_model(sized).state_dict().items()}
        sd0 = {k: v for k, v in m.state_dict().items() if not k.startswith("sc_")}
        same_init = all(torch.equal(v, init_sd[k]) for k, v in sd0.items()) and set(sd0) == set(init_sd)
        check(f"{name}: base modules start as the base model under the same seed", same_init)
        m.train(); opt = torch.optim.AdamW(m.parameters(), lr=1e-3); losses = []; draws = []
        for _ in range(6):
            s0 = int(m.sc_step); out = m(batch); loss = total_loss(out, batch, cfg)[0]
            opt.zero_grad(); loss.backward()
            g = [p.grad for p in m.parameters() if p.grad is not None]
            assert torch.isfinite(loss) and all(torch.isfinite(x).all() for x in g)
            opt.step(); losses.append(float(loss))
        check(f"{name}: 6 train steps finite", True, f"loss {losses[0]:.4f} -> {losses[-1]:.4f}; sc_in |w| {float(m.sc_in.weight.abs().sum()):.3g}; steps {int(m.sc_step)}")
        check(f"{name}: sc_in receives gradient", float(m.sc_in.weight.abs().sum()) > 0)
        m.eval()
        with torch.no_grad(): o1 = m(batch)
        plain = copy.deepcopy(sized); torch.manual_seed(0); mp = R.build_model(plain).eval()
        mp.load_state_dict({k: v for k, v in m.state_dict().items() if not k.startswith("sc_")})
        with torch.no_grad(): op = mp(batch)
        check(f"{name}: K=1 equals the plain mm_head forward with the same weights (bit-exact)", all(torch.equal(o1[k], op[k]) for k in ("mu", "n", "core", "n_core")))
        outs = {}
        for K in (2, 4, 8):
            m.sc_eval_iters = K
            with torch.no_grad(): outs[K] = m(batch)
            check(f"{name}: K={K} finite", all(torch.isfinite(outs[K][k]).all() for k in ("mu", "n")), f"max |mu - K=1| {float((outs[K]['mu'] - o1['mu']).abs().max()):.3g}")
        # resume: state_dict round trip continues the recycle draws
        m.train(); m2 = R.build_model(cfg); m2.load_state_dict(m.state_dict()); m2.train()
        check(f"{name}: recycle draws continue after a state_dict round trip", [m._draw() for _ in range(8)] == [m2._draw() for _ in range(8)])
    except Exception as e:
        import traceback; traceback.print_exc(); check(f"{name}", False, f"{type(e).__name__}: {e}")
sys.exit(0 if ok else 1)
