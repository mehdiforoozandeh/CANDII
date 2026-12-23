"""Build the model of the run config on CPU and record what the deck states about it: arch.json.

A second route to every architecture claim of the deck: the numbers are read from the built
module (parameter shapes, forward-hook output shapes on a random batch) and from the constants of
the code, never typed. Run from the repository root with the candii environment:

    PYTHONPATH=$PWD/src:$PWD python cruxvault/presentations/t434-minicandi-architecture/arch_probe.py
"""
import collections, json, math, pathlib, re, sys, tempfile
import torch

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "tools"))
from minicandi import contract as C                      # noqa: E402
from minicandi import components as K                     # noqa: E402
from minicandi import covariates as V                     # noqa: E402
from minicandi import dataset as DS                       # noqa: E402
from minicandi import train as T                          # noqa: E402
from minicandi.registry import build_model                # noqa: E402
from minicandi.rungs import unet as U                     # noqa: E402

CFG = REPO / "tools/minicandi/configs/t434/base_mm_nd_trainonly.json"
cfg = json.loads(CFG.read_text())
tmp = pathlib.Path(tempfile.mkdtemp()) / "tracks.tsv"     # the head needs a track table; one toy row
tmp.write_text("measurement_id\textsize\tremoval_reads\nm1\t200\t20000000\n")
cfg_run = dict(cfg, mm_track_table=str(tmp))
torch.manual_seed(0)
m = build_model(cfg_run)

groups = collections.OrderedDict()
for n, p in m.named_parameters():
    groups[n.split(".")[0]] = groups.get(n.split(".")[0], 0) + p.numel()
BLOCKS = collections.OrderedDict([
    ("Per-track input path", ("track_in", "track_emb_in", "avg_in", "mask", "stem")),
    ("Input covariate embedding and FiLM", ("in_inj",)),
    ("Count tower (encoder)", ("count_tower",)),
    ("DNA stem and tower (encoder)", ("dna", "dna_tower")),
    ("Bottleneck: fusion and transformer", ("fuse", "attn")),
    ("Decoder: upsampling and convolutions", ("up", "dec1", "dec2")),
    ("Skip steering by output covariates", ("steer",)),
    ("Output covariate embedding and FiLM", ("out_inj",)),
    ("Per-track head", ("to_head", "track_emb_out", "head_skip", "head_mlp", "nb")),
])
blocks = [{"name": k, "params": sum(groups[g] for g in gs), "modules": list(gs)} for k, gs in BLOCKS.items()]
assert sum(b["params"] for b in blocks) == m.param_count() == sum(groups.values())

B, L, A, KM = 2, int(cfg["context_bins"]), C.A, C.K_META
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
C.validate_batch(batch)
shapes = collections.OrderedDict()
def hook(name):
    def f(mod, i, o):
        if torch.is_tensor(o):
            shapes[name] = ["B"] + list(o.shape[1:])
        elif isinstance(o, tuple) and torch.is_tensor(o[0]):
            shapes[name] = ["B"] + list(o[0].shape[1:])
    return f
for n, mod in m.named_modules():
    if n:
        mod.register_forward_hook(hook(n))
m.eval()
with torch.no_grad():
    out = m(batch)
    wiring = C.wiring_check(m, batch)
assert wiring["pass"], wiring
keep = ["transform", "track_in", "in_inj", "mask", "avg_in", "stem"] \
    + [f"count_tower.{k}.{i}" for i in range(m.n_levels) for k in ("blocks", "down")] \
    + ["dna.conv1", "dna.pool", "dna.conv2"] \
    + [f"dna_tower.{k}.{i}" for i in range(m.n_levels) for k in ("blocks", "down")] \
    + ["fuse", "attn"] + [f"{k}.{i}" for i in reversed(range(m.n_levels)) for k in ("up", "dec1", "dec2")] \
    + ["to_head", "head_skip", "out_inj", "head_mlp", "nb.lin"]
layer = m.attn.layers[0]
steps = math.ceil(cfg["windows_seen"] / cfg["batch_size"])
arch = {
    "config": str(CFG.relative_to(REPO)), "model_class": f"{type(m).__mro__[1].__module__}.Model + mm_head",
    "params_total": m.param_count(), "width": m.width, "chans": list(m.chans), "n_levels": m.n_levels,
    "blocks": blocks, "groups": groups,
    "shapes": {k: shapes[k] for k in keep}, "out_shapes": {k: ["B"] + list(v.shape[1:]) for k, v in out.items()},
    "in_shapes": {k: ["B"] + list(v.shape[1:]) for k, v in batch.items() if torch.is_tensor(v)},
    "wiring_check_pass": wiring["pass"],
    "const": {
        "tracks": C.A, "assays": len(C.ASSAYS), "res_bp": C.RES, "context_bins": L, "context_bp": L * C.RES,
        "k_meta": C.K_META, "n_numeric": len([c_ for c_ in C.META_COLUMNS if c_ in V.NUMERIC]),
        "n_categorical": len(V.CATEGORICAL), "meta_columns": list(C.META_COLUMNS),
        "d_track": U.D_TRACK, "d_head": U.D_HEAD, "d_cov": U.D_COV, "n_heads": U.N_HEADS,
        "n_attn_layers": U.N_ATTN_LAYERS, "attn_ff": layer.linear1.out_features, "attn_d": m.chans[-1],
        "attn_norm_first": bool(layer.norm_first), "stride": 2 ** m.n_levels,
        "conv_kernel": m.count_tower.blocks[0].conv.kernel_size[0],
        "gn_groups": [b.norm.num_groups for b in m.count_tower.blocks],
        "down_kernel": m.count_tower.down[0].conv.kernel_size[0],
        "dna_kernel": m.dna.conv1.kernel_size[0], "dna_channels": m.dna.conv1.out_channels,
        "dna_pool": m.dna.pool.kernel_size[0] if isinstance(m.dna.pool.kernel_size, tuple) else m.dna.pool.kernel_size,
        "cat_table_rows": V.CAT_TABLE, "d_cat": m.in_inj.embed.tables[0].embedding_dim,
        "cov_feat": m.in_inj.embed.mlp[0].in_features, "cov_hidden": m.in_inj.embed.mlp[0].out_features,
        "film_hidden": m.in_inj.g.hidden, "stem_in": m.stem.in_channels,
        "head_skip_in": m.head_skip.in_features, "nb_n0": round(math.exp(m.nb.log_n0), 6),
        "pearson_clip": K.PEARSON_CLIP, "ref_log2_depth": K.REF_LOG2_DEPTH,
        "mu_clamp": [C.MU_MIN, C.MU_MAX], "n_clamp": [C.N_MIN, C.N_MAX],
        "mask_prob_range": list(DS.DEFAULTS["mask_prob_range"]), "same_view_prob": DS.DEFAULTS["same_view_prob"],
        "bin_mask_frac": DS.DEFAULTS["bin_mask_frac"], "train_halves": cfg.get("train_halves"),
        "lr": cfg["lr"], "batch_size": cfg["batch_size"], "windows_seen": cfg["windows_seen"], "steps": steps,
        "weight_decay": T.WEIGHT_DECAY, "grad_clip": T.CLIP,
        "warmup_steps": min(int(T.WARMUP_FRAC * steps), T.WARMUP_MAX), "lr_floor": T.LR_FLOOR,
        "pearson_batches": T.PEARSON_BATCHES, "count_transform": cfg["count_transform"],
        "mm_ref_extsize": cfg["mm_ref_extsize"], "mm_dist": cfg["mm_dist"], "mm_size_rule": cfg["mm_size_rule"],
        "covariate_injection": cfg["covariate_injection"], "mask_mode": cfg["mask_mode"], "dna": cfg["dna"],
        "skip_source": cfg["skip_source"], "average_input": cfg["average_input"],
        "control_input": cfg["control_input"], "predict_control": cfg["predict_control"],
        "nodedup_base_view": cfg["nodedup_base_view"],
    },
}
sys.path.insert(0, str(REPO))
from tools.t406 import xcell_regress as XR                # noqa: E402
from tools.t434 import fusion as FU, recipe as RC         # noqa: E402
import inspect                                            # noqa: E402
from minicandi import predict as PR                       # noqa: E402
from minicandi import mm_head as MH                       # noqa: E402
arch["tracks"] = list(C.TRACKS)
arch["pipeline"] = {
    "g_bp": MH.G_BP, "stride_bins": int(re.search(r'--stride-bins", type=int, default=(\d+)', (REPO / "tools/t434/core.py").read_text()).group(1)),
    "ridge": {"common_depth": XR.COMMON_DEPTH, "win": XR.WIN, "n_nearest": XR.N_NEAREST, "n_fit": XR.N_FIT,
              "n_sample": XR.N_SAMPLE, "alpha": XR.ALPHA, "sim_chrom": XR.SIM_CHROM, "full_groups": list(XR.MODELS["full"])},
    "fusion_weight_in_code": FU.WEIGHT, "acc_d": RC.ACC_D, "avg_ext": RC.AVG_EXT,
    "corrected_tags": RC.CORRECTED_TAGS, "blind_recorded_cap_tags": RC.PIPELINE_2019[RC.PIPELINE_2019_DEFAULT]["cap_tags"],
    "blind_acc_window_bp": RC.PIPELINE_2019[RC.PIPELINE_2019_DEFAULT]["acc_window_bp"],
    # The run-type tag cap. It does NOT live in processing_for: that function already uses min()
    # for the 2019 pipeline constant on blind rows, so searching it for min() was never a sound
    # test. The cap is its own step, apply_tag_cap, called from cmd_materialize under the recipe's
    # `tag_cap` key, so that it applies to blind rows as well as validation ones and can be
    # switched off by the recipe file. These four facts are read where the step really is, and
    # the last of them exercises the function instead of reading it.
    "tag_cap_step_in_code": callable(getattr(RC, "apply_tag_cap", None)),
    "tag_cap_applied_in_materialize": "apply_tag_cap(" in inspect.getsource(RC.cmd_materialize),
    "tag_cap_keyed_by_recipe": 'recipe.get("tag_cap"' in inspect.getsource(RC.cmd_materialize),
    "tag_cap_tags": {"chip_single": RC.cap_tags_for(RC.CHIP_CLASSES[0], "single"),
                     "chip_paired": RC.cap_tags_for(RC.CHIP_CLASSES[0], "paired"),
                     "dnase": RC.cap_tags_for("accessibility_dnase", "single"),
                     "atac": RC.cap_tags_for("accessibility_atac", "single")},
    "mark_groups": RC.T6.TARGET_GROUP,
}
(HERE / "arch.json").write_text(json.dumps(arch, indent=1) + "\n")
print(json.dumps({k: arch[k] for k in ("params_total", "width", "chans", "blocks", "shapes", "out_shapes", "const")}, indent=None)[:6000])
