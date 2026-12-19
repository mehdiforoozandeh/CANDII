"""miniCANDI shared components: every rung and every per-rung ablation is built from these.

  CovariateInjector(mode)  concat | film | tokens | adaln_zero   (config `covariate_injection`)
  DnaTower(mode)           own | off | shuffled | precomputed      (config `dna`)
  MaskHandler(mode)        token | drop             (config `mask_mode`)
  CountTransform(name)     offset | log1p | asinh | anscombe | pearson | local_ratio | quantile |
                           raw | soft_clip          (config `count_transform`), each with
                           `forward` (depth removed on the input side) and `add_back`
  NBHead(head)             nb | nb_shared_size: features -> {"n", "mu"} through the transform's
                           depth add-back           (config `head`)
  component_kwargs(cfg)    the constructor keyword arguments of the component arm keys
                           (pinned interface E, chunk A3); a config without them gives today's
                           components, parameter for parameter
  res_bp (chunk RM)        the token size in bp (config `res_bp`, one of RES_BPS, default 25):
                           the DnaTower pools `res_bp` bases per token and the local windows of
                           `local_ratio` keep their 1 kb and 10 kb lengths in tokens of `res_bp`.
                           At 25 nothing changes: `component_kwargs` adds no key, and every
                           component is built and computes exactly as before
  ConvBlock, Downsample, Upsample, sinusoidal_positions   building blocks for rungs 2 to 6
  NotApplicable            raised by a rung constructor for an arm that does not apply to it

Layout convention: per-track features are channel-last, `[B, L, A, d]`, matching the batch's
`[B, L, A]`. Conv blocks take `[N, C, L]` as `nn.Conv1d` does.

Reused by import: `ladder.model.G` (the CAC testbed's g: zero-initialised last layer, bias = the
identity theta) generates the FiLM gamma and beta, so FiLM starts as the identity, as in t118 and
t146; `t146.model.onehot` turns DNA codes into one-hot; the clamps come from `ladder.model`.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
for _p in (_TOOLS / "t118", _TOOLS):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from ladder.model import G  # noqa: E402
from minicandi.contract import (A, LOG2_DEPTH_COL, MU_MAX, MU_MIN, N_MAX, N_MIN,  # noqa: E402
                                RES)
from minicandi.covariates import CovariateEmbedding  # noqa: E402
from t146.model import onehot  # noqa: E402

INJECTION_MODES = ("concat", "film", "tokens", "adaln_zero")
DNA_MODES = ("own", "off", "shuffled", "precomputed")
#: `dna_encoder` values (t434 lead dna-encoder; absent or null = today's DnaTower, bit for bit)
DNA_ENCODERS = ("staged",)
#: staged encoder: channels at 1 bp and at 5 bp, and the max-pool factor after each stage
STAGED_CHANNELS = (32, 48)
STAGED_POOLS = (5, 5)
MASK_MODES = ("token", "drop")
TRANSFORMS = ("offset", "log1p", "asinh", "anscombe", "pearson", "local_ratio", "quantile", "raw",
              "soft_clip")
#: window-level transforms with no per-sample inverse; their `add_back` is the offset form
INPUT_ONLY = ("local_ratio", "quantile")
#: every transform whose `add_back` is the offset form: the window-level ones and the per-bin,
#: input-only `soft_clip`
OFFSET_ADD_BACK = ("offset",) + INPUT_ONLY + ("soft_clip",)
HEADS = ("nb", "nb_shared_size")
COVARIATE_EMBEDDINGS = ("full", "numeric_only", "numeric_per_value")
#: reference depth D0 = 2**REF_LOG2_DEPTH reads; size factor s = 2**(log2_depth - REF_LOG2_DEPTH)
REF_LOG2_DEPTH = 24.0
EPS = 1.0
ASINH_COFACTOR = 1.0
PEARSON_CLIP = 30.0
LOCAL_WINDOWS = (40, 400)        # 1 kb and 10 kb in 25 bp bins
LOCAL_WINDOWS_BP = (1000, 10000)
#: token sizes of the resolution arms (Amendment 3, ruling 29); 25 is the default
RES_BPS = (1, 5, 25, 50, 125)
#: Borzoi target squashing: x**(3/4), then values above the clip continue as clip + sqrt(excess)
SOFT_CLIP_POWER = 0.75
SOFT_CLIP_AT = 384.0


class NotApplicable(ValueError):
    """An ablation arm that a rung cannot express (e.g. `tokens` injection in rung 2)."""


def _check(mode: str, allowed: tuple, what: str) -> str:
    if mode not in allowed:
        raise ValueError(f"{what} {mode!r} not in {allowed}")
    return mode


def local_windows(res_bp: int = RES) -> tuple:
    """The 1 kb and 10 kb running-mean windows of `local_ratio` in tokens of `res_bp` bp (at least
    1 token); (40, 400) at 25 bp."""
    if int(res_bp) == RES:
        return LOCAL_WINDOWS
    return tuple(max(1, w // int(res_bp)) for w in LOCAL_WINDOWS_BP)


def res_bp_of(cfg: dict) -> int:
    """`cfg["res_bp"]` (default 25), checked against RES_BPS."""
    r = cfg.get("res_bp", RES)
    if isinstance(r, bool) or r not in RES_BPS:
        raise ValueError(f"res_bp {r!r} not in {RES_BPS}")
    return int(r)


#: sub-bins per 25 bp token of the decoupled arms (`res_in_sub`, `res_out_sub`)
RES_SUBS = (1, 5)


def res_subs_of(cfg: dict) -> tuple[int, int]:
    """(`res_in_sub`, `res_out_sub`) of a config, each 1 (default) or 5. A sub key above 1 needs
    `res_bp` = 25: the decoupled arms keep 25 bp tokens and change only the input or the output."""
    out = []
    # literal keys, so that train.code_keys finds them (item A7 fix: a loop variable hid them and
    # train.py refused `res_in_sub` and `res_out_sub` as unknown config keys)
    for key, v in (("res_in_sub", cfg.get("res_in_sub", 1)),
                   ("res_out_sub", cfg.get("res_out_sub", 1))):
        if isinstance(v, bool) or v not in RES_SUBS:
            raise ValueError(f"{key} {v!r} not in {RES_SUBS}")
        out.append(int(v))
    if max(out) > 1 and res_bp_of(cfg) != RES:
        raise ValueError(f"res_in_sub / res_out_sub > 1 need res_bp = {RES}, got "
                         f"{cfg.get('res_bp')!r}")
    return out[0], out[1]


def sub_to_fine(x: torch.Tensor) -> torch.Tensor:
    """[B, L, A, s] (s sub-bins per token) -> [B, L*s, A], sub-bins in genome order."""
    B, L, A_, s = x.shape
    return x.permute(0, 1, 3, 2).reshape(B, L * s, A_)


def fine_to_sub(x: torch.Tensor, s: int) -> torch.Tensor:
    """[B, L*s, A] -> [B, L, A, s]; the inverse of `sub_to_fine`."""
    B, Ls, A_ = x.shape
    return x.reshape(B, Ls // s, s, A_).permute(0, 1, 3, 2)


def sub_output(out: dict, s: int) -> dict:
    """A head output at s sub-bins per token, `{"n", "mu"}` [B, L*s, A], as the rung's output: the
    25 bp `n`, `mu` [B, L, A] are the pooled NB of the s sub-bins (`losses.pool_nb`), and `n_sub`,
    `mu_sub` [B, L, A, s] carry the sub-bins (the loss of `res_out_sub` is at the sub-bins)."""
    from minicandi.losses import pool_nb
    mu, n = pool_nb(out["mu"], out["n"], s, dim=1)
    return {**out, "n": n, "mu": mu, "n_sub": fine_to_sub(out["n"], s),
            "mu_sub": fine_to_sub(out["mu"], s)}


def component_kwargs(cfg: dict) -> dict:
    """The component arm keys of a config, as constructor keyword arguments (chunk A3).

    {"injector":  {"embedding", "null_vector"}   -> CovariateInjector(..., **)
     "covariate_dropout": p                       -> covariates.model_covariates(..., dropout=p)
     "dna":       {} or {"d_emb"}                 -> DnaTower(cfg["dna"], d_out, **)
     "transform": {"offset_eps"}                  -> CountTransform(name, **)
     "head":      {"head"}                        -> NBHead(d, transform, **)}

    Keys and defaults: `covariate_embedding` full, `covariate_dropout` 0, `offset_eps` 1.0, `head`
    nb; `dna = precomputed` needs `dna_embedding_dim` (the width of the `dna_embedding_h5` vectors).
    Every default value gives the component exactly as it was before these keys existed.
    """
    emb = _check(cfg.get("covariate_embedding", "full"), COVARIATE_EMBEDDINGS,
                 "covariate_embedding")
    p = float(cfg.get("covariate_dropout", 0.0) or 0.0)
    if not 0.0 <= p < 1.0:
        raise ValueError(f"covariate_dropout {p} not in [0, 1)")
    eps = float(cfg.get("offset_eps", EPS))
    if not eps > 0.0:
        raise ValueError(f"offset_eps {eps} must be > 0")
    dna = {}
    res = res_bp_of(cfg)
    if cfg.get("dna") == "precomputed":
        d_emb = cfg.get("dna_embedding_dim")
        if not isinstance(d_emb, int) or isinstance(d_emb, bool) or d_emb < 1:
            raise ValueError("dna = precomputed needs a positive int `dna_embedding_dim`, "
                             f"got {d_emb!r}")
        dna = {"d_emb": d_emb}
        if res != RES:
            raise ValueError(f"dna = precomputed holds one vector per 25 bp bin; res_bp {res} "
                             f"does not apply")
    # res_bp (chunk RM): only off the default, so a default config gives the same kwargs
    res_kw = {} if res == RES else {"res_bp": res}
    enc = cfg.get("dna_encoder")              # absent or null: the same kwargs as before the key
    if enc is not None:
        _check(enc, DNA_ENCODERS, "dna_encoder")
        if cfg.get("dna") not in ("own", "shuffled"):
            raise NotApplicable(f"dna_encoder = {enc} reads bases: it needs dna = own or "
                                f"shuffled, got {cfg.get('dna')!r}")
        dna = {**dna, "encoder": enc}
    return {"injector": {"embedding": emb, "null_vector": p > 0.0},
            "covariate_dropout": p,
            "dna": {**dna, **res_kw},
            "transform": {"offset_eps": eps, **res_kw},
            "head": {"head": _check(cfg.get("head", "nb"), HEADS, "head")}}


# ---------------------------------------------------------------------------------------------
# covariates
# ---------------------------------------------------------------------------------------------


class CovariateInjector(nn.Module):
    """Condition features `h [..., d_model]` on raw covariates `c [..., K]`.

    concat  h' = Linear(cat(h, emb(c)))                       (adds 1 linear layer)
    film    gamma, beta = G(emb(c)); h' = gamma * h + beta     (identity at initialisation)
    tokens  `forward` returns h unchanged; `tokens(c)` gives one token per track,
            emb(c) + a learned track embedding, for the rung to append to its sequence
    adaln_zero  shift, scale, gate = G0(emb(c)), every one 0 at initialisation;
            h' = h + gate * ((1 + scale) * LayerNorm(h) + shift)   (identity at initialisation,
            the DiT adaLN-Zero form; LayerNorm without affine parameters)

    `embedding` (`full` | `numeric_only` | `numeric_per_value`) and `null_vector` (built for covariate dropout) are
    passed to `CovariateEmbedding`; see `component_kwargs`.

    `c` must broadcast against h's leading dims after embedding (e.g. c [B, 1, A, K] against
    h [B, L, A, d]). The embedding is computed once per call on the un-broadcast c.
    """

    def __init__(self, mode: str, d_model: int, k_in: int, d_cov: int = 32,
                 n_tracks: int = A, *, embedding: str = "full", null_vector: bool = False):
        super().__init__()
        self.mode = _check(mode, INJECTION_MODES, "covariate_injection")
        self.d_model = d_model
        self.embed = CovariateEmbedding(
            k_in, d_cov,
            numeric_only=_check(embedding, COVARIATE_EMBEDDINGS, "covariate_embedding")
            == "numeric_only",
            null_vector=null_vector, per_value=embedding == "numeric_per_value")
        if mode == "concat":
            self.proj = nn.Linear(d_model + d_cov, d_model)
        elif mode == "film":
            init = torch.cat([torch.ones(d_model), torch.zeros(d_model)])
            self.g = G(d_cov, 2 * d_model, init)
        elif mode == "adaln_zero":
            self.g = G(d_cov, 3 * d_model, torch.zeros(3 * d_model))
        else:
            self.tok = nn.Linear(d_cov, d_model)
            self.track_emb = nn.Parameter(torch.zeros(n_tracks, d_model))
            nn.init.normal_(self.track_emb, std=0.02)

    def forward(self, h: torch.Tensor, c: torch.Tensor) -> torch.Tensor:
        if self.mode == "tokens":
            return h
        e = self.embed(c)
        if self.mode == "concat":
            e = e.expand(*h.shape[:-1], e.shape[-1])
            return self.proj(torch.cat([h, e], dim=-1))
        theta = self.g(e)
        if self.mode == "adaln_zero":
            d = self.d_model
            shift, scale, gate = theta[..., :d], theta[..., d:2 * d], theta[..., 2 * d:]
            hn = F.layer_norm(h, (d,))
            return h + gate * ((1.0 + scale) * hn + shift)
        gamma, beta = theta[..., :self.d_model], theta[..., self.d_model:]
        return gamma * h + beta

    def tokens(self, c: torch.Tensor) -> torch.Tensor:
        """c [B, A, K] -> [B, A, d_model]."""
        if self.mode != "tokens":
            raise NotApplicable(f"tokens() called in {self.mode!r} mode")
        return self.tok(self.embed(c)) + self.track_emb


# ---------------------------------------------------------------------------------------------
# DNA
# ---------------------------------------------------------------------------------------------


class _RmsNorm(nn.Module):
    """[N, C, L] -> the same, x / sqrt(mean over C of x^2 + eps) * scale + offset (per channel).
    No batch statistics."""

    def __init__(self, c: int, eps: float = 1e-5):
        super().__init__()
        self.scale = nn.Parameter(torch.ones(1, c, 1))
        self.offset = nn.Parameter(torch.zeros(1, c, 1))
        self.eps = eps

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return x * torch.rsqrt(x.pow(2).mean(dim=1, keepdim=True) + self.eps) * self.scale \
            + self.offset


class _NormActConv(nn.Module):
    """[N, C_in, L] -> [N, C_out, L]: RMS norm -> GELU -> Conv1d (same padding). The conv block
    of the AlphaGenome 2 sequence encoder, without the condition FiLM."""

    def __init__(self, c_in: int, c_out: int, kernel: int = 5):
        super().__init__()
        self.norm = _RmsNorm(c_in)
        self.conv = nn.Conv1d(c_in, c_out, kernel, padding=kernel // 2)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.conv(F.gelu(self.norm(x)))


class DnaTower(nn.Module):
    """x_dna uint8 [B, L*res_bp] -> float [B, L, d_out] (res_bp = 25 unless the config sets it).

    own       one-hot -> Conv1d(4, c, k) -> GELU -> AvgPool(25) -> Conv1d(c, d_out, 1)
              (the t146 `DNAEncoder` pattern, widened)
    off       zeros, no parameters (the `dna_off` arm)
    shuffled  the same tower, fed the window's 25 bp blocks in a random order: composition per
              bin is kept, alignment to the counts is broken. Deterministic in eval mode
              (generator seeded with `shuffle_seed`), fresh per call in training.
    precomputed  frozen per-bin sequence-model vectors float [B, L, d_emb] (the dataset's
              `x_dna_emb`) -> LayerNorm(d_emb) -> Linear(d_emb, d_out); no convolution on bases,
              so each output bin reads only its own vector. `d_emb` is required.

    `encoder = "staged"` (config key `dna_encoder`; modes own and shuffled; default None = the
    tower above) replaces "conv -> GELU -> AvgPool(25) -> 1x1 conv" by a miniature of the
    AlphaGenome 2 sequence encoder, which reaches 25 bp at its end by max pooling:
        1 bp   Conv1d(4, c0, 15);  x = x + block(x)
        5 bp   MaxPool(5);  x = block(c0 -> c1)(x) + zero-pad(x);  x = x + block(x)
        25 bp  MaxPool(5);  block(c1 -> d_out, kernel 1)
    with block = RMS norm -> GELU -> Conv1d(kernel 5) and (c0, c1) = STAGED_CHANNELS. The modules
    are built without moving the global RNG past the base tower's own draws, so every module built
    after the DnaTower starts from the same weights as in the base model with the same seed.
    """

    def __init__(self, mode: str, d_out: int, channels: int = 32, kernel: int = 15,
                 shuffle_seed: int = 0, d_emb: int | None = None, res_bp: int = RES,
                 encoder: str | None = None):
        super().__init__()
        self.encoder = None if encoder is None else _check(encoder, DNA_ENCODERS, "dna_encoder")
        self.mode = _check(mode, DNA_MODES, "dna")
        self.d_out = d_out
        self.shuffle_seed = shuffle_seed
        self.res_bp = int(res_bp)
        if mode == "precomputed":
            if d_emb is None or int(d_emb) < 1:
                raise ValueError(f"DnaTower('precomputed') needs d_emb >= 1, got {d_emb!r}")
            self.d_emb = int(d_emb)
            self.norm = nn.LayerNorm(self.d_emb)
            self.proj = nn.Linear(self.d_emb, d_out)
        elif mode != "off" and self.encoder == "staged":
            if self.res_bp != STAGED_POOLS[0] * STAGED_POOLS[1]:
                raise ValueError(f"dna_encoder = staged pools by {STAGED_POOLS}: res_bp must be "
                                 f"{STAGED_POOLS[0] * STAGED_POOLS[1]}, got {self.res_bp}")
            # the base tower's two layers, drawn and dropped: the global RNG then stands where it
            # stands in the base model, and the staged layers below are drawn off to the side
            nn.Conv1d(4, channels, kernel)
            nn.Conv1d(channels, d_out, 1)
            rng = torch.get_rng_state()
            c0, c1 = STAGED_CHANNELS
            self.stem = nn.Conv1d(4, c0, kernel, padding=kernel // 2)
            self.stem_block = _NormActConv(c0, c0)
            self.grow = _NormActConv(c0, c1)
            self.block = _NormActConv(c1, c1)
            self.proj = _NormActConv(c1, d_out, 1)
            torch.set_rng_state(rng)
        elif mode != "off":
            self.conv1 = nn.Conv1d(4, channels, kernel, padding=kernel // 2)
            self.pool = nn.AvgPool1d(self.res_bp, self.res_bp)
            self.conv2 = nn.Conv1d(channels, d_out, 1)

    def forward(self, x_dna: torch.Tensor) -> torch.Tensor:
        if self.mode == "precomputed":
            if not x_dna.is_floating_point() or x_dna.dim() != 3 \
                    or x_dna.shape[-1] != self.d_emb:
                raise ValueError(f"DnaTower('precomputed') reads float [B, L, {self.d_emb}] "
                                 f"(batch['x_dna_emb']), got {x_dna.dtype} "
                                 f"{tuple(x_dna.shape)}")
            return self.proj(self.norm(x_dna.float()))
        B, n_bp = x_dna.shape
        R = self.res_bp
        L = n_bp // R
        if self.mode == "off":
            return torch.zeros(B, L, self.d_out, device=x_dna.device)
        codes = x_dna
        if self.mode == "shuffled":
            gen = None if self.training else torch.Generator().manual_seed(self.shuffle_seed)
            perm = torch.randperm(L, generator=gen).to(x_dna.device)
            codes = x_dna.reshape(B, L, R)[:, perm].reshape(B, n_bp)
        if self.encoder == "staged":
            h = self.stem(onehot(codes))                                  # [B, c0, n_bp]
            h = h + self.stem_block(h)
            h = F.max_pool1d(h, STAGED_POOLS[0])                          # [B, c0, n_bp / 5]
            h = self.grow(h) + F.pad(h, (0, 0, 0, STAGED_CHANNELS[1] - STAGED_CHANNELS[0]))
            h = h + self.block(h)
            h = self.proj(F.max_pool1d(h, STAGED_POOLS[1]))               # [B, d_out, L]
            return h.transpose(1, 2)
        h = self.conv2(self.pool(F.gelu(self.conv1(onehot(codes)))))
        return h.transpose(1, 2)


# ---------------------------------------------------------------------------------------------
# masking
# ---------------------------------------------------------------------------------------------


class MaskHandler(nn.Module):
    """Hide masked bins and missing tracks from per-track features.

    forward(h [B, L, A, d], x_avail [B, A], x_bin_mask [B, L, A]) -> (h', visible [B, L, A])

    token  hidden bins get a learned `hidden_token`, missing tracks a learned `missing_token`
    drop   hidden and missing positions become exact zeros; `visible` tells the rung which
           positions to pool over or to give attention to

    Replacement is by `torch.where`, so no value at a hidden position reaches h' (guardrail
    part 1 holds by construction for everything downstream that reads only h').
    """

    def __init__(self, mode: str, d_model: int):
        super().__init__()
        self.mode = _check(mode, MASK_MODES, "mask_mode")
        if mode == "token":
            self.hidden_token = nn.Parameter(torch.zeros(d_model))
            self.missing_token = nn.Parameter(torch.zeros(d_model))
            nn.init.normal_(self.hidden_token, std=0.02)
            nn.init.normal_(self.missing_token, std=0.02)

    @staticmethod
    def visible(x_avail: torch.Tensor, x_bin_mask: torch.Tensor) -> torch.Tensor:
        return x_avail[:, None, :] & ~x_bin_mask

    def forward(self, h: torch.Tensor, x_avail: torch.Tensor, x_bin_mask: torch.Tensor):
        vis = self.visible(x_avail, x_bin_mask)
        if self.mode == "drop":
            return torch.where(vis[..., None], h, torch.zeros_like(h)), vis
        missing = ~x_avail[:, None, :].expand_as(vis)
        tok = torch.where(missing[..., None], self.missing_token.to(h.dtype),
                          self.hidden_token.to(h.dtype))
        return torch.where(vis[..., None], h, tok), vis


# ---------------------------------------------------------------------------------------------
# count transforms
# ---------------------------------------------------------------------------------------------


def _pos(z: torch.Tensor) -> torch.Tensor:
    """Smooth positive floor for inverses that can reach <= 0: ~z for z > 0.5, never < MU_MIN."""
    return F.softplus(z, beta=10.0) + MU_MIN


def _avg_rank_normal(x: torch.Tensor, visible: torch.Tensor) -> torch.Tensor:
    """Per-window quantile normalisation along dim 1 of [B, L, A] over VISIBLE bins only:
    average ranks of ties among the visible values, then the standard-normal quantile of
    (rank - 0.5) / n_visible. Hidden and missing bins get 0 and never affect a visible score."""
    xt = x.transpose(1, 2).float()                             # [B, A, L]
    vt = visible.transpose(1, 2)
    big = torch.finfo(torch.float32).max
    srt, _ = torch.sort(torch.where(vt, xt, torch.full_like(xt, big)), dim=-1)
    q = torch.where(vt, xt, torch.zeros_like(xt)).contiguous()
    lo = torch.searchsorted(srt.contiguous(), q, right=False).float()
    hi = torch.searchsorted(srt.contiguous(), q, right=True).float()
    n = vt.sum(-1, keepdim=True).float().clamp_min(1.0)
    u = ((lo + hi) / 2.0) / n
    u = torch.minimum(torch.maximum(u, 0.5 / n), 1 - 0.5 / n)
    z = math.sqrt(2.0) * torch.erfinv(2.0 * u - 1.0)
    z = torch.where(vt, z, torch.zeros_like(z))
    return z.transpose(1, 2)


class CountTransform(nn.Module):
    """Input-side depth removal and output-side depth add-back (architecture ablations doc).

    forward(y int [B, L, A], log2_depth [B, A], visible bool [B, L, A] | None) -> x [B, L, A]
    add_back(eta float [B, L, A], log2_depth [B, A]) -> mu float [B, L, A] > 0

    s = 2**(log2_depth - 24) is the size factor against a 2**24-read reference.
      offset       x = log2((y + 1)/s)                    mu = s * 2**eta
      log1p        x = log(1 + y/s)                       mu = s * pos(e**eta - 1)
      asinh        x = asinh(y/(b s)), b = 1              mu = b s * pos(sinh eta)
      anscombe     x = 2 sqrt(y/s + 3/8)                  mu = s * pos((eta/2)**2 - 3/8)
      pearson      z = (y - s l_a)/sqrt(s l_a + (s l_a)**2/r_a), clipped at +-30
                                                          mu = pos(s l_a + eta sqrt(...))
      local_ratio  x = log2((y + 1)/(lambda_local + 1)), lambda_local = max of the window mean and
                   the 1 kb and 10 kb running means of the same track, all over VISIBLE bins
                   only (input only)
      quantile     per-window average-rank normal scores among VISIBLE bins (input only)
    `visible` (MaskHandler.visible) keeps hidden and missing bins out of every window statistic,
    so the two window-level transforms stay J-invariant; None means every bin is visible.
      raw          x = y                                  mu = pos(eta) (depth via covariates)
      soft_clip    z = (y/s)**(3/4); x = z, or 384 + sqrt(z - 384) above 384 (the Borzoi
                   target squashing; per bin, input only)
    The input-only transforms have no per-sample inverse, so their add_back is the offset form.
    `offset_eps` (config key, default 1.0) is the pseudocount of `offset` only. `res_bp` (default
    25) sets the token size of the `local_ratio` windows (`local_windows`).
    pos() is a smooth positive floor (softplus, beta 10, plus 1e-4). l_a and r_a (pearson) are
    per-track buffers, default 1 and 10; set them from training data with `set_pearson_stats`.
    """

    def __init__(self, name: str, n_tracks: int = A, offset_eps: float = EPS,
                 res_bp: int = RES):
        super().__init__()
        self.local_windows = local_windows(res_bp)
        self.name = _check(name, TRANSFORMS, "count_transform")
        if not float(offset_eps) > 0.0:
            raise ValueError(f"offset_eps {offset_eps} must be > 0")
        self.offset_eps = float(offset_eps)
        self.register_buffer("lam", torch.ones(n_tracks))
        self.register_buffer("r", torch.full((n_tracks,), 10.0))

    def set_pearson_stats(self, lam: torch.Tensor, r: torch.Tensor) -> None:
        self.lam.copy_(torch.as_tensor(lam, dtype=self.lam.dtype))
        self.r.copy_(torch.as_tensor(r, dtype=self.r.dtype))

    @staticmethod
    def size_factor(log2_depth: torch.Tensor) -> torch.Tensor:
        return torch.exp2(log2_depth.float() - REF_LOG2_DEPTH)[:, None, :]   # [B, 1, A]

    def forward(self, y: torch.Tensor, log2_depth: torch.Tensor,
                visible: torch.Tensor | None = None) -> torch.Tensor:
        y = y.float()
        if visible is None:
            visible = torch.ones_like(y, dtype=torch.bool)
        s = self.size_factor(log2_depth)
        n = self.name
        if n == "offset":
            return torch.log2((y + self.offset_eps) / s)
        if n == "soft_clip":
            z = torch.pow(y / s, SOFT_CLIP_POWER)
            excess = (z - SOFT_CLIP_AT).clamp_min(0.0)
            return torch.where(z > SOFT_CLIP_AT, SOFT_CLIP_AT + torch.sqrt(excess), z)
        if n == "log1p":
            return torch.log1p(y / s)
        if n == "asinh":
            return torch.asinh(y / (ASINH_COFACTOR * s))
        if n == "anscombe":
            return 2.0 * torch.sqrt(y / s + 0.375)
        if n == "pearson":
            m = s * self.lam
            z = (y - m) / torch.sqrt(m + m * m / self.r)
            return z.clamp(-PEARSON_CLIP, PEARSON_CLIP)
        if n == "local_ratio":
            vt = visible.transpose(1, 2).float()                       # [B, A, L]
            yt = y.transpose(1, 2) * vt
            Lb = yt.shape[-1]
            lam = (yt.sum(-1, keepdim=True) / vt.sum(-1, keepdim=True).clamp_min(1.0))
            lam = lam.expand_as(yt)
            for w in self.local_windows:
                if w < Lb:
                    num = F.avg_pool1d(yt, w, stride=1, padding=w // 2,
                                       count_include_pad=True)[..., :Lb]
                    den = F.avg_pool1d(vt, w, stride=1, padding=w // 2,
                                       count_include_pad=True)[..., :Lb]
                    run = torch.where(den > 0, num / den.clamp_min(1e-12), torch.zeros_like(num))
                    lam = torch.maximum(lam, run)
            x = torch.log2((y.transpose(1, 2) * vt + EPS) / (lam + EPS))
            return x.transpose(1, 2)
        if n == "quantile":
            return _avg_rank_normal(y, visible)
        return y                                                      # raw

    def add_back(self, eta: torch.Tensor, log2_depth: torch.Tensor,
                 anchor: torch.Tensor | None = None) -> torch.Tensor:
        s = self.size_factor(log2_depth)
        n = self.name
        if anchor is not None:                    # t399 `avg_anchor`: log link on the Average
            mu = s * anchor * torch.exp(eta.clamp(max=60.0))
        elif n in OFFSET_ADD_BACK:
            mu = s * torch.exp2(eta.clamp(max=60.0))
        elif n == "log1p":
            mu = s * _pos(torch.expm1(eta.clamp(max=60.0)))
        elif n == "asinh":
            mu = ASINH_COFACTOR * s * _pos(torch.sinh(eta.clamp(-60.0, 60.0)))
        elif n == "anscombe":
            mu = s * _pos((eta / 2.0) ** 2 - 0.375)
        elif n == "pearson":
            m = s * self.lam
            mu = _pos(m + eta * torch.sqrt(m + m * m / self.r))
        else:                                                         # raw
            mu = _pos(eta)
        return mu.clamp(MU_MIN, MU_MAX)


class NBHead(nn.Module):
    """features [B, L, A, d] + C' -> {"n": [B, L, A], "mu": [B, L, A]}, both > 0.

    A shared Linear(d, 2) plus a per-track bias [A, 2]; the Linear is zero-initialised, so at
    initialisation eta = the track bias (0) and log n = log n0 for every bin. mu comes from the
    transform's depth add-back with log2_depth = c_out[..., 0] (the target's own C'), so an
    imputed target is decoded at its own depth.

    head = nb_shared_size: the Linear gives eta only (Linear(d, 1)), and log n = log n0 + the
    track bias's size entry: one learned NB size per track, the same at every bin and window.
    """

    def __init__(self, d_in: int, transform: "CountTransform | str" = "offset", n0: float = 2.0,
                 n_tracks: int = A, head: str = "nb"):
        super().__init__()
        self.transform = transform if isinstance(transform, CountTransform) \
            else CountTransform(transform, n_tracks)
        self.head = _check(head, HEADS, "head")
        self.lin = nn.Linear(d_in, 2 if self.head == "nb" else 1)
        nn.init.zeros_(self.lin.weight)
        nn.init.zeros_(self.lin.bias)
        self.track_bias = nn.Parameter(torch.zeros(n_tracks, 2))
        self.log_n0 = math.log(n0)

    def forward(self, h: torch.Tensor, c_out: torch.Tensor,
                anchor: torch.Tensor | None = None) -> dict:
        if self.head == "nb_shared_size":
            eta = self.lin(h)[..., 0] + self.track_bias[:, 0]
            log_n = (self.log_n0 + self.track_bias[:, 1]).expand_as(eta)
        else:
            out = self.lin(h) + self.track_bias                       # [B, L, A, 2]
            eta, log_n = out[..., 0], self.log_n0 + out[..., 1]
        n = log_n.clamp(math.log(N_MIN), math.log(N_MAX)).exp()
        mu = self.transform.add_back(eta, c_out[..., LOG2_DEPTH_COL], anchor)
        return {"n": n.float(), "mu": mu.float()}


#: t399 `avg_anchor`: the Average file holds counts x 1e6 / depth_reads; the NB size factor is
#: s = depth_reads / 2**24, so a rate per 1e6 reads is AVG_TO_REF x a rate per 2**24 reads
AVG_TO_REF = 2.0 ** REF_LOG2_DEPTH / 1e6
#: t399 `avg_anchor`: every anchored bin gets this fraction of the track's flat rate l_a on top of
#: the Average, so a bin where the Average is 0 can still rise through exp(eta)
ANCHOR_FLOOR = 0.1


def average_anchor(avg: torch.Tensor, lam: torch.Tensor, drop_p: float = 0.0,
                   training: bool = False) -> tuple[torch.Tensor, torch.Tensor]:
    """t399 `avg_anchor`: the Average as the NB mean's baseline.

    avg [B, L, A] (rate per 1e6 reads, `batch["avg"]`), lam [A] (the pearson l_a, mean count per
    bin at 2**24 reads) -> (rate [B, L, A] per 1e6 reads, the value the network reads as its
    Average input; anchor [B, L, A] per 2**24 reads, the NB head's baseline:
    mu = s * anchor * exp(eta)).

    A (window, track) whose Average is 0 over the whole window (no other training cell holds the
    track) falls back to the flat rate l_a, and so does each (window, track) dropped with
    probability `drop_p` in training (`avg_dropout`); the network then reads the flat rate as its
    Average, so the input always states the baseline it decodes around. anchor = rate x
    AVG_TO_REF + ANCHOR_FLOOR x l_a."""
    avg = avg.float().clamp_min(0)
    keep = avg.sum(1, keepdim=True) > 0                                    # [B, 1, A]
    if training and drop_p > 0:
        keep = keep & (torch.rand(keep.shape, device=avg.device) >= drop_p)
    flat = (lam.float() / AVG_TO_REF).expand_as(avg)
    rate = torch.where(keep, avg, flat)
    return rate, rate * AVG_TO_REF + ANCHOR_FLOOR * lam.float()


# ---------------------------------------------------------------------------------------------
# building blocks
# ---------------------------------------------------------------------------------------------


class ConvBlock(nn.Module):
    """[N, C_in, L] -> [N, C_out, L]: Conv1d (same padding) -> GroupNorm -> GELU, residual when
    C_in == C_out. An optional `film` (gamma, beta), each [N, C_out, 1], modulates after the norm.
    """

    def __init__(self, c_in: int, c_out: int, kernel: int = 5, dilation: int = 1,
                 groups: int = 8):
        super().__init__()
        self.conv = nn.Conv1d(c_in, c_out, kernel, dilation=dilation,
                              padding=(kernel - 1) // 2 * dilation)
        self.norm = nn.GroupNorm(math.gcd(groups, c_out), c_out)
        self.residual = c_in == c_out

    def forward(self, x: torch.Tensor, film: tuple | None = None) -> torch.Tensor:
        h = self.norm(self.conv(x))
        if film is not None:
            h = film[0] * h + film[1]
        h = F.gelu(h)
        return x + h if self.residual else h


class Downsample(nn.Module):
    """[N, C, L] -> [N, C_out, L / factor] by a strided conv."""

    def __init__(self, c_in: int, c_out: int, factor: int = 2):
        super().__init__()
        self.conv = nn.Conv1d(c_in, c_out, factor, stride=factor)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.conv(x)


class Upsample(nn.Module):
    """[N, C, L] -> [N, C_out, L * factor] by a transposed conv."""

    def __init__(self, c_in: int, c_out: int, factor: int = 2):
        super().__init__()
        self.conv = nn.ConvTranspose1d(c_in, c_out, factor, stride=factor)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.conv(x)


def sinusoidal_positions(L: int, d: int, device=None) -> torch.Tensor:
    """[L, d] fixed sinusoidal position code (d even)."""
    pos = torch.arange(L, device=device, dtype=torch.float32)[:, None]
    i = torch.arange(0, d, 2, device=device, dtype=torch.float32)
    ang = pos / torch.pow(10000.0, i / d)
    out = torch.zeros(L, d, device=device)
    out[:, 0::2] = torch.sin(ang)
    out[:, 1::2] = torch.cos(ang[:, : d // 2])
    return out
