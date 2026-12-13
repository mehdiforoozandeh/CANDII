"""Map the covariate study's priors (cruxvault/results/t412/covstudy/priors.json) onto the flat
dotted keys of the synthetic generator (tools/t412/synthgen.py; keys in SYNTHGEN.md).

    python tools/t412/priors_map.py --priors cruxvault/results/t412/covstudy/priors.json \
        --track-stats cruxvault/results/t412/covstudy/track_stats.tsv --out mapped.json \
        [--calib gate.json --prev mapped_prev.json] [--exclude-experiments fold.txt]

Without --calib the biology keys start at the generator defaults. With --calib (the JSON of
synth_gate.py on a set generated with --prev) the biology keys of --prev are corrected toward the
measured statistics, one multiplicative step per round (`calibrate`). Every mapping, and every key
left at its default, is listed in the output's `_doc` and in SYNTHGEN.md ("Measured priors").
All inputs are measurements on in_eic = train prior rows only (covstudy.py read_rows).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
for _p in (_HERE, _HERE.parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import covstudy as CS  # noqa: E402
import synthgen as G  # noqa: E402

N = G.N_MAP
CHIP = ("narrow_histone", "broad_histone", "control")
#: labs need this many prior tracks (non-control, non-ATAC) before a measured effect is tied
MIN_LAB_TRACKS = 5
#: share of unmeasured labs whose xcor extension median falls in the upper tail (choice: about
#: one of the six vocabulary labs; the prior tracks hold 2 of 270 ChIP tracks >= 300 bp)
LAB_TAIL_FRAC = 0.15
#: control top-1% share: the floor of top1 that no signal fraction removes (calibration offset)
TOP1_FLOOR = 0.03
#: largest change of one key in one calibration round
STEP_MAX = 2.5
#: start of the shared coverage field's log sd before calibration (round 0 of the gate without
#: it: same-assay-across-cells Pearson 0.21 below measured, cross-assay 0.28 below)
FIELD_SD0 = 0.5
#: broad marks that get activity domains (synthgen.domain_field): the gate's autocorrelation
#: misses (H3K36me3, H3K79me2, H3K4me1) and the repressive marks that cost the most blind rank
DOMAIN_ASSAYS = ("H3K36me3", "H3K27me3", "H3K9me3", "H3K79me2", "H3K4me1")
#: start share of the activity domains in the assay signal (calibrated by the gate); the share
#: is bounded in [0, DOM_W_MAX], so it cannot run away against signal_frac (a multiplicative
#: weight did: it grew to 50 while the top-1 % calibration drove signal_frac to 0.02)
DOM_W0, DOM_W_MAX, DOM_GAIN = 0.5, 0.95, 2.0
#: lags (bins) of the autocorrelation curve that fit the domain length (beyond the fragment
#: kernel, about 8 bins), and the lag whose value calibrates the domain weight
DOM_FIT_LAGS = (16, 24, 32, 48, 64, 96, 128, 192, 256, 320, 400)
DOM_ACF_LAG = 32
#: largest change of a per-assay GC slope in one round; assays need this many measured tracks
GC_STEP, GC_MIN_TRACKS = 6.0, 3
#: an assay with no measured prior track (e.g. H3F3A once the paired-end fold is held out)
#: takes its shape keys from the measured assay of its family with the most tracks, else from
#: this donor (the other histone-variant track)
FAMILY_DONOR = {"h33": "H2AFZ"}
SHAPE_KEYS = ("signal_frac", "floor", "width", "gc_lin", "nb_size")
#: calibrated keys that map_keys also sets (their start value): --prev overrides them
CALIBRATED = ("background.field_sd",) + tuple(f"emission.{a}.dom" for a in DOMAIN_ASSAYS)

DOC = {
    "map.base_log.<class>.<s>": "minus the MAPQ-0 knob map_logratio (covariate_effects.knobs "
        "mapq|0|prior|<class>): log kept fraction per map stratum at the class's typical setup, "
        "stratum 0 = fully kept. A missing top stratum (no base reads) = previous - 1.0. ATAC "
        "has no MAPQ-0 view: chip value + g(100 PE) - g(36 SE)",
    "map.typ_len / typ_pe.<class>": "typical_setup read_length_median / run_type_mode",
    "map.se_beta.<s>, _sd": "read_length.by_run_type.single-ended.inv_L.beta (25 crop pairs); SD = "
        "pred 36to76 sd_boot / |1/76 - 1/36|",
    "map.pe_beta.<s>, _sd": "read_length.by_run_type.paired-ended.inv_L.beta (13 crop pairs); "
        "same SD rule",
    "map.sepe.chip.<s>, _sd": "blind_setup_path.histone.steps.76SE_to_76PE (11 se views), anchor "
        "76 bp; applied to narrow, broad and control",
    "map.sepe.chip (no histone se view)": "when blind_setup_path has no histone entry (all "
        "histone se views are in the paired-end hold-out fold), the DNase-seq 36SE_to_36PE step "
        "with anchor 36 bp",
    "map.sepe.dnase.<s>, _sd": "blind_setup_path.accessibility_dnase.steps.36SE_to_36PE "
        "(3 se views), anchor 36 bp",
    "map.sepe.atac.<s>, _sd": "minus knobs se|1|prior|accessibility_atac map_logratio, SE = "
        "sd / sqrt(n), anchor 100 bp",
    "lab.snr_sd": "between_experiment.top1pct_frac.assay_fe.lab_effect_sd (log top-1% share)",
    "lab.gc_lin_sd": "between_experiment.gc_slope.assay_fe.lab_effect_sd",
    "lab.gc_lin_mean": "biology.per_assay.chipseq-control.gc_slope median (technical GC slope)",
    "lab.<lab>.snr, _se": f"exp(lab coef - mean lab coef) of log top-1% share (assay FE model, "
        f"reference lab coef 0), labs with >= {MIN_LAB_TRACKS} prior non-control non-ATAC "
        "tracks; _se = the coef's cell-bootstrap SD (drawn per view; the reference lab gets "
        "the median SD of the others)",
    "lab.<lab>.gc_lin, _se": "lab.gc_lin_mean + gc_slope lab coef - mean lab coef; same labs",
    "dup.<class>.rate": "exp(knobs nodedup||prior|<class> log_cov_ratio median) - 1",
    "dup.<class>.signal_exp": "fit of the nodedup signal_logratio per base-signal stratum to "
        "log((1 + r w_k) / (1 + r)), w_k = (rel_k / Z)^exp (grid search; rel_k = stratum "
        "midpoints)",
    "ext.<class>.median_bp": "median extsize of prior tracks of the class (track_stats.tsv)",
    "lab.<lab>.ext_median_bp.<class>": f"median extsize of the lab's prior tracks in the class, "
        f">= {MIN_LAB_TRACKS} tracks; Snyder has 1 ChIP prior track (a control, 402 bp) and is "
        "drawn per view",
    "ext.between_lab_logsd / within_lab_logsd": "SD of log lab medians / median within-lab "
        "robust SD of log extsize (1.4826 MAD), ChIP classes",
    "ext.track_tail_frac": "share of ChIP prior tracks with extsize >= 300 bp",
    "ext.lab_tail_frac": f"{LAB_TAIL_FRAC} (choice, see LAB_TAIL_FRAC)",
    "signal_frac.<assay>": "calibrated: x ((top1_meas - f0) / (top1_syn - f0)), f0 = "
        f"{TOP1_FLOOR}, per round (gate), step <= {STEP_MAX}",
    "floor.<assay>": "signal floor of the assay (default signal.floor 0.05); calibrated: / the "
        "top1 correction when signal_frac.<assay> is at its cap 0.95 and top1 is still low",
    "width.<assay>": "calibrated (assays with an impulse emission): x peak_len_bins_mean ratio, "
        "measured / synthetic, per round, only once top1 passes (acf_len is reported only: it is set mostly by "
        "background structure at 1-10 kb, which the impulse width cannot reach)",
    "view.snr_sd": "calibrated: sqrt(old^2 + meas^2 - syn^2) of the pooled within-assay robust "
        "SD of log top1 (synthetic views vs prior tracks, track_stats.tsv; measured 0.48)",
    "ext.within_lab_logsd (calibrated)": "sqrt(old^2 + meas^2 - syn^2) of the within-class "
        "robust SD of log extsize (measured 0.21)",
    "background.field_sd": f"starts at {FIELD_SD0}; calibrated: - 2.0 x median over assays of "
        "(synthetic - measured) same-assay-across-cells 1 kb Pearson, clipped to [0, 1.5]",
    "signal.assay_jitter_sd": "calibrated: + 1.5 x median over assay pairs of (synthetic - "
        "measured) 1 kb cross-assay Pearson, clipped to [0.05, 1.2]",
    "dom.len_bins.<assay>": "activity-domain median length (bins), assays "
        f"{', '.join(DOMAIN_ASSAYS)}: tau / (1 - c), tau = decay length of the measured "
        "autocorrelation in excess of the input control's (biology.per_assay acf_median, log-"
        f"linear fit over lags {DOM_FIT_LAGS[0]}-{DOM_FIT_LAGS[-1]}), c = dom.cov; clipped to "
        "40-4000 bins (1-100 kb). A two-state domain process with coverage c and mean domain "
        "length L has correlation length L (1 - c)",
    "dom.cov.<assay>": "biology.per_assay.<assay>.domain_frac median (bins whose 1 kb mean is "
        ">= 2x the track mean)",
    "emission.<assay>.dom": f"domain share of the signal; starts at {DOM_W0}; calibrated: + "
        f"{DOM_GAIN} x (acf at lag {DOM_ACF_LAG} measured - synthetic), clipped to [0.02, "
        f"{DOM_W_MAX}]",
    "gc_lin.<assay>": f"per-assay GC slope added to every view's GC curve; calibrated: + (gc_slope "
        f"measured - synthetic), step <= {GC_STEP}, assays with >= {GC_MIN_TRACKS} measured tracks",
    "shape donors": "an assay with no measured prior track takes signal_frac, floor, width, "
        "gc_lin and nb_size from the measured assay of its family with the most tracks, else "
        f"from FAMILY_DONOR {FAMILY_DONOR} (listed in _source.shape_donors)",
    "--exclude-experiments": "every track_stats.tsv row of the listed experiments is dropped; "
        "priors.json must come from covstudy.py run with the same COVSTUDY_EXCLUDE",
    "left at default": "emission.*, comp_beta.*, nb_size.* (nb_phi_local is unreliable, "
        "COVSTUDY.md B), annot.*, cells.*, view.rep_jitter_sd, signal.jitter_scale_bp, "
        "platform.*, lab.gc_quad_*, xcor.err_*, frag.* (unused when ext.empirical), depth.* "
        "(already measured), genome.map_* (k-mer fallback only)",
}


def _arr(v, fill_last=None):
    out = []
    for i, x in enumerate(v):
        if x is None or (isinstance(x, float) and not math.isfinite(x)):
            x = (out[-1] + fill_last) if (fill_last is not None and out) else (out[-1] if out else 0.0)
        out.append(float(x))
    return out


def map_keys(pri: dict) -> dict:
    """map.* keys (module docstring of synthgen.map_logmult)."""
    P = {"map.empirical": 1.0, "background.field_sd": FIELD_SD0}
    rl = pri["covariate_effects"]["read_length"]["by_run_type"]
    dh = abs(1 / 76 - 1 / 36)
    for name, rt in (("se", "single-ended"), ("pe", "paired-ended")):
        f = rl[rt]["inv_L"]
        sd = f["pred"]["36to76"]["sd_boot"]
        for i in range(N):
            P[f"map.{name}_beta.{i}"] = float(f["beta"][i])
            P[f"map.{name}_beta_sd.{i}"] = float(sd[i]) / dh
    path = pri["blind_setup_path"]
    dn = path["accessibility_dnase"]["steps"]["36SE_to_36PE"]
    # without a measured histone se view (every one is in the paired-end hold-out fold) the
    # ChIP SE -> PE step is the DNase-seq step, transferred with its 36 bp anchor
    chip = path["histone"]["steps"]["76SE_to_76PE"] if "histone" in path else dn
    for fam, step in (("chip", chip), ("dnase", dn)):
        for i in range(N):
            P[f"map.sepe.{fam}.{i}"] = float(step["mean"][i])
            P[f"map.sepe_sd.{fam}.{i}"] = float(step["se"][i])
    k = pri["covariate_effects"]["knobs"]["se|1|prior|accessibility_atac"]
    m, sd = _arr(k["map_logratio"]["mean"]), _arr(k["map_logratio"]["sd"])
    for i in range(N):
        P[f"map.sepe.atac.{i}"] = -m[i]
        P[f"map.sepe_sd.atac.{i}"] = sd[i] / math.sqrt(max(k["n"], 1))
    for fam, a in (("chip", 76.0 if "histone" in path else 36.0), ("dnase", 36.0),
                   ("atac", 100.0)):
        P[f"map.sepe_anchor.{fam}"] = a
    for cls, t in pri["typical_setup"].items():
        P[f"map.typ_len.{cls}"] = float(t["read_length_median"])
        P[f"map.typ_pe.{cls}"] = float(t["run_type_mode"] == "paired-ended")
    knobs = pri["covariate_effects"]["knobs"]
    for cls in G.CLASSES:
        key = f"mapq|0|prior|{cls}"
        if key in knobs:
            lr = _arr(knobs[key]["map_logratio"]["mean"], fill_last=1.0)
            for i in range(N):
                P[f"map.base_log.{cls}.{i}"] = -lr[i] if i else 0.0
    # ATAC: no MAPQ-0 view; chip (narrow) base moved to 100 bp PE by the measured model
    full = {**G.default_priors(), **P}
    g = (G.map_logmult(full, "accessibility_atac", 100, True)
         - G.map_logmult(full, "narrow_histone", 36, False))
    for i in range(N):
        P[f"map.base_log.accessibility_atac.{i}"] = P[f"map.base_log.narrow_histone.{i}"] + g[i]
    return P


def lab_keys(pri: dict, tracks: list) -> dict:
    be = pri["covariate_effects"]["between_experiment"]
    P = {"lab.snr_sd": float(be["top1pct_frac"]["assay_fe"]["lab_effect_sd"]),
         "lab.gc_lin_sd": float(be["gc_slope"]["assay_fe"]["lab_effect_sd"]),
         "lab.gc_lin_mean": float(pri["biology"]["per_assay"]["chipseq-control"]["gc_slope"]
                                  ["median"])}
    n_lab = defaultdict(int)
    ref = None
    for t in tracks:
        if t["set"] == "prior" and t["class"] not in ("control", "accessibility_atac"):
            n_lab[t["lab"]] += 1
    for stat, kind in (("top1pct_frac", "snr"), ("gc_slope", "gc_lin")):
        coef = be[stat]["assay_fe"]["coef"]
        labs = {k[4:]: v for k, v in coef.items() if k.startswith("lab=")}
        ref = [lab for lab in n_lab if f"lab={lab}" not in coef]
        # the reference lab's coef is 0 by construction; give it the median SE of the others
        se_ref = float(np.median([v[1] for v in labs.values()])) if labs else 0.0
        allc = {**{lab: (0.0, se_ref) for lab in ref}, **{k: tuple(v) for k, v in labs.items()}}
        mean = float(np.mean([v[0] for v in allc.values()]))
        for lab, (c, sd) in allc.items():
            if n_lab.get(lab, 0) < MIN_LAB_TRACKS:
                continue
            if kind == "snr":
                P[f"lab.{lab}.snr"] = math.exp(c - mean)
                P[f"lab.{lab}.snr_se"] = float(sd)
            else:
                P[f"lab.{lab}.gc_lin"] = P["lab.gc_lin_mean"] + c - mean
                P[f"lab.{lab}.gc_lin_se"] = float(sd)
    return P


def _fit_dup_exp(sig_lr: list, rate: float) -> float:
    """Exponent e of the duplicate weight w ~ rel^e that best fits the nodedup signal_logratio
    per base-signal stratum (covstudy SIG_EDGES; stratum 0, rel = 0, is skipped)."""
    mids = np.array([0.25, 0.75, 1.5, 3.0, 6.0, 12.0, 24.0])
    y = np.array([np.nan if v is None else v for v in sig_lr[1:]], float)
    ok = np.isfinite(y)
    best = (np.inf, 0.0)
    for e in np.linspace(0, 2, 81):
        for lz in np.linspace(-4, 4, 81):
            w = (mids / math.exp(lz)) ** e
            pred = np.log(1 + rate * w) - math.log(1 + rate)
            d = pred[ok] - y[ok]
            sse = float(((d - d.mean()) ** 2).sum())       # free offset (depth normalization)
            if sse < best[0]:
                best = (sse, float(e))
    return best[1]


def knob_keys(pri: dict) -> dict:
    P = {}
    knobs = pri["covariate_effects"]["knobs"]
    for cls in G.CLASSES:
        k = knobs.get(f"nodedup||prior|{cls}")
        if not k:
            continue
        r = math.exp(k["log_cov_ratio"]["median"]) - 1
        P[f"dup.{cls}.rate"] = r
        P[f"dup.{cls}.signal_exp"] = _fit_dup_exp(k["signal_logratio"]["mean"], r)
    P["dup.rate"] = P.get("dup.narrow_histone.rate", 0.1)
    return P


def ext_keys(tracks: list) -> dict:
    P = {"ext.empirical": 1.0}
    chip = [t for t in tracks if t["set"] == "prior" and t["class"] in CHIP and t["extsize"]]
    by = defaultdict(list)
    for t in chip:
        by[(t["class"], t["lab"])].append(float(t["extsize"]))
    for cls in CHIP:
        v = [float(t["extsize"]) for t in chip if t["class"] == cls]
        P[f"ext.{cls}.median_bp"] = float(np.median(v))
    meds, within = [], []
    for (cls, lab), v in sorted(by.items()):
        if len(v) < MIN_LAB_TRACKS:
            continue
        med = float(np.median(v))
        P[f"lab.{lab}.ext_median_bp.{cls}"] = med
        meds.append(math.log(med) - math.log(P[f"ext.{cls}.median_bp"]))
        lv = np.log(v)
        within.append(1.4826 * float(np.median(np.abs(lv - np.median(lv)))))
    P["ext.between_lab_logsd"] = float(np.std(meds, ddof=1))
    P["ext.within_lab_logsd"] = float(np.median(within))
    ext = np.array([float(t["extsize"]) for t in chip])
    P["ext.track_tail_frac"] = float((ext >= 300).mean())
    P["ext.lab_tail_frac"] = LAB_TAIL_FRAC
    P["ext.tail_lo_bp"] = 300.0
    P["ext.tail_hi_bp"] = float(max(ext.max(), 300.0))
    return P


def fit_domain(acf: list, acf_ctrl: list, cov: float) -> tuple[float, float]:
    """(tau, median domain length) in bins from an assay's median autocorrelation curve and the
    input control's: tau = -1 / slope of log(acf - acf_ctrl) over DOM_FIT_LAGS; length =
    tau / (1 - cov), clipped to 40-4000 bins."""
    lags = list(CS.ACF_LAGS)
    x, y = [], []
    for k in DOM_FIT_LAGS:
        e = acf[lags.index(k)] - acf_ctrl[lags.index(k)]
        if e > 0.01:
            x.append(k)
            y.append(math.log(e))
    if len(x) < 3:
        return float("nan"), 40.0
    slope = float(np.polyfit(x, y, 1)[0])
    tau = 1e9 if slope >= 0 else -1.0 / slope
    return tau, float(np.clip(tau / max(1.0 - cov, 0.05), 40.0, 4000.0))


def dom_keys(pri: dict) -> dict:
    """Activity-domain keys of DOMAIN_ASSAYS from the measured biology (prior rows only)."""
    bio = pri["biology"]["per_assay"]
    ctrl = bio[G.C.CONTROL]["acf_median"]
    P = {}
    for a in DOMAIN_ASSAYS:
        e = bio.get(a)
        if not e or not e.get("acf_median"):
            continue
        cov = float(e["domain_frac"]["median"])
        _, L = fit_domain(e["acf_median"], ctrl, cov)
        P[f"dom.len_bins.{a}"] = L
        P[f"dom.cov.{a}"] = cov
        P[f"emission.{a}.dom"] = DOM_W0
    return P


def calibrate(prev: dict, gate: dict) -> tuple[dict, list]:
    """One correction round of the biology keys from a gate result (synth_gate.py JSON)."""
    P, log = {}, []
    defaults = G.default_priors()

    def cur(k):
        return float(prev.get(k, defaults[k]))

    for a, st in gate.get("per_assay", {}).items():
        if a == G.C.CONTROL:
            continue
        t = st.get("top1pct_frac", {})
        if t.get("syn") is not None and t.get("meas") is not None:
            r = (t["meas"] - TOP1_FLOOR) / max(t["syn"] - TOP1_FLOOR, 1e-3)
            r = float(np.clip(r, 1 / STEP_MAX, STEP_MAX))
            k = f"signal_frac.{a}"
            if cur(k) >= 0.94 and r > 1:
                # the signal share is at its cap: concentrate the signal by lowering its floor
                kf = f"floor.{a}"
                P[kf] = float(np.clip(cur(kf) / r, 0.002, 1.0))
                log.append(f"{kf} {cur(kf):.4f} -> {P[kf]:.4f} (signal_frac at its cap)")
            P[k] = float(np.clip(cur(k) * r, 0.02, 0.95))
            log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (top1 meas {t['meas']:.3f} syn "
                       f"{t['syn']:.3f})")
        imp = any(cur(f"emission.{a}.{c}") > 0 for c in G.IMPULSES)
        pl = st.get("peak_len_bins_mean", {})
        top1_ok = t.get("flag") == "pass"      # a weak signal also shortens the peaks: fix it first
        if imp and top1_ok and pl.get("syn") and pl.get("meas"):
            r = pl["meas"] / pl["syn"]
            r = float(np.clip(r, 1 / STEP_MAX, STEP_MAX))
            k = f"width.{a}"
            P[k] = float(np.clip(cur(k) * r, 1.0, 80.0))
            log.append(f"{k} {cur(k):.2f} -> {P[k]:.2f}")
        k = f"emission.{a}.dom"
        ac = st.get(f"acf_{DOM_ACF_LAG}", {})
        if cur(k) > 0 and ac.get("syn") is not None and ac.get("meas") is not None:
            P[k] = float(np.clip(cur(k) + DOM_GAIN * (ac["meas"] - ac["syn"]), 0.02, DOM_W_MAX))
            log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (acf lag {DOM_ACF_LAG} meas "
                       f"{ac['meas']:.3f} syn {ac['syn']:.3f})")
        g = st.get("gc_slope", {})
        if (g.get("syn") is not None and g.get("meas") is not None
                and st.get("n_meas", 0) >= GC_MIN_TRACKS):
            k = f"gc_lin.{a}"
            P[k] = float(np.clip(cur(k) + np.clip(g["meas"] - g["syn"], -GC_STEP, GC_STEP),
                                 -15.0, 15.0))
            log.append(f"{k} {cur(k):+.2f} -> {P[k]:+.2f} (gc_slope meas {g['meas']:.2f} syn "
                       f"{g['syn']:.2f})")
    sp = gate.get("spread", {})
    e = sp.get("top1pct_frac", {})
    if e.get("syn") and e.get("meas"):
        # per-view signal-concentration spread: the variance gap goes to view.snr_sd
        k = "view.snr_sd"
        gap = e["meas"] ** 2 - e["syn"] ** 2
        P[k] = float(np.clip(math.sqrt(max(cur(k) ** 2 + gap, 0.0025)), 0.05, 1.0))
        log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (log top1 spread meas {e['meas']:.3f} "
                   f"syn {e['syn']:.3f})")
    e = sp.get("extsize", {})
    if e.get("syn") and e.get("meas"):
        k = "ext.within_lab_logsd"
        gap = e["meas"] ** 2 - e["syn"] ** 2
        P[k] = float(np.clip(math.sqrt(max(cur(k) ** 2 + gap, 0.0025)), 0.02, 0.6))
        log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (log extsize spread meas {e['meas']:.3f} "
                   f"syn {e['syn']:.3f})")
    d = gate.get("same_assay", {}).get("median_diff")
    if d is not None:
        k = "background.field_sd"
        P[k] = float(np.clip(cur(k) - 2.0 * d, 0.0, 1.5))
        log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (same-assay median diff {d:+.3f})")
    d = gate.get("cross_assay", {}).get("median_diff")
    if d is not None:
        k = "signal.assay_jitter_sd"
        P[k] = float(np.clip(cur(k) + 1.5 * d, 0.05, 1.2))
        log.append(f"{k} {cur(k):.3f} -> {P[k]:.3f} (cross-assay median diff {d:+.3f})")
    return P, log


#: keys zeroed by --label-only (the control arm: covariate labels vary, signal shape does not)
LABEL_ONLY_ZERO = ("view.snr_sd", "lab.snr_sd", "lab.gc_lin_sd", "lab.gc_quad_sd",
                   "lab.frag_sd_bp", "platform.gc_lin_sd", "platform.nb_size_mult_sd",
                   "view.gc_lin_sd", "ext.between_lab_logsd", "ext.within_lab_logsd",
                   "ext.lab_tail_frac", "ext.track_tail_frac")


def label_only(d: dict) -> dict:
    """The label-only control of a calibrated priors file: every per-view and per-lab variation
    of signal shape (concentration, GC curve, platform dispersion, extension) is removed, and
    every lab-tied measured effect is dropped, so views of one track differ only in their
    covariate labels and in the mechanistic read-length / run-type mappability (map.*) that
    those labels imply. Biology (cells, jitter fields) is unchanged."""
    out = {k: v for k, v in d.items()
           if not (k.startswith("lab.") and k.count(".") >= 2
                   and k.split(".")[-1] not in ("snr_sd", "gc_lin_sd", "gc_lin_mean",
                                                "gc_quad_mean", "gc_quad_sd", "frag_sd_bp"))
           and not (k.startswith("lab.") and ".ext_median_bp." in k)}
    for k in LABEL_ONLY_ZERO:
        out[k] = 0.0
    src = dict(out.get("_source", {}))
    src["label_only"] = True
    out["_source"] = src
    return out


def read_tsv(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def shape_donors(pri: dict) -> dict:
    """assay -> donor assay, for every non-control assay without a measured prior track."""
    bio = pri["biology"]["per_assay"]
    n = {a: int(e.get("n_tracks", 0)) for a, e in bio.items()}
    out = {}
    for a in G.C.TRACKS:
        if a == G.C.CONTROL or n.get(a, 0) > 0:
            continue
        fam = G.FAMILY_OF[a]
        same = sorted((b for b in n if n[b] > 0 and G.FAMILY_OF.get(b) == fam),
                      key=lambda b: (-n[b], b))
        d = same[0] if same else FAMILY_DONOR.get(fam)
        if d and n.get(d, 0) > 0:
            out[a] = d
    return out


def build(priors_json, track_stats, prev=None, gate=None, exclude_experiments=None) -> dict:
    pri = json.loads(Path(priors_json).read_text(encoding="utf-8"))
    tracks = read_tsv(track_stats)
    xids = set()
    if exclude_experiments:
        xids = G.read_exclusions(exclude_experiments)
        G.check_priors_exclusion(pri, xids, priors_json)
        tracks = [t for t in tracks if not G.row_excluded(t, xids)]
    P = {}
    P.update(map_keys(pri))
    P.update(lab_keys(pri, tracks))
    P.update(knob_keys(pri))
    P.update(ext_keys(tracks))
    P.update(dom_keys(pri))
    log = []
    if prev:
        prevd = json.loads(Path(prev).read_text(encoding="utf-8"))
        for k, v in prevd.items():
            if not k.startswith("_") and (k not in P or k in CALIBRATED):
                P[k] = v                      # earlier calibrated biology keys carry over
    else:
        prevd = {}
    if gate:
        upd, log = calibrate({**prevd, **P}, json.loads(Path(gate).read_text(encoding="utf-8")))
        P.update(upd)
    donors = shape_donors(pri)
    defaults = G.default_priors()
    for a, d in donors.items():
        for s in SHAPE_KEYS:
            P[f"{s}.{a}"] = float(P.get(f"{s}.{d}", defaults[f"{s}.{d}"]))
    out = {"_doc": DOC, "_source": {"priors": str(priors_json), "track_stats": str(track_stats),
                                    "prev": str(prev or ""), "gate": str(gate or ""),
                                    "exclude_experiments": sorted(xids),
                                    "shape_donors": donors, "calibration_log": log}}
    out.update({k: P[k] for k in sorted(P)})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--priors", help="covstudy priors.json")
    ap.add_argument("--track-stats", help="covstudy track_stats.tsv")
    ap.add_argument("--prev", help="the mapped priors of the previous round")
    ap.add_argument("--calib", help="synth_gate.py JSON of a set generated with --prev")
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude-experiments", help="file of experiment ids (one per line) held "
                                                  "out of every calibration input")
    ap.add_argument("--label-only", help="write the label-only control of this calibrated "
                                         "priors file to --out (no other input is used)")
    a = ap.parse_args(argv)
    if a.label_only:
        d = json.loads(Path(a.label_only).read_text(encoding="utf-8"))
        Path(a.out).write_text(json.dumps(label_only(d), indent=1), encoding="utf-8")
        print(a.out)
        return 0
    if not (a.priors and a.track_stats):
        ap.error("--priors and --track-stats are required (unless --label-only)")
    if a.calib and not a.prev:
        ap.error("--calib needs --prev")
    out = build(a.priors, a.track_stats, a.prev, a.calib, a.exclude_experiments)
    Path(a.out).write_text(json.dumps(out, indent=1), encoding="utf-8")
    for line in out["_source"]["calibration_log"]:
        print(line)
    print(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
