"""Rebuild index.html and DECK.md from deck_src.html: the Solar exploration report (paper arc).

Every number on a slide is read here from a record file under results/t434/ and embedded
as DATA. Nothing is typed into the deck. Three kinds of read:
  json   a key path of a numbers file
  table  one cell of the one table row (markdown or tsv) that matches a pattern
  prose  one capture group of a pattern that matches the file exactly once
A pattern that matches zero or several times stops the build. The build also writes
  numbers_trace.tsv   every key with its file, line and the text that was read
  DECK.md             the markdown mirror of the deck, with the numbers filled in
and records the sha256 of every file it read in the deck-sources manifest, which
`crux deck --verify index.html` checks.

    python build_deck.py            # the vault is two folders up
"""
import hashlib, html, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
R = "results/t434/"
F = dict(
    kit=R + "evalkit/REFERENCE.md",
    iter=R + "iter/LEADS.md",
    g3=R + "next/gaze3/GAZE3.md", g3n=R + "next/gaze3/numbers.json",
    arms=R + "next/gaze3/ARMS.md", armsn=R + "next/gaze3/arms_numbers.json",
    dif=R + "diffusion/EXPLORE.md", difs=R + "diffusion/SUMMARY.tsv",
    jepa=R + "jepa/EXPLORE.md",
    ll=R + "latent_loss/EXPLORE.md",
    mask=R + "masking/EXPLORE.md", maskp=R + "masking/pairs_r2.tsv",
    g4=R + "next/gaze4_rna/GAZE4.md",
    lvl=R + "next/gaze4_rna/LEVEL_ARMS.md", lvln=R + "next/gaze4_rna/level/parta_numbers.json",
    dna=R + "dna_encoder/INVESTIGATION.md",
)
_text, _json, read = {}, {}, []
D, TRACE = {}, []          # key -> {s, v, es, h};  (key, file, line, raw)


def text(f):
    if f not in _text:
        p = VAULT / F[f]
        read.append(p)
        _text[f] = p.read_bytes().decode("utf-8")
    return _text[f]


def lines(f):
    return text(f).split("\n")


def _span(f, after, before):
    """(first, last) 0-based line range of file f between two heading patterns."""
    L, a, b = lines(f), 0, None
    if after:
        hit = [i for i, l in enumerate(L) if re.search(after, l)]
        assert len(hit) == 1, f"{f}: after={after!r} matched {len(hit)} lines"
        a = hit[0] + 1
    if before:
        hit = [i for i, l in enumerate(L) if i >= a and re.search(before, l)]
        assert hit, f"{f}: before={before!r} matched nothing"
        b = hit[0]
    return a, (len(L) if b is None else b)


def row(f, pat, after=None, before=None, sep="|"):
    """Cells and 1-based line number of the one table row of f that matches pat."""
    L = lines(f)
    a, b = _span(f, after, before)
    hit = [i for i in range(a, b) if re.search(pat, L[i])]
    assert len(hit) == 1, f"{f}: row {pat!r} matched {len(hit)} lines"
    cells = [c.strip() for c in L[hit[0]].split(sep)]
    if sep == "|":
        cells = cells[1:-1]
    return cells, hit[0] + 1


def prose(f, pat):
    """Capture groups and 1-based line of the one match of pat in f (whitespace is loose)."""
    t = text(f)
    hit = list(re.finditer(pat, t, flags=re.S))
    assert len(hit) == 1, f"{f}: prose {pat!r} matched {len(hit)} times"
    return hit[0].groups(), t.count("\n", 0, hit[0].start()) + 1


NUM = r"[+-]?\d[\d,]*(?:\.\d+)?"


def put(key, s, f, line, es=None, two=False, raw=None):
    """Store one number. s and es are the strings as the record wrote them. h is the
    half-width a chart draws: twice the standard error (two=True: the bracket already is)."""
    assert key not in D, key
    s = s.strip()
    v = float(s.replace(",", ""))
    e = float(es) if es is not None else None
    D[key] = {"s": s, "v": v, "es": es, "h": (e if two else 2 * e) if e is not None else None, "two": two}
    TRACE.append((key, F[f], line, raw if raw is not None else s + (f" ({es})" if es else "")))


def cell(key, f, cells_line, i, two=False, pick=0):
    """One table cell of the form 'value (se)' or 'value (se; se)': the larger se is kept.
    pick selects the n-th number outside the brackets when a cell holds several."""
    cells, line = cells_line
    c = cells[i].replace("*", "")
    br = re.search(r"\(([^)]*)\)", c)
    ses = re.findall(r"\d+\.\d+", br.group(1)) if br else []
    es = max(ses, key=float) if ses else None
    outside = re.sub(r"\([^)]*\)", " ", c)
    vals = re.findall(NUM, outside)
    put(key, vals[pick], f, line, es=es, two=two, raw=cells[i])


def jget(f, path):
    if f not in _json:
        p = VAULT / F[f]
        read.append(p)
        _json[f] = json.loads(p.read_bytes().decode("utf-8"))
    d = _json[f]
    for k in path:
        d = d[k]
    return d


def jput(key, f, path, dec, sign=False, se=None, two=False, scale=1):
    v = jget(f, path) * scale
    s = f"{v:+.{dec}f}" if sign else f"{v:.{dec}f}"
    es = None
    if se is not None:
        es = f"{max(jget(f, p) for p in se) * scale:.{dec}f}"
    put(key, s, f, 0, es=es, two=two, raw="json " + ".".join(map(str, path)))


def pput(keys, f, pat, **kw):
    g, line = prose(f, pat)
    for k, s in zip(keys, g):
        if k:
            put(k, s, f, line, raw=s, **kw)


# ----------------------------------------------------------------- the shared scoring kit
pput(["kit.windows", "kit.regions", "kit.targets"], "kit",
     r"trained on (64,000) windows of chr1, scored on (200) fixed regions of chr21 "
     r"\(409,600 bins of 25 bp; 406,400 kept after the masks\), (45) validation targets")
pput(["kit.plainseeds"], "kit", r"\nPlain seeds: (5) \(")
for m, lab in [("gwcorr", "gwcorr"), ("lnmse", "ln mse"), ("gwspear", "gwspear"), ("nll", "nll"),
               ("crps", "crps"), ("crpso", "crps_oracle_scaled"), ("scale", "scale_error")]:
    r_ = row("kit", r"^\| %s \|" % re.escape(lab), after=r"^### Inputs: full", before=r"^### Inputs: thin3")
    cell(f"kit.{m}.mean", "kit", r_, 2)
    cell(f"kit.{m}.res", "kit", r_, 5)
    eff, seeds = r_[0][7].split(";")
    put(f"kit.{m}.eff", eff, "kit", r_[1], raw=r_[0][7])
    put(f"kit.{m}.seeds", seeds, "kit", r_[1], raw=r_[0][7])

# -------------------------------------------- self-conditioning and iterative imputation
for k, pat in [("sc0", r"^\| self-conditioning \| 0 \|"), ("sc1", r"^\| self-conditioning \| 1 \|"),
               ("nu0", r"^\| no uncertainty channel \| 0 \|"), ("nu1", r"^\| no uncertainty channel \| 1 \|")]:
    cell(f"iter.held.{k}", "iter", row("iter", pat, after=r"^### 3\.1", before=r"^### 3\.2"), 3)
for k, pat in [("sc", r"^\| self-conditioning \(existing checkpoints\)"),
               ("wide", r"^\| wide recycle in training"), ("widen", r"^\| wide drafts, narrow last pass"),
               ("order", r"^\| ordered imputation"), ("code1", r"^\| low-dimensional draft, weight 1 "),
               ("code01", r"^\| low-dimensional draft, weight 0\.1")]:
    r_ = row("iter", pat, after=r"^## 4\. Arms trained", before=r"^## 4b")
    cell(f"iter.arm.{k}.s0", "iter", r_, 5)
    cell(f"iter.arm.{k}.s1", "iter", r_, 6)
r_ = row("iter", r"^\| minus plain at 1,024 bins, equal bins seen", after=r"^### R2a", before=r"^### R2b")
cell("iter.ctx.s0", "iter", r_, 1); cell("iter.ctx.s1", "iter", r_, 2)
r_ = row("iter", r"^\| imputation: self-conditioning at 2 passes minus plain twice the windows")
cell("iter.den.s0", "iter", r_, 1); cell("iter.den.s1", "iter", r_, 2)
r_ = row("iter", r"^\| self-conditioning, chr1 pilot \|")
cell("iter.p2.untrained.s0", "iter", r_, 1); cell("iter.p2.untrained.s1", "iter", r_, 2)
r_ = row("iter", r"^\| denoising: pass 2 minus pass 1, same checkpoint")
cell("iter.p2.trained.s0", "iter", r_, 1); cell("iter.p2.trained.s1", "iter", r_, 2)
pput(["iter.res1", "iter.res2"], "iter",
     r"Resolution \(twice the paired standard error\): (0\.024) for one checkpoint against one "
     r"checkpoint \(range 0\.015 to 0\.027\), and (0\.018) for a 2-seed mean")

# ------------------------------------------------- gaze of sequence and annotations
C10 = ["confirmation", "seq_r2_10kb", "gc_corr"]
for lab in ["Ren", "Bernstein", "Stamatoyannopoulos", "Costello", "Snyder"]:
    jput(f"g3.gc.{lab}", "g3n", C10 + [f"minus_affine|{lab}", "mean"], 2, sign=True,
         se=[C10 + [f"minus_affine|{lab}", "se"]])
    jput(f"g3.gcn.{lab}", "g3n", C10 + [f"minus_affine|{lab}", "n"], 0)
for lab in ["Ren", "Bernstein"]:
    jput(f"g3.gcctl.{lab}", "g3n", C10 + [f"control_minus_mean|{lab}", "mean"], 2, sign=True,
         se=[C10 + [f"control_minus_mean|{lab}", "se"]])
jput("g3.gc.diff", "g3n", C10 + ["Ren_minus_Bernstein_by_cell_welch", "diff"], 2)
FG = ["feature_groups_median_r2", "confirmation_10kb"]
for k in ["track", "minus_mean", "minus_affine", "minus_affine_ownctl", "minus_ladder"]:
    jput(f"g3.r2.{k}", "g3n", FG + ["all_sequence", k], 3)
jput("g3.r2.gcmap", "g3n", FG + ["gc_and_mappability", "track"], 2)
LM = ["confirmation", "level_matched"]
for who in ["model", "ladder"]:
    for reg in ["island", "promoter_no_island", "shore"]:
        p = LM + [f"region4|{who}|{reg}"]
        v, (lo, hi) = jget("g3n", p + ["matched_ratio_geo_mean"]), jget("g3n", p + ["ci95"])
        D[f"g3.lm.{who}.{reg}"] = {"s": f"{v:.2f}", "v": v, "es": None, "h": None, "lo": lo, "hi": hi,
                                   "ci": f"{lo:.2f} to {hi:.2f}"}
        TRACE.append((f"g3.lm.{who}.{reg}", F["g3n"], 0, "json " + ".".join(p)))
IT = ["confirmation", "input_thinning"]
for k, name in [("full", "gc_tilt|full|Ren_minus_Bernstein"), ("none", "gc_tilt|noinputs|Ren_minus_Bernstein"),
                ("noneN", "gc_tilt|noinputs_dnaN|Ren_minus_Bernstein")]:
    jput(f"g3.tilt.{k}", "g3n", IT + [name, "diff"], 2, sign=True, se=[IT + [name, "se"]])
jput("g3.n.rows", "g3n", ["meta", "n_rows"], 0)
jput("g3.n.cells", "g3n", ["meta", "cells"], 0)
pput(["g3.mix.island", "g3.mix.tss", "g3.mix.genome"], "g3",
     r"error drop (7\.2)% inside islands, (11\.7)% next to TSS, about (1)% genome-wide")
pput(["g3.looks", "g3.tests"], "g3", r"lists the (20) looks of the discovery step, about (6,300) tests")
pput(["g3.jobs", "g3.cpuh", "g3.gpuh"], "g3",
     r"(40) Solar jobs, (38\.1) allocated CPU-hours, one GPU job of (1\.6) hours")

# ----------------------------------------------------- arms derived from that gaze
for arm in ["nodna", "seqtracks", "droplab", "droplabgroup", "gcscalar"]:
    for cond in ["full", "thin3"]:
        for m, dec in [("mse", 3), ("mseprom", 3), ("gwcorr", 4)]:
            p = ["arms", arm, cond, m]
            jput(f"arms.{arm}.{cond}.{m}", "lvln", p + ["mean"], dec, sign=True,
                 se=[p + ["se_seeds"], p + ["se_targets"]])
for arm in ["nodna", "droplabgroup"]:
    p = ["mechanism", arm, "thin3"]
    jput(f"arms.tilt.{arm}", "armsn", p + ["diff_minus_plain"], 2, sign=True, se=[p + ["se_seeds_paired"]])
pput(["arms.params.plain", "arms.params.nodna"], "arms",
     r"The plain model has (993,615) parameters at width 25\. Without the DNA encoder and its tower it has (746,763)")
pput(["arms.jobs", "arms.gpus"], "arms", r"\n(36) jobs on (4) GPUs, 4 h 04 min of wall time")
pput(["lvl.res.gw", "lvl.res.mse"], "lvl",
     r"\(full: `gwcorr` (0\.0045), ln `mse` (0\.050), ln `mseprom` 0\.062, combined rank 0\.15;")

# ----------------------------------------------------------------------- diffusion
DIFROWS = [("yard", "twice_windows", None), ("thin1", "thin_one", r"^\| count thinning, one pass \|"),
           ("mask1", "mask_one", r"^\| bin unmasking, one pass \|"), ("gauss1", "gauss_one", r"^\| Gaussian, one pass \|"),
           ("maskS4", "mask_K4_S4", r"^\| bin unmasking, sampler K=4, S=4 \|"),
           ("gaussS4", "gauss_K4_S4", r"^\| Gaussian, sampler K=4, S=4 \|"),
           ("thinS4", "thin_K8_S4", r"^\| count thinning, sampler K=8, S=4 \|"),
           ("thinS1", "thin_K8_S1", r"^\| count thinning, sampler K=8, S=1")]
for k, tsvname, mdpat in DIFROWS:
    r_ = row("difs", r"^%s\t" % tsvname, after=r"^### full", before=r"^### thin3", sep="\t")
    cell(f"dif.{k}.gw", "difs", r_, 2); cell(f"dif.{k}.mse", "difs", r_, 3); cell(f"dif.{k}.nll", "difs", r_, 10)
    if mdpat:
        r2 = row("dif", mdpat, after=r"^## 2\. Verdict table", before=r"^## 3\.")
        put(f"dif.{k}.passes", r2[0][1], "dif", r2[1])
pput(["dif.res.gw", "dif.res.mse"], "dif",
     r"for a 2-seed mean against a 7-seed mean it is about (0\.0073) gwcorr and (0\.080) ln mse")
pput(["dif.hours"], "dif", r"after about (4\.5) hours")

# ---------------------------------------------------------------------------- JEPA
RANK = []
for k, pat in [("none", r"^\| round 1, no remedy"), ("a1", r"^\| a1: variance 1"), ("a2", r"^\| a2: variance 5"),
               ("a3", r"^\| a3: variance 25"), ("b16", r"^\| b16:"), ("b32", r"^\| b32:"), ("c", r"^\| c: full cell")]:
    cells, line = row("jepa", pat, after=r"^## R3\.", before=r"^## R4\.")
    strs = re.findall(r"\d+\.\d+", cells[4])
    vals = [float(x) for x in strs]
    ch = int(cells[1])
    lo, hi = min(vals), max(vals)
    D[f"jepa.rank.{k}"] = {"s": f"{min(strs, key=float)} to {max(strs, key=float)}", "v": 100 * (lo + hi) / 2 / ch, "es": None, "h": None,
                           "lo": 100 * lo / ch, "hi": 100 * hi / ch, "ch": ch}
    TRACE.append((f"jepa.rank.{k}", F["jepa"], line, cells[4] + " of " + cells[1] + " channels"))
for k, pat in [("gwfull", r"^\| gwcorr, full \|"), ("gwthin", r"^\| gwcorr, 3 inputs \|"),
               ("msefull", r"^\| ln mse, full \|"), ("nllfull", r"^\| nll, full \|")]:
    r_ = row("jepa", pat, after=r"^## R6\.", before=r"^## R7\.")
    cell(f"jepa.aux.hid.{k}", "jepa", r_, 1); cell(f"jepa.aux.cell.{k}", "jepa", r_, 2); cell(f"jepa.yard.{k}", "jepa", r_, 3)
r_ = row("jepa", r"^\| pretrained 32,000 \+ fine-tuned 32,000", after=r"^## R5\.", before=r"^## R6\.")
cell("jepa.pre.ft.gwfull", "jepa", r_, 1); cell("jepa.pre.ft.gwthin", "jepa", r_, 2)
r_ = row("jepa", r"^\| frozen encoder \+ 32,000 readout windows", after=r"^## R5\.", before=r"^## R6\.")
cell("jepa.pre.fz.gwfull", "jepa", r_, 1); cell("jepa.pre.fz.gwthin", "jepa", r_, 2)
r_ = row("jepa", r"^\| NLL per 25 bp bin \|", after=r"^## R7\.", before=r"^## R8\.")
cell("jepa.acc.nll", "jepa", r_, 3)
put("jepa.acc.better", r_[0][4].split(" of ")[0], "jepa", r_[1], raw=r_[0][4])
put("jepa.acc.n", r_[0][4].split(" of ")[1], "jepa", r_[1], raw=r_[0][4])
pput(["jepa.res.full", "jepa.res.thin"], "jepa",
     r"Resolution for a mean of 5 seeds against 5: gwcorr (0\.0051) \(full\), (0\.0065) \(3 inputs\)")
pput(["jepa.compute"], "jepa", r"64,000 windows; compute (1\.052) times plain")

# ------------------------------------------------ latent regularization and the loss
LL71 = [("crps3", r"^\| CRPS term, weight 3 \("), ("crps1", r"^\| CRPS term, weight 1 \("),
        ("shared", r"^\| one dispersion per track \("), ("thin", r"^\| input thinning \(")]
COLS71 = [("gw", 1), ("gwthin", 2), ("mse", 4), ("nll", 5), ("crps", 6), ("crpso", 7), ("scale", 8), ("cov90", 9), ("cov50", 10)]
for k, pat in LL71:
    r_ = row("ll", pat, after=r"^### 7\.1", before=r"^### 7\.2")
    for m, i in COLS71:
        cell(f"ll.{k}.{m}", "ll", r_, i)
LL72 = [("corr", r"^\| correlation term 0\.5"), ("robust", r"^\| robust loss"), ("drop", r"^\| dropout 0\.1"),
        ("wd", r"^\| weight decay 0\.1"), ("vib", r"^\| variational bottleneck"), ("winsum", r"^\| window-sum likelihood"),
        ("level1", r"^\| window scale latent, KL weight 1 \|"), ("level01", r"^\| window scale latent, KL weight 0\.1 \|")]
for k, pat in LL72:
    r_ = row("ll", pat, after=r"^### 7\.2", before=r"^## 8\.")
    cell(f"ll.{k}.gw", "ll", r_, 1); cell(f"ll.{k}.mse", "ll", r_, 2); cell(f"ll.{k}.nll", "ll", r_, 3)
    cell(f"ll.{k}.scale", "ll", r_, 4)
for k, pat in [("eqc", r"^\| \(a\) equal compute"), ("halves", r"^\| \(b\) pseudo-replicate halves kept, imputation"),
               ("chr8", r"^\| \(c\) trained on chr8, scored on chr21"), ("w128", r"^\| \(d\) 128,000 windows"),
               ("w256", r"^\| \(d\) 256,000 windows")]:
    r_ = row("ll", pat, after=r"^## R2\.2", before=r"^## R2\.3")
    cell(f"ll.hard.{k}.gw", "ll", r_, 2)
    put(f"ll.hard.{k}.seeds", r_[0][1], "ll", r_[1])
COLS32 = [("gw", 2), ("gwthin", 3), ("mse", 5), ("nll", 6), ("crps", 7), ("scale", 8), ("cov90", 9), ("cov50", 10)]
for k, pat, cols in [("full", r"^\| CRPS arm minus plain \| 200 regions", COLS32),
                     ("fulleq", r"^\| CRPS arm minus plain at 1\.21 times the windows \| 200 regions", COLS32),
                     ("whole", r"^\| CRPS arm minus plain \| whole chr21", COLS32[:6]),
                     ("wholeeq", r"^\| CRPS arm minus plain at 1\.21 times the windows \| whole chr21", COLS32[:6]),
                     ("mask", r"^\| whole-position mask minus plain \| 200 regions", COLS32)]:
    r_ = row("ll", pat, after=r"^## R3\.2", before=r"^## R3\.3")
    for m, i in cols:
        cell(f"ll.r3.{k}.{m}", "ll", r_, i)
pput(["ll.r3.plain.crps", "ll.r3.plain.crpso", "ll.r3.plain.scale"], "ll",
     r"CRPS (0\.951) \(oracle-scaled (0\.932), scale error (0\.019)\), 90% coverage")
pput(["ll.r3.seeds"], "ll", r"\nEach arm has (3) seeds\. Cells: difference of the 3-seed means")
pput(["ll.cost.pct"], "ll", r"about (21)% more training wall time")
pput(["ll.cost.r3"], "ll", r"total (18\.9) L40S-hours")
pput(["ll.arms"], "ll", r"Stop after (18) arms and one lead")
pput(["ll.over.s2", None, "ll.over.s6"], "ll",
     r"thinning read ln mse (-0\.098) \((0\.041)\) with 2 seeds and (\+0\.004) \(0\.017\) with 6")
pput(["ll.res6.gw", "ll.res6.mse", "ll.res6.nll"], "ll",
     r"Resolution of the kit for 6 seeds per side \(its 1-against-1 figure over the square root of 6\): "
     r"gwcorr (0\.0047), ln mse (0\.051), NLL (0\.022)")
pput(["ll.r3.better.gw", "ll.r3.better.n"], "ll", r"Breadth: gwcorr improved in (31) of (45) targets \(30 of 45 on whole chr21\)")

# ---------------------------------------------------------------------------- masking
pput(["mask.mix.imp", "mask.mix.cor", "mask.mix.same"], "mask",
     r"entries are (49\.1)% imputation, (25\.0)%\s+correction, (25\.8)% same-view")
r_ = row("mask", r"^\| share with at most 3 \|")
cell("mask.le3.train", "mask", r_, 1); cell("mask.le3.val", "mask", r_, 2); cell("mask.le3.blind", "mask", r_, 3)
r_ = row("mask", r"^\| minimum / quartile / median")
for k, i in [("train", 1), ("val", 2), ("blind", 3)]:
    put(f"mask.median.{k}", r_[0][i].split("/")[2], "mask", r_[1], raw=r_[0][i])
r_ = row("mask", r"^\| 3 \| whole positions, 1 kb, half of the windows", after=r"^## 7\. Results", before=r"^## 8\.")
cell("mask.r1.pos.gw", "mask", r_, 3); cell("mask.r1.pos.gwthin", "mask", r_, 4)
r_ = row("mask", r"^\| 7 \| 1 kb chunks in an assay", after=r"^## 7\. Results", before=r"^## 8\.")
cell("mask.r1.chunk.gw6", "mask", r_, 3)
pput(["mask.r1.chunk.gw2"], "mask", r"\(it was (\+0\.0145) at 2 seeds\)")
r_ = row("mask", r"^\| 2 \| binomial split", after=r"^## 7\. Results", before=r"^## 8\.")
cell("mask.r1.split.den", "mask", r_, 7)
for k, pair in [("pilot", "pos:plain"), ("halves", "posH:plainH"), ("w2", "pos2x:plain2x"), ("w4", "pos4x:plain4x"),
                ("chr8", "posc8:plainc8"), ("whole", "pos:plain:kit_whole:kit_whole")]:
    for m in ["gwcorr_full", "gwcorr_thin3"]:
        c, line = row("maskp", r"^%s\t%s\t" % (re.escape(pair), m), sep="\t")
        put(f"mask.h.{k}.{m[7:]}", c[6], "maskp", line, es=max(c[7], c[8], key=float), raw="\t".join(c))
        if m == "gwcorr_full":
            put(f"mask.h.{k}.n", c[2], "maskp", line, raw="\t".join(c))
pput(["mask.halves.gw", "mask.halves.gwthin"], "mask",
     r"The halves alone raised `gwcorr` by (\+0\.0090) full and (\+0\.0099) with 3 inputs")
pput(["mask.den.before", "mask.den.after"], "mask",
     r"denoising NLL of the plain model from (1\.417) to (0\.983)")
pput(["mask.arms", "mask.hours1"], "mask", r"Stop after (21) arms and about (7) hours")
pput(["mask.gpuh2"], "mask", r"GPU job hours of round 2: (25\.4) \(")
pput(["mask.res6"], "mask", r"Resolution used: (0\.0047) in `gwcorr` for 6 seeds against 6")

# ------------------------------------------------------------- gaze with RNA-seq
pput(["g4.c1.d", "g4.c1.dlo", "g4.c1.dhi", "g4.c1.d4"], "g4",
     r"R2 gain (\+0\.043) \[(0\.011), (0\.076)\] at promoters with 0 other tracks; (0\.000) with 4 or more")
pput(["g4.c1.c", "g4.c1.clo", "g4.c1.chi", "g4.c1.c4"], "g4",
     r"passed: (\+0\.035) \[(0\.013), (0\.049)\]; (0\.000) \|")
pput(["g4.c2.d", "g4.c2.dlo", "g4.c2.dhi"], "g4", r"oracle rescale removes (47)% \[(41)%, (59)%\] of squared error")
pput(["g4.c2.c", "g4.c2.clo", "g4.c2.chi"], "g4", r"passed: (52)% \[(42)%, (61)%\];")
pput(["g4.c3.din", "g4.c3.dbt"], "g4", r"Spearman (0\.343) inside a lab against (0\.020) between labs")
pput(["g4.c3.cin", "g4.c3.cbt", "g4.c3.assays", "g4.c3.nassays"], "g4",
     r"passed: (0\.371) against (0\.008); (7) of (8) assays")
pput(["g4.c4.rank", "g4.c4.rankc"], "g4", r"rank agreement (0\.94) \| 22 cell types, 39 targets \| passed: 1\.095; 3 of 39; (0\.94)")
pput(["g4.c5.gap", "g4.c5.lo", "g4.c5.hi"], "g4", r"passed: 1\.018; 0\.909; gap (\+0\.014) \[(-0\.017), (0\.036)\]")
pput(["g4.match", "g4.cells"], "g4", r"\n(40) of the (51) EIC cell types have matched RNA-seq")
pput(["g4.looks", "g4.tests"], "g4", r"\n(13) looks with about (2,700) tests on discovery")
pput(["g4.jobs", "g4.cpuh"], "g4", r"\((58) jobs, (19\.9) CPU-hours\)")

# ------------------------------------------------------- enrichment-level covariate
for k, pat in [("out.fair.full", r"^\| output side \| fair \(the bar\) \| full"),
               ("out.fair.thin", r"^\| output side \| fair \(the bar\) \| thinned"),
               ("out.oracle.full", r"^\| output side \| oracle \(analysis only\) \| full"),
               ("out.unknown.full", r"^\| output side \| unknown \| full"),
               ("both.fair.full", r"^\| both sides \| fair \(the bar\) \| full"),
               ("both.fair.thin", r"^\| both sides \| fair \(the bar\) \| thinned")]:
    r_ = row("lvl", pat, after=r"^## 3\. Part B")
    cell(f"lvl.{k}.gw", "lvl", r_, 3, two=True); cell(f"lvl.{k}.mse", "lvl", r_, 4, two=True)
    cell(f"lvl.{k}.prom", "lvl", r_, 5, two=True)
r_ = row("lvl", r"^\| oracle minus fair \| full")
cell("lvl.within.prom", "lvl", r_, 4, two=True)
pput(["lvl.r"], "lvl", r"at r = (0\.569) \(mean absolute error")
pput(["lvl.resB.gw", "lvl.resB.mse", "lvl.resB.prom"], "lvl",
     r"Resolution at 2 seeds, from the reader: full `gwcorr` (0\.0079), ln `mse` (0\.086), ln `mseprom` (0\.107)")

# ---------------------------------------------------------------------- DNA encoder
for k, pat in [("n", r"^\| all N \|"), ("s12", r"^\| shifted by 12 bases"), ("s1", r"^\| shifted by 1 bin"),
               ("s4", r"^\| shifted by 4 bins"), ("s40", r"^\| shifted by 40 bins"), ("shuf", r"^\| bins shuffled"),
               ("other", r"^\| DNA of another window")]:
    r_ = row("dna", pat, after=r"^## 6\. Results of step 1", before=r"^## 7\.")
    cell(f"dna.probe.{k}.full", "dna", r_, 1); cell(f"dna.probe.{k}.thin", "dna", r_, 3); cell(f"dna.probe.{k}.none", "dna", r_, 5)
for k, pat in [("gc", r"^\| GC content alone"), ("ridge", r"^\| ridge on GC, CpG and 4-mer frequencies \(263 features\) \| chr1 \|"),
               ("path", r"^\| the pilot's DNA path as built \| chr1 \|"), ("staged", r"^\| staged encoder with max pooling"),
               ("large", r"^\| large path")]:
    r_ = row("dna", pat, after=r"^## 7\. Results of step 2", before=r"^## 8\.")
    cell(f"dna.cap.{k}", "dna", r_, 4)
pput(["dna.align.bases"], "dna", r"0 mismatches in (409,600) bases")
EQ = [("pilot", r"^\| plain pilot \(chr1, 64,000 windows\) \| 6", r"^### 8\.1", r"^### 8\.2"),
      ("six", r"^\| six chromosomes \(chr1 to chr6\), 64,000 windows \| 6", r"^### 8\.1", r"^### 8\.2"),
      ("noavgP", r"^\| no cross-cell average input, chr1 \| 3", r"^### 8\.1", r"^### 8\.2"),
      ("bigP", r"^\| the same pair \| \*\*12\*\*", r"^### 8\.2", r"^### 8\.3"),
      ("full", r"^\| the same pair \| \*\*12\*\*", r"^## 16\.", r"^## 17\."),
      ("bigF", r"^\| \(c\) against \(c0\)", r"^## 16\.", r"^## 17\."),
      ("noavgF", r"^\| \(d\) against \(d0\)", r"^## 16\.", r"^## 17\.")]
for k, pat, a, b in EQ:
    r_ = row("dna", pat, after=a, before=b)
    cell(f"dna.eq.{k}.full", "dna", r_, 3, two=True); cell(f"dna.eq.{k}.thin", "dna", r_, 4, two=True)
    cell(f"dna.eq.{k}.mse", "dna", r_, 5, two=True)
    put(f"dna.eq.{k}.seeds", r_[0][1].replace("*", ""), "dna", r_[1])
r_ = row("dna", r"^\| no DNA, with the augmentation", after=r"^## 14\.", before=r"^## 15\.")
cell("rc.pilot.full", "dna", r_, 3, two=True); cell("rc.pilot.thin", "dna", r_, 4, two=True)
r_ = row("dna", r"^\| ln mse \|", after=r"^## 20\.", before=r"^## 21\.")
cell("rc.full.dna.full", "dna", r_, 1, two=True); cell("rc.full.dna.thin", "dna", r_, 2, two=True)
cell("rc.full.nodna.full", "dna", r_, 3, two=True); cell("rc.full.nodna.thin", "dna", r_, 4, two=True)
pput(["dna.pair.wall", "dna.pair.gpuh"], "dna",
     r"One pair of 6 seeds costs about (0\.8) hours of wall time on 2 GPUs, which is (1\.6) GPU-hours")
pput(["dna.gpuh"], "dna", r"Whole investigation: (24\.6) GPU-hours")
pput(["dna.return"], "dna", r"The DNA returns about (20)% of the thinned loss")
pput(["dna.lvl.recipe", "dna.lvl.noavgdna", "dna.lvl.noavg"], "dna",
     r"mean correlation: recipe 0\.582 and (0\.566); no average with DNA 0\.420 and (0\.388); "
     r"no average without DNA 0\.400 and (0\.342)")
pput(["dna.res6.full", "dna.res6.thin", "dna.res6.mse"], "dna",
     r"beyond the 6-seed resolution \(correlation (0\.0044) full, (0\.0055) thinned; ln mse (0\.052), 0\.048;")
pput(["dna.recipe.windows"], "dna", r"every key kept: (160,000) windows, every training chromosome")
pput(["dna.params.path", "dna.params.all"], "dna", r"free 12% of the parameters \((119,377) of (993,615)\)")
pput(["dna.comparisons"], "dna", r"beyond the resolution, in (14) comparisons")

# =========================================================================== charts
# A chart is a spec the page renders. Rows name DATA keys; no number is typed here.
# kind forest: a point with a line of twice the standard error on each side.
# kind bars:   a level per row; an optional interval (lo, hi) from the record.
PILOT, FULLR, YARD, MUTE, KNOW = "var(--pilot)", "var(--full)", "var(--yard)", "var(--mute)", "var(--know)"


def fr(lab, k, col=PILOT, grp=None):
    return {"lab": lab, "k": k, "col": col, "grp": grp}


CH = {}
CH["figKit"] = {"kind": "ratio", "title": "Effect of twice the training windows, in units of the kit's resolution (one checkpoint against one)",
                "rows": [{"lab": lab, "num": f"kit.{m}.eff", "den": f"kit.{m}.res", "col": c} for lab, m, c in [
                    ("genome-wide Pearson correlation", "gwcorr", PILOT), ("ln mean squared error", "lnmse", PILOT),
                    ("genome-wide Spearman correlation", "gwspear", MUTE), ("negative log-likelihood", "nll", MUTE),
                    ("CRPS", "crps", MUTE), ("CRPS, oracle-scaled part", "crpso", MUTE), ("CRPS, scale-error part", "scale", MUTE)]],
                "cap": "size of the yardstick effect divided by the resolution; above the dashed line one seed per side can show it"}
CH["figIter"] = {"kind": "forest", "title": "Negative log-likelihood of each variant against the plain model at equal compute", "dec": 3,
                 "rows": [fr("self-conditioning, seed 0", "iter.arm.sc.s0"), fr("self-conditioning, seed 1", "iter.arm.sc.s1"),
                          fr("wide recycle, seed 0", "iter.arm.wide.s0"), fr("wide recycle, seed 1", "iter.arm.wide.s1"),
                          fr("ordered imputation, seed 0", "iter.arm.order.s0"), fr("ordered imputation, seed 1", "iter.arm.order.s1"),
                          fr("low-dimensional draft, seed 0", "iter.arm.code1.s0"), fr("low-dimensional draft, seed 1", "iter.arm.code1.s1"),
                          fr("twice the context, seed 0", "iter.ctx.s0"), fr("twice the context, seed 1", "iter.ctx.s1"),
                          fr("trained on denoising, seed 0", "iter.den.s0"), fr("trained on denoising, seed 1", "iter.den.s1")],
                 "cap": "negative log-likelihood, variant minus plain at equal compute; lower is better"}
CH["figGC"] = {"kind": "bars", "title": "(a) Correlation of a track with GC content, by lab", "signed": True,
               "rows": [{"lab": lab_, "k": f"g3.gc.{lab}", "col": c} for lab_, lab, c in [
                   ("Ren", "Ren", PILOT), ("Bernstein", "Bernstein", FULLR), ("Stamatoyannopoulos", "Stamatoyannopoulos", MUTE),
                   ("Costello", "Costello", MUTE), ("Snyder", "Snyder", MUTE)]],
               "cap": "cross-cell average removed first; line: twice the standard error over experiments"}
CH["figR2"] = {"kind": "bars", "title": "(b) Variance that sequence explains, at 10 kb",
               "rows": [{"lab": "the track", "k": "g3.r2.track", "col": PILOT},
                        {"lab": "minus cross-cell average", "k": "g3.r2.minus_mean", "col": PILOT},
                        {"lab": "minus fitted average", "k": "g3.r2.minus_affine", "col": PILOT},
                        {"lab": "also minus own control", "k": "g3.r2.minus_affine_ownctl", "col": PILOT},
                        {"lab": "minus same-cell tracks", "k": "g3.r2.minus_ladder", "col": FULLR}],
               "cap": "median R2 of a ridge regression on sequence features, over experiments"}
CH["figIsland"] = {"kind": "bars", "title": "(a) Excess error at equal signal level, against bins away from promoters", "ref": 1,
                   "rows": [{"lab": "CpG island, pilot model", "k": "g3.lm.model.island", "col": PILOT},
                            {"lab": "CpG island, linear baseline", "k": "g3.lm.ladder.island", "col": MUTE},
                            {"lab": "other promoter, pilot model", "k": "g3.lm.model.promoter_no_island", "col": PILOT},
                            {"lab": "other promoter, linear baseline", "k": "g3.lm.ladder.promoter_no_island", "col": MUTE}],
                   "cap": "ratio of excess squared error; line: 95% confidence interval over targets"}
CH["figTilt"] = {"kind": "forest", "title": "(b) Lab difference in the GC tilt of the model's error", "dec": 2,
                 "rows": [fr("all inputs, with DNA", "g3.tilt.full"), fr("no same-cell inputs, with DNA", "g3.tilt.none"),
                          fr("no same-cell inputs, DNA removed", "g3.tilt.noneN", FULLR)],
                 "cap": "Ren-lab targets minus Bernstein-lab targets; zero means no lab-specific GC error"}
ARMLAB = [("no DNA encoder", "nodna"), ("4 sequence tracks in place of DNA", "seqtracks"), ("lab removed", "droplab"),
          ("lab, platform and donor removed", "droplabgroup"), ("GC-response level in place of lab", "gcscalar")]
CH["figArms"] = {"kind": "forest", "title": "Change of ln mean squared error when a covariate or the DNA is removed (6 seeds per arm)", "dec": 3,
                 "rows": [fr(f"{lab}, {cl}", f"arms.{a}.{c}.mse", PILOT if c == "full" else YARD)
                          for lab, a in ARMLAB for c, cl in [("full", "full inputs"), ("thin3", "thinned inputs")]],
                 "res": "lvl.res.mse", "cap": "arm minus plain; +0.07 is 7% worse; band: kit resolution at 6 seeds"}
DIFLAB = [("plain, twice the windows (yardstick)", "yard", YARD), ("count thinning, one pass", "thin1", PILOT),
          ("bin unmasking, one pass", "mask1", PILOT), ("Gaussian, one pass", "gauss1", PILOT),
          ("bin unmasking, sampler", "maskS4", FULLR), ("Gaussian, sampler", "gaussS4", FULLR),
          ("count thinning, sampler", "thinS4", FULLR), ("count thinning, one sample", "thinS1", FULLR)]
CH["figDifGw"] = {"kind": "forest", "title": "(a) Genome-wide correlation", "dec": 3, "res": "dif.res.gw",
                  "rows": [fr(l, f"dif.{k}.gw", c) for l, k, c in DIFLAB], "passes": "dif",
                  "cap": "arm minus plain; higher is better"}
CH["figDifMse"] = {"kind": "forest", "title": "(b) ln mean squared error", "dec": 2, "res": "dif.res.mse",
                   "rows": [fr(l, f"dif.{k}.mse", c) for l, k, c in DIFLAB], "nolab": True,
                   "cap": "arm minus plain; lower is better"}
CH["figRank"] = {"kind": "bars", "title": "(a) Effective rank of the target latent, as a share of its channels (%)", "ref": 20,
                 "rows": [{"lab": l, "k": f"jepa.rank.{k}", "col": c} for l, k, c in [
                     ("no remedy", "none", FULLR), ("variance and covariance, weak", "a1", PILOT),
                     ("the same, medium", "a2", PILOT), ("the same, strong", "a3", PILOT),
                     ("16-channel target", "b16", FULLR), ("32-channel target", "b32", FULLR), ("coarse full-cell target", "c", FULLR)]],
                 "cap": "JEPA-only phase, last three printed steps; dashed line: the bar written before the run"}
CH["figJepa"] = {"kind": "forest", "title": "(b) Genome-wide correlation against the plain model", "dec": 4, "res": "jepa.res.full",
                 "rows": [fr("plain, twice the windows (yardstick)", "jepa.yard.gwfull", YARD),
                          fr("auxiliary loss, full-cell target", "jepa.aux.cell.gwfull"),
                          fr("auxiliary loss, hidden-assay target", "jepa.aux.hid.gwfull"),
                          fr("pretraining, then fine-tuning", "jepa.pre.ft.gwfull", FULLR),
                          fr("pretraining, frozen encoder", "jepa.pre.fz.gwfull", FULLR)],
                 "cap": "full inputs; arm minus plain; higher is better; band: kit resolution"}
LLLAB = [("CRPS term, weight 3", "crps3", PILOT), ("CRPS term, weight 1", "crps1", PILOT),
         ("one dispersion per track", "shared", PILOT), ("input thinning", "thin", PILOT),
         ("window scale latent", "level1", FULLR), ("variational bottleneck", "vib", MUTE),
         ("window-sum likelihood", "winsum", MUTE), ("weight decay, ten times", "wd", MUTE), ("dropout before the head", "drop", MUTE)]
CH["figLLgw"] = {"kind": "forest", "title": "(a) Genome-wide correlation", "dec": 4, "res": "ll.res6.gw",
                 "rows": [fr(l, f"ll.{k}.gw", c) for l, k, c in LLLAB], "cap": "arm minus plain; higher is better"}
CH["figLLnll"] = {"kind": "forest", "title": "(b) Negative log-likelihood", "dec": 3, "res": "ll.res6.nll", "nolab": True,
                  "rows": [fr(l, f"ll.{k}.nll", c) for l, k, c in LLLAB], "cap": "arm minus plain; lower is better"}
CH["figCrps"] = {"kind": "forest", "title": "Gain in genome-wide correlation from the CRPS term, test by test", "dec": 4,
                 "rows": [fr("pilot, equal windows", "ll.crps3.gw", PILOT, "pilot"),
                          fr("pilot, equal compute", "ll.hard.eqc.gw", PILOT), fr("pilot, with pseudo-replicate halves", "ll.hard.halves.gw", PILOT),
                          fr("pilot, trained on chr8", "ll.hard.chr8.gw", PILOT), fr("pilot, four times the windows", "ll.hard.w256.gw", PILOT),
                          fr("full recipe, 200 regions", "ll.r3.full.gw", FULLR), fr("full recipe, 200 regions, equal compute", "ll.r3.fulleq.gw", FULLR),
                          fr("full recipe, whole chr21", "ll.r3.whole.gw", FULLR), fr("full recipe, whole chr21, equal compute", "ll.r3.wholeeq.gw", FULLR)],
                 "cap": "CRPS arm minus plain, full inputs; a line that crosses zero fails the bar"}
CH["figCrpsCost"] = {"kind": "pairs", "title": "The CRPS term on the other measures: pilot against full recipe",
                     "panels": [{"lab": "ln mean squared error", "a": "ll.crps3.mse", "b": "ll.r3.full.mse", "good": "lower"},
                                {"lab": "negative log-likelihood", "a": "ll.crps3.nll", "b": "ll.r3.full.nll", "good": "lower"},
                                {"lab": "CRPS", "a": "ll.crps3.crps", "b": "ll.r3.full.crps", "good": "lower"},
                                {"lab": "50% coverage", "a": "ll.crps3.cov50", "b": "ll.r3.full.cov50", "good": "none"}],
                     "cap": "CRPS arm minus plain; upper row pilot, lower row full recipe; line: twice the standard error"}
CH["figMaskMix"] = {"kind": "bars", "title": "(a) What a training window asks for (% of entries)",
                    "rows": [{"lab": "imputation: track hidden", "k": "mask.mix.imp", "col": PILOT},
                             {"lab": "correction: other view", "k": "mask.mix.cor", "col": YARD},
                             {"lab": "same view, bins hidden", "k": "mask.mix.same", "col": MUTE}],
                    "cap": "measured on 20,000 draws of the training sampler"}
CH["figMaskIn"] = {"kind": "bars", "title": "(b) Share of targets with at most 3 visible assays",
                   "rows": [{"lab": "training", "k": "mask.le3.train", "col": MUTE},
                            {"lab": "validation", "k": "mask.le3.val", "col": PILOT},
                            {"lab": "blind (metadata only)", "k": "mask.le3.blind", "col": FULLR}],
                   "cap": "visible assays of the same cell, control excluded"}
CH["figMask"] = {"kind": "forest", "title": "Gain in genome-wide correlation from the whole-position mask, test by test", "dec": 4,
                 "rows": [r for lab, k in [("pilot", "pilot"), ("pilot, whole chr21", "whole"), ("pilot, four times the windows", "w4"),
                                           ("pilot, trained on chr8", "chr8"), ("pilot, with pseudo-replicate halves", "halves")]
                          for r in (fr(f"{lab}, full inputs", f"mask.h.{k}.full", PILOT), fr(f"{lab}, thinned inputs", f"mask.h.{k}.thin3", YARD))]
                 + [fr("full recipe, full inputs", "ll.r3.mask.gw", FULLR), fr("full recipe, thinned inputs", "ll.r3.mask.gwthin", FULLR)],
                 "cap": "mask arm minus the plain model of the same condition; a line that crosses zero fails the bar"}
CH["figExpr"] = {"kind": "ivl", "title": "(a) What expression adds to a track at promoters (R2 gain)",
                 "rows": [{"lab": "no other track, discovery", "k": "g4.c1.d", "lo": "g4.c1.dlo", "hi": "g4.c1.dhi", "col": PILOT},
                          {"lab": "no other track, confirmation", "k": "g4.c1.c", "lo": "g4.c1.clo", "hi": "g4.c1.chi", "col": PILOT},
                          {"lab": "4 or more tracks, discovery", "k": "g4.c1.d4", "col": MUTE},
                          {"lab": "4 or more tracks, confirmation", "k": "g4.c1.c4", "col": MUTE}],
                 "cap": "line: 95% confidence interval over cell types"}
CH["figLab"] = {"kind": "bars", "title": "(b) Does track similarity follow expression similarity?",
                "rows": [{"lab": "inside a lab, discovery", "k": "g4.c3.din", "col": PILOT},
                         {"lab": "inside a lab, confirmation", "k": "g4.c3.cin", "col": PILOT},
                         {"lab": "between labs, discovery", "k": "g4.c3.dbt", "col": FULLR},
                         {"lab": "between labs, confirmation", "k": "g4.c3.cbt", "col": FULLR}],
                "cap": "Spearman correlation over pairs of cell types, median over assays"}
CH["figLevel"] = {"kind": "forest", "title": "Change of ln mean squared error at promoters with the enrichment-level covariate (2 seeds)", "dec": 3,
                  "res": "lvl.resB.prom",
                  "rows": [fr("output side, level predicted from the cell type", "lvl.out.fair.full.prom"),
                           fr("output side, true level (analysis only)", "lvl.out.oracle.full.prom", MUTE),
                           fr("output side, no level given", "lvl.out.unknown.full.prom", MUTE),
                           fr("both sides, level predicted from the cell type", "lvl.both.fair.full.prom", FULLR)],
                  "cap": "full inputs; arm minus plain; lower is better; band: kit resolution at 2 seeds"}
CH["figProbe"] = {"kind": "forest", "title": "(a) Loss of correlation when the DNA is perturbed at inference", "dec": 3,
                  "rows": [fr("shifted by 12 bases", "dna.probe.s12.none"), fr("shifted by 25 bp", "dna.probe.s1.none"),
                           fr("shifted by 100 bp", "dna.probe.s4.none"), fr("shifted by 1 kb", "dna.probe.s40.none"),
                           fr("bins shuffled", "dna.probe.shuf.none"), fr("DNA of another window", "dna.probe.other.none")],
                  "cap": "plain pilot, no same-cell inputs; perturbed minus intact"}
CH["figCap"] = {"kind": "bars", "title": "(b) The DNA path alone: R2 at 1 kb on the cross-cell average, chr21",
                "rows": [{"lab": "GC content alone", "k": "dna.cap.gc", "col": MUTE},
                         {"lab": "k-mer ridge regression", "k": "dna.cap.ridge", "col": MUTE},
                         {"lab": "the pilot's DNA path", "k": "dna.cap.path", "col": PILOT},
                         {"lab": "staged encoder", "k": "dna.cap.staged", "col": PILOT},
                         {"lab": "larger DNA path, six chromosomes", "k": "dna.cap.large", "col": YARD}],
                "cap": "median over 36 tracks; no count input"}
CH["figDna"] = {"kind": "forest", "title": "Genome-wide correlation with DNA minus without DNA, at equal parameters (thinned inputs)", "dec": 3,
                "res": "dna.res6.thin",
                "rows": [fr("pilot, 1 million parameters", "dna.eq.pilot.thin"), fr("pilot, six training chromosomes", "dna.eq.six.thin"),
                         fr("pilot, 5.6 million parameters", "dna.eq.bigP.thin"),
                         fr("full recipe, 1 million parameters", "dna.eq.full.thin", FULLR),
                         fr("full recipe, 5.6 million parameters", "dna.eq.bigF.thin", FULLR),
                         fr("pilot, no cross-cell average input", "dna.eq.noavgP.thin", YARD),
                         fr("full recipe, no cross-cell average input", "dna.eq.noavgF.thin", YARD)],
                "cap": "line: twice the larger standard error; band: kit resolution at 6 seeds"}
CH["figRc"] = {"kind": "forest", "title": "Change of ln mean squared error from reverse-complement augmentation (6 seeds)", "dec": 3,
               "res": "dna.res6.mse",
               "rows": [fr("pilot, no DNA, full inputs", "rc.pilot.full"), fr("pilot, no DNA, thinned inputs", "rc.pilot.thin"),
                        fr("full recipe, no DNA, full inputs", "rc.full.nodna.full", FULLR), fr("full recipe, no DNA, thinned inputs", "rc.full.nodna.thin", FULLR),
                        fr("full recipe, with DNA, full inputs", "rc.full.dna.full", FULLR), fr("full recipe, with DNA, thinned inputs", "rc.full.dna.thin", FULLR)],
               "cap": "augmented minus not augmented; lower is better; band: kit resolution at 6 seeds"}
CH["figLesson"] = {"kind": "slope", "title": "Each pilot lead, as a multiple of its own bar (twice the standard error)",
                   "rows": [{"lab": "CRPS term in the loss", "a": "ll.crps3.gw", "b": "ll.r3.wholeeq.gw", "sign": 1, "col": PILOT},
                            {"lab": "whole-position mask", "a": "mask.h.pilot.full", "b": "ll.r3.mask.gw", "sign": 1, "col": YARD},
                            {"lab": "reverse-complement augmentation", "a": "rc.pilot.full", "b": "rc.full.nodna.full", "sign": -1, "col": KNOW}],
                   "cap": "gain divided by twice its standard error; above the dashed line the gain clears its bar"}
CH["figCost"] = {"kind": "bars", "title": "GPU-hours that the records state",
                 "rows": [{"lab": "masking, second round", "k": "mask.gpuh2", "col": PILOT},
                          {"lab": "DNA encoder, whole line", "k": "dna.gpuh", "col": PILOT},
                          {"lab": "CRPS term, full recipe, data not staged", "k": "ll.cost.r3", "col": FULLR},
                          {"lab": "one full-recipe pair, data staged", "k": "dna.pair.gpuh", "col": KNOW}],
                 "cap": "the other lines recorded jobs or hours of wall time, not GPU-hours"}

# the scoreboard: one row per line of work. v = verdict class; the text names DATA keys in {braces}
BOARD = [
    ("Six held self-conditioning jobs", "null", "Second-pass change {iter.held.sc0|vse}; zero in all four checkpoints."),
    ("Self-conditioning and iterative imputation", "null", "Four families and two later probes; none beat the plain model at equal compute."),
    ("Gaze of sequence and annotations", "know", "Five conjectures; labs differ in GC response ({g3.gc.Ren} against {g3.gc.Bernstein})."),
    ("Arms derived from that gaze", "know", "No lead; the lab covariate is worth {arms.droplab.full.mse} in ln mse when removed."),
    ("Diffusion variant, three forms", "null", "One pass ties on correlation; samplers change it by as much as {dif.thinS1.gw}."),
    ("JEPA variant", "marg", "Collapse repaired; auxiliary gain {jepa.aux.cell.gwfull|vse} in correlation."),
    ("Latent regularization", "null", "A latent that reads only inputs collapses; one that reads the target breaks calibration."),
    ("CRPS term in the loss", "died", "Pilot {ll.crps3.gw|vse}; full recipe, whole chr21, equal compute {ll.r3.wholeeq.gw|vse}."),
    ("Whole-position mask", "died", "Pilot {mask.h.pilot.full|vse}; full recipe {ll.r3.mask.gw|vse}."),
    ("Gaze of EIC data with RNA-seq", "know", "Five conjectures; expression adds {g4.c1.c} R2 only when no other track exists."),
    ("Enrichment-level covariate", "null", "Promoter ln mse {lvl.out.fair.full.prom|vse}; no gain."),
    ("DNA encoder", "know", "Neutral with the cross-cell average ({dna.eq.full.full|vse}); {dna.eq.noavgF.thin} without it."),
    ("Reverse-complement augmentation", "died", "Pilot ln mse {rc.pilot.full|vse}; full recipe {rc.full.nodna.full|vse}."),
]
RECORDS = [
    ("shared scoring kit", "exp/t434-evalkit", "evalkit/REFERENCE.md"),
    ("self-conditioning and iterative imputation", "exp/t434-iter-leads", "iter/LEADS.md"),
    ("gaze of sequence and annotations", "exp/t434-gaze3", "next/gaze3/GAZE3.md, numbers.json"),
    ("arms derived from that gaze", "exp/t434-gaze3-arms", "next/gaze3/ARMS.md, arms_numbers.json"),
    ("diffusion variant", "exp/t434-diffusion", "diffusion/EXPLORE.md, SUMMARY.tsv"),
    ("JEPA variant", "exp/t434-jepa", "jepa/EXPLORE.md"),
    ("latent regularization and loss", "exp/t434-latent-loss", "latent_loss/EXPLORE.md"),
    ("masking protocol", "exp/t434-masking", "masking/EXPLORE.md, pairs_r2.tsv"),
    ("gaze of EIC data with RNA-seq", "exp/t434-gaze4-rna", "next/gaze4_rna/GAZE4.md"),
    ("enrichment-level covariate", "exp/t434-level-covariate", "next/gaze4_rna/LEVEL_ARMS.md, level/parta_numbers.json"),
    ("DNA encoder and reverse-complement augmentation", "exp/t434-dna-encoder", "dna_encoder/INVESTIGATION.md"),
    ("this deck", "exp/t434-solar-report", "presentations/solar-exploration-2026-12-26/"),
]
for c in CH.values():                       # every chart key must exist
    for r in c.get("rows", []) + c.get("panels", []):
        for f_ in ("k", "a", "b", "num", "den", "lo", "hi"):
            assert r.get(f_) is None or r[f_] in D, (r, f_)
    assert c.get("res") is None or c["res"] in D, c["res"]

data = {"n": D, "charts": CH, "board": BOARD, "records": RECORDS}

# ================================================================== write the page
src_path = HERE / "deck_src.html"
src = src_path.read_bytes().decode("utf-8")


def fill(key, fmt=None):
    d = D[key]
    if fmt == "se":
        return d["es"]
    if fmt == "vse":
        return f"{d['s']} ± {d['es']}" if d.get("two") else f"{d['s']} ({d['es']})"
    if fmt == "ci":
        return d["ci"]
    if fmt == "abs":
        return d["s"].lstrip("+-")
    return d["s"]


def macro(m):
    key, _, fmt = m.group(1).partition("|")
    assert key in D, f"deck_src.html names an unknown key: {key}"
    assert fmt != "vse" or D[key]["es"], f"{key} has no standard error"
    return f'<span data-k="{key}"' + (f' data-f="{fmt}"' if fmt else "") + "></span>"


page = re.sub(r"\{\{([^{}]+)\}\}", macro, src)                         # {{key}} or {{key|vse}}
page = re.sub(r"\[\[([^\[\]]+)\]\]", r'<span data-src="literal">\1</span>', page)   # [[chr21]]
read += [pathlib.Path(__file__).resolve(), src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in dict.fromkeys(read)}
assert page.count("__DATA__") == 1 and page.count("__SOURCES__") == 1
page = page.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
page = page.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(page.encode("utf-8"))

with open(HERE / "numbers_trace.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("key\tshown\tfile\tline\ttext read\n")
    for key, f_, line, raw in TRACE:
        fh.write(f"{key}\t{D[key]['s']}\t{f_}\t{line or 'json'}\t{raw}\n")

# ============================================================= the markdown mirror
def plain(s):
    s = re.sub(r"\{\{([^{}]+)\}\}", lambda m: fill(*(m.group(1).split("|") + [None])[:2]), s)
    s = re.sub(r"\[\[([^\[\]]+)\]\]", r"\1", s)
    s = s.replace('<span id="nLines"></span>', str(len(BOARD))).replace('<span class="sec">', "").replace("</span>(", ": (")
    s = re.sub(r"<aside.*?</aside>", "", s, flags=re.S)
    s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"\s+", " ", html.unescape(s)).strip()


def board_text(t):
    return plain(re.sub(r'\{([^{}]+)\}', lambda m: '{{' + m.group(1) + '}}', t))


def chart_md(cid):
    c = CH[cid]
    out = [f"*Figure: {c['title']}.* {c.get('cap', '')}", ""]
    if c["kind"] == "pairs":
        out += ["| measure | pilot | full recipe |", "|---|---|---|"]
        out += [f"| {p['lab']} | {fill(p['a'], 'vse')} | {fill(p['b'], 'vse')} |" for p in c["panels"]]
    elif c["kind"] == "slope":
        out += ["| lead | pilot gain / bar | full-recipe gain / bar |", "|---|---|---|"]
        out += [f"| {r['lab']} | {r['sign'] * D[r['a']]['v'] / D[r['a']]['h']:.2f} | {r['sign'] * D[r['b']]['v'] / D[r['b']]['h']:.2f} |"
                for r in c["rows"]]
    elif c["kind"] == "ratio":
        out += ["| measure | effect | resolution | effect / resolution |", "|---|---|---|---|"]
        out += [f"| {r['lab']} | {fill(r['num'])} | {fill(r['den'])} | {abs(D[r['num']]['v']) / D[r['den']]['v']:.2f} |" for r in c["rows"]]
    else:
        out += ["| row | value | standard error or interval |", "|---|---|---|"]
        for r in c["rows"]:
            d = D[r["k"]]
            ivl = (("± " if d.get("two") else "") + d["es"] if d["es"] else None) or d.get("ci") or (f"{fill(r['lo'])} to {fill(r['hi'])}" if r.get("lo") else "")
            out.append(f"| {r['lab']} | {d['s']}{' of ' + str(d['ch']) + ' channels' if d.get('ch') else ''} | {ivl} |")
    return "\n".join(out)


secs = re.findall(r'<section class="slide[^"]*">(.*?)</section>', re.sub(r"<!--.*?-->", "", src, flags=re.S), flags=re.S)
md = ["# A day of parallel exploration on miniCANDI (markdown mirror of the deck)", "",
      f"This file is written by `build_deck.py` from `deck_src.html` and the record files; do not edit it by hand. "
      f"The deck is `index.html` in this folder ({len(secs)} slides). Open it from disk. It is not published as an artifact. "
      f"Rebuild with `python build_deck.py`; check with `crux deck --verify index.html --strict` and `crux deck --lint index.html`. "
      f"Every number is read from a record file in the results folder of the session; `numbers_trace.tsv` gives the file and line of each. "
      f"All numbers are Solar exploration numbers on chr21 validation targets. They are not board positions. "
      f"A bracket after a difference is one standard error. A value after ± is twice the larger standard error, as its record wrote it. "
      f"==All prose in this mirror and on the slides was drafted by the agent, not by the PI.==", "",
      "## Decisions made while drafting", "",
      "1. **Arc.** The paper arc was used: motivation, method, results, discussion. One results slide covers one line of work, or one test stage of it.",
      "2. **Numbers.** No `deck_numbers.json` was written. The build reads each number from its record by a pattern that must match exactly once, or from a JSON key.",
      "3. **Standard error shown.** Where a record gives two standard errors (over targets and over seeds), the deck shows the larger one.",
      "4. **Scoreboard readings.** Each line of work has one of four readings: null, marginal, knowledge gained, or pilot lead that failed at the full recipe. The reading follows the verdict in the record of that line.",
      "5. **Cost.** The cost slide shows only GPU-hours that a record states. The other lines recorded jobs or hours of wall time.",
      "6. **Not published.** The deck is a local file. Publishing is the PI's decision.", ""]
for i, s in enumerate(secs, 1):
    kick = re.search(r'<div class="kicker">(.*?)</div>', s, flags=re.S)
    head = re.search(r"<h[12]>(.*?)</h[12]>", s, flags=re.S)
    md += [f"## {i}. {plain(re.sub(r'(<span class=.sec.>[^<]*)</span>', lambda m: m.group(1) + ': ', kick.group(1))) if kick else ''}", ""]
    if head:
        md += [f"**{plain(head.group(1))}**", ""]
    for m in re.finditer(r'<p class="(?:sub|lead|note)">(.*?)</p>|<li>(.*?)</li>|<div class="card"[^>]*>(.*?)</div>\s*(?=<div class="card"|</div>)|id="(fig[A-Za-z0-9]+)"', s, flags=re.S):
        if m.group(4):
            if m.group(4) in CH:
                md += [chart_md(m.group(4)), ""]
            elif m.group(4).startswith("figBoard"):
                md += ["| line of work | reading | in one sentence |", "|---|---|---|"]
                names = {"null": "null", "know": "knowledge gained", "marg": "marginal", "died": "pilot lead that failed at the full recipe"}
                md += [f"| {a} | {names[v]} | {board_text(t)} |" for a, v, t in BOARD] + [""]
            elif m.group(4) == "figRecords":
                md += ["| line of work | branch | record, in the results folder of the session |", "|---|---|---|"]
                md += [f"| {a} | `{b}` | `{c}` |" for a, b, c in RECORDS] + [""]
            else:
                md += ["*Schematic (see the deck).*", ""]
        else:
            txt = plain((m.group(1) or m.group(2) or m.group(3)).replace("</div><p>", ": </div><p>"))
            md += [("- " if m.group(2) or m.group(3) else "") + txt, ""]
    notes = re.search(r'<aside class="notes">(.*?)</aside>', s, flags=re.S)
    if notes:
        md += ["Speaker notes: " + plain(re.sub(r"</?aside[^>]*>", "", notes.group(0))), ""]
(HERE / "DECK.md").write_bytes("\n".join(md).encode("utf-8"))
print(f"wrote index.html ({len(secs)} slides, {len(D)} numbers, {len(sources)} source files), DECK.md, numbers_trace.tsv")
