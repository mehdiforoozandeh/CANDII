"""Render the JSON of `realism_figs.py` into two SVG figures, with the Python standard library only.

    python3 tools/t412/realism_figs_svg.py figs.json <out dir>

Writes `<out dir>/fig1_tracks.svg` (tracks in one chr21 region per assay) and
`<out dir>/fig2_realism.svg` (realism checks 1-3 for the same synthetic tracks, same colors).
Track colors follow the role of the track (library and view); version 4 is drawn lighter or
dashed, version 5 solid.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

W = 2400
ROLE_COLORS = {"A typical": "#1f77b4", "A other setup": "#17becf", "C typical": "#2ca02c",
               "C other setup": "#bcbd22", "B typical": "#9467bd", "D lowest depth": "#d62728"}
REAL = "#777777"
FONT = "font-family='Helvetica,Arial,sans-serif'"


def esc(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=14, anchor="start", color="#222", weight="normal", rot=None) -> str:
    t = f" transform='rotate({rot} {x:.1f} {y:.1f})'" if rot else ""
    return (f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' text-anchor='{anchor}' "
            f"fill='{color}' font-weight='{weight}'{t}>{esc(s)}</text>")


def line(x1, y1, x2, y2, color="#999", w=1, dash=None) -> str:
    d = f" stroke-dasharray='{dash}'" if dash else ""
    return (f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{color}' "
            f"stroke-width='{w}'{d}/>")


def rect(x, y, w, h, fill, op=1.0, stroke="none") -> str:
    return (f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' fill='{fill}' "
            f"fill-opacity='{op}' stroke='{stroke}'/>")


def poly(pts, color, w=1.5, dash=None, fill="none", op=1.0) -> str:
    d = f" stroke-dasharray='{dash}'" if dash else ""
    p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    tag = "polygon" if fill != "none" else "polyline"
    stroke = "none" if fill != "none" else color
    return (f"<{tag} points='{p}' fill='{fill}' fill-opacity='{op}' stroke='{stroke}' "
            f"stroke-width='{w}'{d}/>")


def dot(x, y, color, r=5, hollow=False) -> str:
    if hollow:
        return (f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{r}' fill='white' stroke='{color}' "
                f"stroke-width='2'/>")
    return f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{r}' fill='{color}'/>"


def area(vals, x0, y0, w, h, vmax, color, op) -> str:
    """Filled area of log1p values; None breaks the area."""
    n = len(vals)
    out, seg = [], []

    def flush():
        if seg:
            pts = [(seg[0][0], y0 + h)] + seg + [(seg[-1][0], y0 + h)]
            out.append(poly(pts, color, fill=color, op=op))
    for i, v in enumerate(vals):
        if v is None:
            flush()
            seg = []
            continue
        x = x0 + w * (i + 0.5) / n
        y = y0 + h - h * min(math.log1p(max(v, 0.0)) / vmax, 1.0)
        seg.append((x, y))
    flush()
    return "".join(out)


def color_of(t) -> str:
    return ROLE_COLORS.get(t["role"], "#444")


def is_v4(t) -> bool:
    return t["version"].lower().startswith("v4")


def nice(v) -> str:
    return f"{v:.3g}" if abs(v) > 1e-9 else "0"


def nice_ticks(lo, hi, n=5) -> list:
    """Round tick values (1, 2, 2.5 or 5 x 10^k steps) inside [lo, hi]."""
    raw = (hi - lo) / max(n, 1) or 1.0
    e = 10 ** math.floor(math.log10(raw))
    step = next(m * e for m in (1, 2, 2.5, 5, 10) if m * e >= raw)
    v = math.ceil(lo / step - 1e-9) * step
    out = []
    while v <= hi + 1e-9:
        out.append(round(v, 10))
        v += step
    return out


# ----------------------------------------------------------------------------- figure 1

def fig1(D) -> str:
    left, gap, lw, rw = 40, 40, 1500, 0
    rw = W - left - gap - lw - 40
    row_h, plot_h = 74, 52
    body, y = [], 70
    body.append(text(W / 2, 36, f"Figure 1. Synthetic vs real tracks on {D['chrom']}: "
                     "Average (eta), one real training track, and synthetic tracks of version 4 "
                     "and version 5", 24, "middle", weight="bold"))
    for a, B in D["assays"].items():
        rs, re_ = B["region_bp"]
        zs, ze = B["zoom_bp"]
        tracks = sorted(B["synthetic"], key=lambda t: (list(ROLE_COLORS).index(t["role"])
                                                        if t["role"] in ROLE_COLORS else 99,
                                                        t["version"]))
        cpm_rows = [B["real_ref"]] + tracks
        vmax_c = max(math.log1p(v) for t in cpm_rows for v in t["coarse"] if v is not None)
        vmax_z = max(math.log1p(v) for t in cpm_rows for v in t["zoom"] if v is not None)
        emax_c = max(math.log1p(v) for v in B["eta"]["coarse"] if v is not None)
        emax_z = max(math.log1p(v) for v in B["eta"]["zoom"] if v is not None)
        body.append(rect(0, y - 6, W, 44, "#eef2f7"))
        body.append(text(left, y + 24, f"{a}   {D['chrom']}:{rs:,}-{re_:,} (200 kb, "
                         f"{D['coarse_bp']} bp means)   |   zoom {D['chrom']}:{zs:,}-{ze:,} "
                         f"(20 kb, 25 bp bins)   |   y = log1p(CPM), one scale for all CPM rows "
                         f"of a column (max {math.expm1(vmax_c):.1f} / {math.expm1(vmax_z):.1f} "
                         f"CPM); eta row has its own scale", 18, weight="bold"))
        y += 50
        rows = [("eta", B["eta"], "#222222", 0.85, emax_c, emax_z,
                 "Average (eta = Average / chr21 mean; fold enrichment, fold-free Average), "
                 f"max {math.expm1(emax_c):.1f} / {math.expm1(emax_z):.1f}")]
        rows.append(("real", B["real_ref"], REAL, 0.9, vmax_c, vmax_z, B["real_ref"]["label"]))
        for t in tracks:
            rows.append(("syn", t, color_of(t), 0.55 if is_v4(t) else 0.95, vmax_c, vmax_z,
                         t["label"]))
        for kind, t, col, op, mc, mz, lab in rows:
            body.append(text(left, y + 14, lab, 14, color="#111" if kind != "syn" else col,
                             weight="bold" if kind != "syn" else "normal"))
            py = y + 18
            body.append(rect(left, py, lw, plot_h, "#fafafa", stroke="#ddd"))
            body.append(rect(left + gap + lw, py, rw, plot_h, "#fafafa", stroke="#ddd"))
            fz0 = (zs - rs) / (re_ - rs)
            fz1 = (ze - rs) / (re_ - rs)
            body.append(rect(left + lw * fz0, py, lw * (fz1 - fz0), plot_h, "#ffe9a8", 0.5))
            body.append(area(t["coarse"], left, py, lw, plot_h, mc, col, op))
            body.append(area(t["zoom"], left + gap + lw, py, rw, plot_h, mz, col, op))
            y += row_h
        # x axes
        for x0, w_, a0, a1 in ((left, lw, rs, re_), (left + gap + lw, rw, zs, ze)):
            for k in range(6):
                xx = x0 + w_ * k / 5
                anc = "start" if k == 0 else "end" if k == 5 else "middle"
                body.append(line(xx, y - 4, xx, y + 4, "#444"))
                body.append(text(xx, y + 20, f"{(a0 + (a1 - a0) * k / 5) / 1e6:.3f} Mb", 13,
                                 anc))
        y += 50
    body.append(text(left, y + 4, "Rows sorted by role: A = library with a view-0 (typical) "
                     "and a view-1 (other setup) track; C = second such library; B = third "
                     "library, view 0; D = lowest-depth remaining track of version 5 (same row "
                     "in version 4). Paler fill = version 4, solid = version 5. Yellow band = "
                     "zoom window.", 15))
    y += 30
    h = int(y + 10)
    return (f"<svg xmlns='http://www.w3.org/2000/svg' width='{W}' height='{h}' "
            f"viewBox='0 0 {W} {h}' {FONT}>" + rect(0, 0, W, h, "white") + "".join(body)
            + "</svg>")


# ----------------------------------------------------------------------------- figure 2

class Ax:
    def __init__(self, x, y, w, h, x0, x1, y0, y1, logx=False):
        self.x, self.y, self.w, self.h = x, y, w, h
        self.logx = logx
        self.x0, self.x1 = (math.log10(x0), math.log10(x1)) if logx else (x0, x1)
        self.y0, self.y1 = y0, y1

    def px(self, v):
        v = math.log10(v) if self.logx else v
        return self.x + self.w * (v - self.x0) / ((self.x1 - self.x0) or 1)

    def py(self, v):
        return self.y + self.h - self.h * (v - self.y0) / ((self.y1 - self.y0) or 1)

    def frame(self, title, xl, yl, yticks=5) -> str:
        o = [rect(self.x, self.y, self.w, self.h, "white", stroke="#999"),
             text(self.x + self.w / 2, self.y - 10, title, 16, "middle", weight="bold"),
             text(self.x + self.w / 2, self.y + self.h + 40, xl, 14, "middle"),
             text(self.x - 52, self.y + self.h / 2, yl, 14, "middle", rot=-90)]
        for v in nice_ticks(self.y0, self.y1, yticks):
            yy = self.py(v)
            o.append(line(self.x - 4, yy, self.x, yy, "#444"))
            o.append(line(self.x, yy, self.x + self.w, yy, "#eee"))
            o.append(text(self.x - 7, yy + 4, nice(v), 12, "end"))
        return "".join(o)


def _rng(vals, pad=0.08):
    v = [x for x in vals if x is not None]
    lo, hi = min(v), max(v)
    d = (hi - lo) or abs(hi) or 1.0
    return lo - pad * d, hi + pad * d


def cdf_panel(ax_xy, C, tracks, title) -> str:
    x, y, w, h = ax_xy
    g = C["grid"]
    pos = [i for i, v in enumerate(g) if v > 0]
    ax = Ax(x, y, w, h, g[pos[0]], g[pos[-1]], 0, 1, logx=True)
    o = [ax.frame(title, "CPM per bin (log scale)", "cumulative fraction")]
    e0, e1 = int(math.floor(ax.x0)), int(math.ceil(ax.x1))
    for e in range(e0, e1 + 1):
        if ax.x0 <= e <= ax.x1:
            xx = ax.px(10 ** e)
            o.append(line(xx, y + h, xx, y + h + 5, "#444"))
            o.append(text(xx, y + h + 20, f"1e{e}", 12, "middle"))
    for cdf in C["real"]:
        o.append(poly([(ax.px(g[i]), ax.py(cdf[i])) for i in pos], REAL, 1.2))
    for t, cdf in zip(tracks, C["syn"]):
        o.append(poly([(ax.px(g[i]), ax.py(cdf[i])) for i in pos], color_of(t), 2.2,
                      "8,5" if is_v4(t) else None))
    # KS strip below
    sy = y + h + 62
    lo, hi = 0.0, max([v for v in C["ks_syn_median"] + C["ks_real_p"] if v is not None] + [0.1])
    hi = hi * 1.1
    s = Ax(x, sy, w, 70, lo, hi, 0, 1)
    p10, p50, p90 = C["ks_real_p"]
    o.append(rect(x, sy, w, 70, "white", stroke="#999"))
    o.append(rect(s.px(p10), sy, s.px(p90) - s.px(p10), 70, REAL, 0.25))
    o.append(line(s.px(p50), sy, s.px(p50), sy + 70, REAL, 2))
    for i, (t, v) in enumerate(zip(tracks, C["ks_syn_median"])):
        if v is not None:
            o.append(dot(s.px(v), sy + 12 + 46 * (1 if is_v4(t) else 0)
                         + 4 * (i % 6) - 10 * (1 if is_v4(t) else 0), color_of(t), 6, is_v4(t)))
    for v in nice_ticks(lo, hi, 5):
        o.append(text(s.px(v), sy + 88, nice(v), 12, "middle"))
    o.append(text(x + w / 2, sy + 106, "KS(syn, real), median over real tracks; one dot per",
                  13, "middle"))
    o.append(text(x + w / 2, sy + 122, "synthetic track. Gray: real-vs-real KS 10-90 %, "
                  "line = median", 13, "middle"))
    o.append(text(x + 4, sy + 14, "v5", 12, color="#444"))
    o.append(text(x + 4, sy + 62, "v4", 12, color="#444"))
    return "".join(o)


def acf_panel(ax_xy, C2, tracks) -> str:
    x, y, w, h = ax_xy
    lags = [k for k in C2 if k.startswith("acf_")]
    vals = [v for k in lags for v in C2[k]["real"] + C2[k]["syn"] if v is not None]
    lo, hi = _rng(vals)
    ax = Ax(x, y, w, h, 0, len(lags) - 1, lo, hi)
    o = [ax.frame("Check 2: autocorrelation of log1p CPM", "lag", "autocorrelation")]
    band = [(ax.px(i), ax.py(C2[k]["real_p"][2])) for i, k in enumerate(lags)]
    band += [(ax.px(i), ax.py(C2[k]["real_p"][0])) for i, k in reversed(list(enumerate(lags)))]
    o.append(poly(band, REAL, fill=REAL, op=0.25))
    o.append(poly([(ax.px(i), ax.py(C2[k]["real_p"][1])) for i, k in enumerate(lags)], REAL, 2,
                  "3,3"))
    for i, k in enumerate(lags):
        o.append(text(ax.px(i), y + h + 20, k[4:], 13, "middle"))
    for j, t in enumerate(tracks):
        pts = [(ax.px(i), ax.py(C2[k]["syn"][j])) for i, k in enumerate(lags)
               if C2[k]["syn"][j] is not None]
        o.append(poly(pts, color_of(t), 2.2, "8,5" if is_v4(t) else None))
        o.extend(dot(px, py, color_of(t), 4, is_v4(t)) for px, py in pts)
    return "".join(o)


def dot_panel(ax_xy, title, real, real_p, syn, tracks, yl, real_label="real") -> str:
    """Columns: real (gray points, band 10-90 %), v4, v5 (one dot per synthetic track)."""
    x, y, w, h = ax_xy
    vals = [v for v in real + syn + real_p if v is not None]
    lo, hi = _rng(vals)
    ax = Ax(x, y, w, h, 0, 3, lo, hi)
    o = [ax.frame(title, "", yl)]
    o.append(rect(x, ax.py(real_p[2]), w, ax.py(real_p[0]) - ax.py(real_p[2]), REAL, 0.2))
    o.append(line(x, ax.py(real_p[1]), x + w, ax.py(real_p[1]), REAL, 1.5, "4,3"))
    for i, v in enumerate(real):
        if v is not None:
            o.append(dot(ax.px(0.5) + ((i * 37) % 21 - 10) * w / 160, ax.py(v), REAL, 3))
    for col, name in ((1.5, "v4"), (2.5, "v5")):
        o.append(text(ax.px(col), y + h + 20, name, 13, "middle"))
        sub = [(t, v) for t, v in zip(tracks, syn) if (name == "v4") == is_v4(t)]
        for i, (t, v) in enumerate(sub):
            if v is not None:
                o.append(dot(ax.px(col) + (i - (len(sub) - 1) / 2) * w / 30, ax.py(v),
                             color_of(t), 6, is_v4(t)))
    o.append(text(ax.px(0.5), y + h + 20, real_label, 13, "middle"))
    return "".join(o)


def fig2(D) -> str:
    body = [text(W / 2, 36, "Figure 2. Realism checks on " + D["chrom"] + " for the synthetic "
                 "tracks of Figure 1 (same colors); gray = real training tracks", 24, "middle",
                 weight="bold")]
    y = 80
    block_h = 640
    for a, B in D["assays"].items():
        tracks = B["synthetic"]
        body.append(rect(0, y - 6, W, 40, "#eef2f7"))
        body.append(text(40, y + 22, f"{a}: {len(tracks)} synthetic tracks, {B['n_real']} real "
                         f"tracks ({B['n_real_cells_train']} training cells)", 19,
                         weight="bold"))
        py, ph = y + 80, 330
        x = 100
        body.append(cdf_panel((x, py, 400, ph), B["check1"]["25bp"], tracks,
                              "Check 1: CDF of CPM, 25 bp bins"))
        x += 480
        body.append(cdf_panel((x, py, 400, ph), B["check1"]["1kb"], tracks,
                              "Check 1: CDF of CPM, 1 kb bins"))
        x += 480
        body.append(acf_panel((x, py, 380, ph), B["check2"], tracks))
        x += 450
        C2 = B["check2"]
        for k, yl in (("top1_share", "share of counts in top 1 % bins"),
                      ("gc_slope", "slope of log CPM vs GC"),
                      ("map_slope", "slope of log CPM vs map stratum")):
            body.append(dot_panel((x, py, 150, ph), "Check 2: " + k, C2[k]["real"], C2[k]["real_p"],
                                  C2[k]["syn"], tracks, yl))
            x += 225
        C3 = B["check3"]
        body.append(dot_panel((x, py, 150, ph), "Check 3: Pearson", C3["real_real"],
                              C3["real_p"], C3["syn_median"], tracks,
                              "Pearson log1p CPM, 1 kb", "real pairs"))
        y += block_h
    # legend
    lx, ly = 100, y
    body.append(text(lx, ly, "Legend:", 16, weight="bold"))
    lx += 80
    for role, col in ROLE_COLORS.items():
        body.append(line(lx, ly - 5, lx + 40, ly - 5, col, 3))
        body.append(text(lx + 48, ly, role, 15))
        lx += 200
    body.append(line(lx, ly - 5, lx + 40, ly - 5, "#444", 3, "8,5"))
    body.append(dot(lx + 20, ly - 5, "#444", 5, True))
    body.append(text(lx + 48, ly, "version 4 (dashed / hollow)", 15))
    lx += 250
    body.append(line(lx, ly - 5, lx + 40, ly - 5, "#444", 3))
    body.append(text(lx + 48, ly, "version 5 (solid)", 15))
    ly += 30
    body.append(text(100, ly, "Gray thin lines and points = real tracks; gray band = real 10-90 "
                     "% range (dashed line: median). Check 2 small panels and check 3: one dot "
                     "per synthetic track (check 3: median Pearson against the real tracks; "
                     "gray points: real-vs-real pairs of different cells).", 15))
    h = int(ly + 30)
    return (f"<svg xmlns='http://www.w3.org/2000/svg' width='{W}' height='{h}' "
            f"viewBox='0 0 {W} {h}' {FONT}>" + rect(0, 0, W, h, "white") + "".join(body)
            + "</svg>")


def main(argv) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 2
    D = json.loads(Path(argv[1]).read_text(encoding="utf-8"))
    out = Path(argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for name, fn in (("fig1_tracks.svg", fig1), ("fig2_realism.svg", fig2)):
        p = out / name
        p.write_text(fn(D), encoding="utf-8")
        print(f"wrote {p}: {p.stat().st_size} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
