"""Draw the Epi4D data matrix from the three-source split tables.

The figure is the Epi4D equivalent of Figure 4 of the ENCODE Imputation Challenge paper
(Genome Biology 2023, 24:79): assays as rows, units as columns, one filled cell per
(unit, assay) that holds data, colored by split, with marginal bars of the number of
measurements per assay (right) and per unit (top). Epi4D adds the measurement axis, so
each cell is divided into three stripes, one per split, and the shade of a stripe gives
the number of measurements kept after the cap (1, 2 or 3).

Reads (in the repository):
  ../evidence/tables/data_matrix.tsv.gz      one row per (unit, assay, split)
  ../evidence/tables/data_matrix_units.tsv   one row per unit
  ../evidence/tables/R6_headline.tsv         the totals the marginals must equal
  ../evidence/tables/R6_per_assay.tsv
Writes:
  data/matrix_panels.json   the two slide panels (SVG) and their counts, for build_deck.py
  data_matrix.html          the standalone figure with every column; build.sh renders it
                            to ../Epi4D_data_matrix.pdf and ../Epi4D_data_matrix.png

The build fails when a marginal total differs from the headline table.

    python build_matrix.py
"""
import csv, gzip, html, json, math, pathlib
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
TAB = HERE.parent / "evidence" / "tables"
BANDS = ["train", "validation", "test"]
BC = {"train": "#3f7d7a", "validation": "#c98a2b", "test": "#b5462e"}
SRCC = {"ENCODE": "#4a6fa5", "EpiATLAS": "#8a6fb0", "ChIP-Atlas": "#6b8f3a"}
INK, MUT, HAIR, PAPER = "#1a1a1a", "#77736c", "#e6e3dd", "#faf9f7"
SHADE = {1: 0.36, 2: 0.66, 3: 1.0}           # the three shade steps: 1, 2, 3 measurements
GROUPS = {"A": "ENCODE + EpiATLAS", "B": "ChIP-Atlas"}
UNIT = {"A": ("cell type", "cell types"), "B": ("cell state", "cell states")}
FONT = '-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif'


def n(v):
    return f"{v:,}"


def mix(color, t):
    """The color mixed with white: t = 1 is the full color."""
    c = [int(color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 + (v - 255) * t):02x}" for v in c)


def f(v):
    return f"{v:.2f}".rstrip("0").rstrip(".")


# ---- read ---------------------------------------------------------------------------
with open(TAB / "data_matrix_units.tsv", encoding="utf-8", newline="") as fh:
    units = list(csv.DictReader(fh, delimiter="\t"))
with gzip.open(TAB / "data_matrix.tsv.gz", "rt", encoding="utf-8", newline="") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
cells = defaultdict(dict)                       # unit -> {(assay, split): n}
for r in rows:
    k = int(r["n_measurements"])
    assert k in (1, 2, 3) and (r["assay"], r["split"]) not in cells[r["unit_id"]]
    cells[r["unit_id"]][(r["assay"], r["split"])] = k
group = {u["unit_id"]: u["source_group"] for u in units}
assert set(cells) == set(group)

# ---- rows: the assays, sorted by total over the three sources ------------------------
atot = defaultdict(int)
for r in rows:
    atot[r["assay"]] += int(r["n_measurements"])
ASSAYS = sorted(atot, key=lambda a: (-atot[a], a))
assert len(ASSAYS) == 16 and "control" in ASSAYS

# ---- columns: the units of each panel, sorted by total measurements ------------------
P = {}
for key, g in GROUPS.items():
    us = [u for u in units if u["source_group"] == g]
    for u in us:
        u["total"] = sum(cells[u["unit_id"]].values())
        u["by"] = {b: sum(v for (a, s), v in cells[u["unit_id"]].items() if s == b) for b in BANDS}
        assert u["total"] == int(u["n_measurements"])
    us.sort(key=lambda u: (-u["total"], u["unit_id"]))
    P[key] = {"units": us,
              "assay": {a: {b: sum(cells[u["unit_id"]].get((a, b), 0) for u in us) for b in BANDS}
                        for a in ASSAYS},
              "by": {b: sum(u["by"][b] for u in us) for b in BANDS},
              "n_units": {b: sum(1 for u in us if u["by"][b]) for b in BANDS}}

# ---- the marginal totals must equal the headline table -------------------------------
with open(TAB / "R6_headline.tsv", encoding="utf-8", newline="") as fh:
    head = {(r["split"], r["source"]): r for r in csv.DictReader(fh, delimiter="\t")}
with open(TAB / "R6_per_assay.tsv", encoding="utf-8", newline="") as fh:
    per = {r["assay"]: r for r in csv.DictReader(fh, delimiter="\t")}
for b in BANDS:
    assert P["A"]["by"][b] == int(head[(b, "ENCODE + EpiATLAS")]["measurements"]), b
    assert P["B"]["by"][b] == int(head[(b, "ChIP-Atlas")]["measurements"]), b
    assert P["A"]["by"][b] + P["B"]["by"][b] == int(head[(b, "all three")]["measurements"])
    assert P["A"]["n_units"][b] == int(head[(b, "ENCODE + EpiATLAS")]["cell_types_encode_epiatlas"])
    assert P["B"]["n_units"][b] == int(head[(b, "ChIP-Atlas")]["cell_states_chipatlas"])
    for a in ASSAYS:
        assert P["A"]["assay"][a][b] == int(per[a][f"{b}_ENCODE"]) + int(per[a][f"{b}_EpiATLAS"]), (a, b)
        assert P["B"]["assay"][a][b] == int(per[a][f"{b}_ChIP-Atlas"]), (a, b)
        assert P["A"]["assay"][a][b] + P["B"]["assay"][a][b] == int(per[a][f"{b}_total"])
TOTAL = sum(P[k]["by"][b] for k in P for b in BANDS)
assert len(rows) == 11745 and len(P["A"]["units"]) == 324 and len(P["B"]["units"]) == 1964


# ---- drawing ------------------------------------------------------------------------
def T(x, y, s, size, anchor="start", fill=INK, weight=400, extra=""):
    return (f'<text x="{f(x)}" y="{f(y)}" font-size="{f(size)}" font-weight="{weight}" '
            f'text-anchor="{anchor}" fill="{fill}" {extra}>{html.escape(str(s))}</text>')


def R(x, y, w, h, fill, extra=""):
    return f'<rect x="{f(x)}" y="{f(y)}" width="{f(w)}" height="{f(h)}" fill="{fill}" {extra}/>'


def stripes(x, y, w, rh, vals, shares=False):
    """One cell: three horizontal stripes, train on top, then validation, then test.
    vals[split] is the number of measurements (1 to 3), or a share in a compressed column.
    A split with no measurement is not drawn, so the white of the matrix shows."""
    pad = max(1.0, rh * 0.09)
    sh = (rh - 2 * pad) / 3
    o = ""
    for i, b in enumerate(BANDS):
        v = vals.get(b, 0)
        if not v:
            continue
        if shares:
            o += R(x, y + pad + i * sh, w, sh, BC[b], f'opacity="{f(max(0.10, v))}"')
        else:
            o += R(x, y + pad + i * sh, w, sh, mix(BC[b], SHADE[v]))
    return o


def columns(us, detail, nbins):
    """The first `detail` units, one per column; the others in `nbins` compressed columns."""
    cols = [{"kind": "unit", "u": u} for u in us[:detail]]
    rest = us[detail:]
    if rest:
        size = math.ceil(len(rest) / nbins)
        for i in range(0, len(rest), size):
            cols.append({"kind": "bin", "us": rest[i:i + size]})
        return cols, size
    return cols, 0


def block(cols, x0, y0, cw, bw, gap, rh, fs, ymax, top_h, axis_label, right=None, names=False,
          labels=True):
    """One matrix block. Returns (svg, x of the right edge, y of the bottom edge).
    cols: unit and bin columns; cw, bw: their widths; gap: the space between the two kinds.
    The top marginal is drawn above y0, the two strips just above the matrix."""
    strip, tick = fs * 0.55, fs * 0.32
    ym = y0 + strip + tick + fs * 0.35                 # top of the matrix
    H = rh * len(ASSAYS)
    nu = sum(1 for c in cols if c["kind"] == "unit")
    nb = len(cols) - nu
    xr = x0 + nu * cw + (gap + nb * bw if nb else 0)
    o = R(x0, ym, nu * cw, H, "#fff", f'stroke="{HAIR}" stroke-width="{f(fs * 0.07)}"')
    if nb:
        o += R(x0 + nu * cw + gap, ym, nb * bw, H, "#fff", f'stroke="{HAIR}" stroke-width="{f(fs * 0.07)}"')
    for i, a in enumerate(ASSAYS):
        if labels:
            o += T(x0 - fs * 0.6, ym + i * rh + rh / 2 + fs * 0.36, a, fs, "end", INK, 600)
        if i:
            for xa, xb in ((x0, x0 + nu * cw), (x0 + nu * cw + gap, xr)) if nb else ((x0, xr),):
                o += f'<line x1="{f(xa)}" y1="{f(ym + i * rh)}" x2="{f(xb)}" y2="{f(ym + i * rh)}" stroke="{HAIR}" stroke-width="{f(fs * 0.05)}"/>'
    # the top marginal: its axis
    yb = y0 - fs * 0.3
    for v in (0, ymax / 2, ymax):
        yy = yb - top_h * v / ymax
        o += f'<line x1="{f(x0)}" y1="{f(yy)}" x2="{f(xr)}" y2="{f(yy)}" stroke="#ececea" stroke-width="{f(fs * 0.06)}"/>'
        if labels:
            o += T(x0 - fs * 0.6, yy + fs * 0.3, f(v), fs * 0.85, "end", MUT)
    if labels:
        o += T(x0 - fs * 2.6, yb - top_h / 2, axis_label, fs * 0.85, "middle", MUT, 400,
               f'transform="rotate(-90 {f(x0 - fs * 2.6)} {f(yb - top_h / 2)})"')
    x = x0
    for c in cols:
        if c["kind"] == "unit":
            u, w = c["u"], cw
            g = min(1.2, w * 0.16)
            by = u["by"]
            src = u["sources"].split("+")
            for j, s in enumerate(src):
                o += R(x + g / 2, y0 + j * strip / len(src), w - g, strip / len(src), SRCC[s])
            if u["exact_name_match"]:
                o += R(x + g / 2, y0 + strip + fs * 0.12, w - g, tick, INK)
            cell = cells[u["unit_id"]]
            for i, a in enumerate(ASSAYS):
                vals = {b: cell[(a, b)] for b in BANDS if (a, b) in cell}
                if vals:
                    o += stripes(x + g / 2, ym + i * rh, w - g, rh, vals)
            if names:
                nm = u["unit_name"] if len(u["unit_name"]) <= 34 else u["unit_name"][:33] + "…"
                o += T(x + w / 2 + fs * 0.11, ym + H + fs * 0.3, nm, min(fs * 0.36, w * 0.8), "end", "#3a3a3a", 400,
                       f'transform="rotate(-90 {f(x + w / 2 + fs * 0.11)} {f(ym + H + fs * 0.3)})"')
        else:
            us, w = c["us"], bw
            if x < x0 + nu * cw + gap:
                x = x0 + nu * cw + gap
            g = min(0.8, w * 0.14)
            by = {b: sum(u["by"][b] for u in us) / len(us) for b in BANDS}
            share = len([u for u in us if u["exact_name_match"]]) / len(us)
            o += R(x + g / 2, y0, w - g, strip, SRCC[us[0]["sources"].split("+")[0]] if len({u["sources"] for u in us}) == 1 else "#8d8f98")
            if share:
                o += R(x + g / 2, y0 + strip + fs * 0.12, w - g, tick, INK, f'opacity="{f(max(0.12, share))}"')
            for i, a in enumerate(ASSAYS):
                vals = {b: sum(1 for u in us if (a, b) in cells[u["unit_id"]]) / len(us) for b in BANDS}
                o += stripes(x + g / 2, ym + i * rh, w - g, rh, vals, shares=True)
        yy = yb
        for b in BANDS:
            h = top_h * by[b] / ymax
            if h:
                o += R(x + g / 2, yy - h, w - g, h, BC[b])
                yy -= h
        x += w
    if right:                                              # per-assay bars, stacked by split
        tot, mx, wr, title = right
        xb = xr + fs * 0.9
        o += ML(xb, ym - fs * 2.3, title, fs * 0.85, MUT)
        for i, a in enumerate(ASSAYS):
            xx = xb
            for b in BANDS:
                w = wr * tot[a][b] / mx
                o += R(xx, ym + i * rh + rh * 0.16, w, rh * 0.68, BC[b])
                xx += w
            o += T(xx + fs * 0.35, ym + i * rh + rh / 2 + fs * 0.34, n(sum(tot[a].values())), fs * 0.92, "start", INK, 600)
    return o, xr, ym + H


def ML(x, y, lines, size, fill=INK, weight=400, lh=1.25):
    return "".join(T(x, y + i * size * lh, l, size, "start", fill, weight) for i, l in enumerate(lines))


def legend(x, y, fs, bins=None, gaps=(27.5, 23.0, 27.0)):
    """The legend. The example cell is drawn by the same function as the matrix cells."""
    o = T(x, y, "How to read one cell", fs, "start", INK, 700)
    ex, ey, ew, eh = x, y + fs * 0.7, fs * 3.4, fs * 3.9
    o += R(ex, ey, ew, eh, "#fff", f'stroke="{MUT}" stroke-width="{f(fs * 0.08)}"')
    o += stripes(ex + fs * 0.12, ey, ew - fs * 0.24, eh, {"train": 3, "validation": 1})
    pad = max(1.0, eh * 0.09)
    sh = (eh - 2 * pad) / 3
    lab = ["top: train (here 3 measurements)", "middle: validation (here 1)",
           "bottom: test (here none: white)"]
    for i, l in enumerate(lab):
        o += T(ex + ew + fs * 0.6, ey + pad + i * sh + sh / 2 + fs * 0.32, l, fs * 0.9, "start", "#2a2a2a")
    x2 = x + fs * gaps[0]
    o += T(x2, y, "Shade: measurements kept", fs, "start", INK, 700)
    for i, b in enumerate(BANDS):
        yy = y + fs * 0.7 + i * fs * 1.3
        o += T(x2, yy + fs * 0.85, b, fs * 0.9, "start", BC[b], 600)
        for k in (1, 2, 3):
            xx = x2 + fs * 5.6 + (k - 1) * fs * 2.3
            o += R(xx, yy, fs * 1.7, fs * 1.05, mix(BC[b], SHADE[k]))
            if i == 2:
                o += T(xx + fs * 0.85, yy + fs * 2.1, k, fs * 0.9, "middle", "#2a2a2a")
    x3 = x2 + fs * gaps[1]
    o += T(x3, y, "Strips above the columns", fs, "start", INK, 700)
    xx = x3
    for s in ("ENCODE", "EpiATLAS", "ChIP-Atlas"):
        o += R(xx, y + fs * 0.75, fs * 1.1, fs * 0.9, SRCC[s]) + T(xx + fs * 1.4, y + fs * 1.55, s, fs * 0.9, "start", "#2a2a2a")
        xx += fs * (2.2 + len(s) * 0.52)
    o += R(x3, y + fs * 2.2, fs * 1.1, fs * 0.45, SRCC["ENCODE"]) + R(x3, y + fs * 2.65, fs * 1.1, fs * 0.45, SRCC["EpiATLAS"])
    o += T(x3 + fs * 1.4, y + fs * 3.0, "both ENCODE and EpiATLAS", fs * 0.9, "start", "#2a2a2a")
    o += R(x3, y + fs * 3.95, fs * 1.1, fs * 0.36, INK)
    o += T(x3 + fs * 1.4, y + fs * 4.45, "black tick: the name equals a unit of the other panel", fs * 0.9, "start", "#2a2a2a")
    if bins:
        x4 = x3 + fs * gaps[2]
        o += T(x4, y, "Compressed columns (right part)", fs, "start", INK, 700)
        o += ML(x4, y + fs * 1.5, bins, fs * 0.9, "#2a2a2a", 400, 1.38)
    return o


def svg(W, H, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {f(W)} {f(H)}" '
            f'preserveAspectRatio="xMidYMid meet" font-family=\'{FONT}\'>{body}</svg>')


# ---- the two slide panels -----------------------------------------------------------
DETAIL, NBINS, CW, BINW_ALL, GAP = 110, 76, 6.0, 228.0, 18.0
panels, stats = {}, {"total": TOTAL, "rows": len(ASSAYS), "detail": DETAIL}
for key in "AB":
    p = P[key]
    cols, size = columns(p["units"], DETAIL, NBINS)
    nb = len(cols) - DETAIL
    fs, rh, x0, top_h = 14.0, 21.5, 104.0, 58.0
    ymax = 10 * math.ceil(p["units"][0]["total"] / 10)
    mx = max(sum(v.values()) for v in p["assay"].values())
    one, many = UNIT[key]
    y0 = 92.0
    o, xr, yb = block(cols, x0, y0, CW, BINW_ALL / nb, GAP, rh, fs, ymax, top_h,
                      "measurements",
                      right=(p["assay"], mx, 92.0, [f"measurements per assay,", f"all {n(len(p['units']))} {many}"]))
    xd = x0 + DETAIL * CW
    o += T(x0, 13, f"The {DETAIL} {many} with the most measurements, one per column", fs, "start", INK, 600)
    o += T(xd + GAP, 13, f"The other {n(len(p['units']) - DETAIL)}:", fs, "start", INK, 600)
    o += T(xd + GAP, 13 + fs * 1.2, f"{size} {many} per column", fs * 0.9, "start", MUT)
    o += T(x0, 13 + fs * 1.2, f"top bars: measurements per {one}, stacked by split (compressed columns: the mean)", fs * 0.9, "start", MUT)
    o += legend(0, yb + 30, 13.0, bins=[f"One column holds {size} {many}.", "The shade is the share of them",
                                         "with a measurement there."], gaps=(23.0, 15.5, 28.0))
    panels[key] = svg(1160, yb + 30 + 13 * 5.4, o)
    stats[key] = {"units": len(p["units"]), "measurements": sum(p["by"].values()), "by": p["by"],
                  "n_units": p["n_units"], "bin_size": size, "rest": len(p["units"]) - DETAIL,
                  "max_per_unit": p["units"][0]["total"], "min_detail": p["units"][DETAIL - 1]["total"],
                  "name_match": sum(1 for u in p["units"] if u["exact_name_match"])}
stats["assay_order"] = ASSAYS
(HERE / "data").mkdir(exist_ok=True)
pj = HERE / "data" / "matrix_panels.json"
pj.write_text(json.dumps({"A": panels["A"], "B": panels["B"], "stats": stats}, sort_keys=True,
                         separators=(",", ":")) + "\n", encoding="utf-8")

# ---- the standalone figure: every column ----------------------------------------------
W, fs, rh, x0 = 4000.0, 26.0, 27.0, 250.0
MW = 3340.0                                               # width of a matrix row
o = R(0, 0, W, 99999, PAPER)
o += T(x0, 78, "The Epi4D data matrix", 58, "start", INK, 700)
o += T(x0, 128, f"{n(len(units))} units by {len(ASSAYS) - 1} assays and the control: {n(TOTAL)} measurements, "
       f"split by date into train ({n(sum(P[k]['by']['train'] for k in P))}), validation "
       f"({n(sum(P[k]['by']['validation'] for k in P))}) and test ({n(sum(P[k]['by']['test'] for k in P))}). "
       "Columns are sorted by the number of measurements; rows by the total over the three sources.", 28, "start", MUT)
o += legend(x0, 196, 25.0)
y = 420.0
for key in "AB":
    p = P[key]
    one, many = UNIT[key]
    us = p["units"]
    per_row = len(us) if key == "A" else math.ceil(len(us) / 3)
    cw = MW / per_row
    top_h = 120.0 if key == "A" else 90.0
    ymax = 10 * math.ceil(us[0]["total"] / 10)
    mx = max(sum(v.values()) for v in p["assay"].values())
    o += T(x0, y, f"({'a' if key == 'A' else 'b'}) {GROUPS[key]}: {n(len(us))} {many}, {n(sum(p['by'].values()))} measurements "
           f"(train {n(p['by']['train'])}, validation {n(p['by']['validation'])}, test {n(p['by']['test'])})", 36, "start", INK, 700)
    sub = ("One column is one cell type (the normalized name). The names are under the columns."
           if key == "A" else
           "One column is one cell state: a (cell-type name, study, condition) triple. "
           f"The {n(len(us))} columns continue over three rows, {per_row} per row.")
    o += T(x0, y + 40, sub, 26, "start", MUT)
    y += 70
    for i in range(0, len(us), per_row):
        part = [{"kind": "unit", "u": u} for u in us[i:i + per_row]]
        first = i == 0
        g, xr, yb = block(part, x0, y + top_h + 20, cw, 0, 0, rh, fs, ymax, top_h, "measurements",
                          right=(p["assay"], mx, 250.0, ["measurements per assay,", f"all {n(len(us))} {many}"]) if first else None,
                          names=key == "A")
        o += g
        if key == "B":
            o += T(xr + 24, y + top_h + 20 + 2 * fs, f"columns {n(i + 1)} to {n(min(i + per_row, len(us)))}", 24, "start", MUT) if not first else ""
        y = yb + (300 if key == "A" else 60)
Hs = y + 10
page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>The Epi4D data matrix</title>
<style>
  @page{{size:{int(W)}px {int(Hs)}px;margin:0}}
  html,body{{margin:0;padding:0;background:{PAPER};width:{int(W)}px;height:{int(Hs)}px;overflow:hidden;
    -webkit-print-color-adjust:exact;print-color-adjust:exact}}
  svg{{display:block;width:{int(W)}px;height:{int(Hs)}px}}
</style></head><body>
{svg(W, Hs, o)}
</body></html>
"""
(HERE / "data_matrix.html").write_text(page, encoding="utf-8")
(HERE / "data" / "matrix_size.txt").write_text(f"{int(W)} {int(Hs)}\n", encoding="utf-8")
print(f"wrote {pj} ({pj.stat().st_size} bytes) and data_matrix.html ({int(W)} x {int(Hs)}); "
      f"marginal totals equal the headline table: {n(TOTAL)} measurements")
