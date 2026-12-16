"""Rebuild index.html from deck_src.html by embedding the numbers as DATA.

The paper-arc build pattern: every number on a slide is read here from a file, never typed
into the deck, and the build records the sha256 of every file it read in the deck-sources
manifest so `crux deck --verify` can prove the deck is current.

Inputs (vault-relative):
  INSTRUCTIONS/Epi4D/deck/data/split_reduction.json   counts reduced by reduce.py from the
                                                      per-experiment date tables
  INSTRUCTIONS/Epi4D/deck/data/vision_constants.tsv   every other number: key, value, and
                                                      the exact sentence that holds it
  INSTRUCTIONS/Epi4D/VISION.md                        the source of truth for the constants
  INSTRUCTIONS/Epi4D/evidence/R3_time_split.md        source of two constants

Two checks fail the build:
  1. each constant's quote must occur in its source file, and hold the value;
  2. each count of the reduction that VISION.md also states must equal it.

Two source shorthands are expanded here (the deck source stays readable):
  @@name@@   a name or label that holds a digit (H3K4me3)  -> a data-src="literal" span
  ##key##    a number                                      -> a span the render code fills
             from DATA (c.<key> for a constant, r.<path> for the reduction)

    python build_deck.py
"""
import csv, hashlib, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parents[2]                         # cruxvault/
assert (VAULT / ".crux.yaml").exists(), VAULT
EPI = "INSTRUCTIONS/Epi4D/"
read = []                                       # every file the build reads, in order


def load(rel):
    p = VAULT / rel
    read.append(p)
    return p.read_bytes().decode("utf-8")


def norm(s):
    return re.sub(r"\s+", " ", s)


def n(v):
    return f"{v:,}"


r = json.loads(load(EPI + "deck/data/split_reduction.json"))
texts = {"V": norm(load(EPI + "VISION.md")), "R3": norm(load(EPI + "evidence/R3_time_split.md"))}
V = texts["V"]

# ---- check 1: every constant is quoted from its source ----------------------------
c = {}
rows = list(csv.DictReader(load(EPI + "deck/data/vision_constants.tsv").splitlines(),
                           delimiter="\t", quoting=csv.QUOTE_NONE))
for row in rows:
    k, v, q = row["key"], row["value"], norm(row["quote"])
    assert k not in c, f"duplicate constant {k}"
    assert q in texts[row["file"]], f"constant {k}: quote not in {row['file']}: {q!r}"
    assert v in q, f"constant {k}: value {v!r} not in its quote"
    c[k] = v

# ---- check 2: the reduction reproduces VISION.md ----------------------------------
def must(s):
    assert norm(s) in V, f"reduction does not match VISION.md: {s!r}"


def cam(x):
    return f"{x['c']} / {x['a']} / {n(x['m'])}"


B = ("train", "validation", "test")
cap, pool, ca = r["capped"], r["pool"], r["chipatlas"]
must(f"pool before the cap ({n(r['pool_rows'])}; {n(r['pool_dated'])} dated) | "
     + " | ".join(cam(pool["size"][b]) for b in B) + " |")
must(f"; {n(cap['n'])} dated) | " + " | ".join(cam(cap["size"][b]) for b in B) + " |")
sv, st = cap["strata"]["validation"], cap["strata"]["test"]
must(f"| capped, non-control tracks | -- | {sv['tracks']} | {st['tracks']} |")
must(f"| ... in new cell types | -- | {sv['new_cell']} ({sv['new_cell_types']} cell types) | "
     f"{st['new_cell']} ({st['new_cell_types']} cell types) |")
must(f"| ... new assay in a known cell type | -- | {sv['new_assay']} | {st['new_assay']} |")
must(f"| ... repeat of a training pair | -- | {sv['repeat']} | {st['repeat']} |")
must(f"({ca['states3_undated']} more undated) | "
     + " | ".join(n(ca["bands"][b]["states"]) for b in B) + " |")
must("controls not counted | " + " | ".join(n(ca["bands"][b]["experiments"]) for b in B) + " |")
for a, (tr, va, te) in cap["assay"].items():
    e = ca["assay_2020"][a]
    tail = "not counted" if a == "control" else n(e["states"])
    must(f"| {a} | {tr} | {va} | {te} | {n(e['exp'])} | {tail} |")
sh = cap["shift"]
must("| paired-end | " + " | ".join(f"{sh[b]['pe']}%" for b in B) + " |")
must("| read length 36 bp or less | " + " | ".join(f"{sh[b]['short']}%" for b in B) + " |")
must("| median depth, million reads | " + " | ".join(f"{sh[b]['depth']}" for b in B) + " |")
must("| ENCODE / EpiATLAS measurements | "
     + " | ".join(f"{n(sh[b]['encode'])} / {n(sh[b]['epiatlas'])}" for b in B) + " |")
b1 = cap["boundary"]["t1"]
must(f"{b1['both']} cell types of the capped set are on both sides, and they hold "
     f"{b1['both_meas_after']} of the {n(b1['meas_after'])} later measurements")
must(f"{r['pool_undated']} experiments of the pool have no date")
must(f"ENCODE ends on {r['last_date']['ENCODE']} and EpiATLAS on {r['last_date']['EpiATLAS']}")
assert c["capped_dated"] == n(cap["n"]) and c["pool_all"] == n(r["pool_rows"])
assert c["t1"] == "2018-07-12" and c["t2"] == "2020-01-01"      # the dates reduce.py cut at

data = {"c": c, "r": r}

# ---- the manifest: every file read, plus this script and the source page ----------
src_path = HERE / "deck_src.html"
read += [pathlib.Path(__file__).resolve(), HERE / "reduce.py", src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
           for p in read}

# bytes in, bytes out: UTF-8 and "\n" on every platform, so the build is byte-stable
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
for k in re.findall(r"\b[CV]\('([A-Za-z0-9_]+)'\)", src):     # constants the render code reads
    assert k in c, f"render code reads an unknown constant: {k}"


def data_span(m):
    k = m.group(1)
    path = k if k.startswith("r.") else "c." + k
    node = data
    for part in path.split("."):
        assert part in node, f"##{k}##: no such DATA path"
        node = node[part]
    return f'<span data-k="{path}"></span>'


src = re.sub(r"##([A-Za-z0-9_.]+)##", data_span, src)
src = re.sub(r"@@(.+?)@@", r'<span class="nm" data-src="literal">\1</span>', src)
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":"), sort_keys=True))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s), {len(c)} constants checked")
