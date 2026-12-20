"""Rebuild index.html from deck_src.html by embedding the numbers of BUILD_PLAN.md as DATA.

The paper-arc build pattern (prezit): every number on a slide is read here from a file, never
typed into the deck, and the build records the sha256 of every file it read in the deck-sources
manifest, so `crux deck --verify` can prove the deck is current.

Inputs (vault-relative):
  INSTRUCTIONS/Epi4D/BUILD_PLAN.md                         the source of truth
  INSTRUCTIONS/Epi4D/build_plan_deck/data/plan_constants.tsv  key, value, and the sentence of
                                                           BUILD_PLAN.md that holds the value

Three checks fail the build:
  1. each constant's quote must occur in BUILD_PLAN.md (whitespace collapsed), and hold its value;
  2. the step hours (section 4), the one-week fallback (section 7) and the pilot strata (section 9)
     are parsed from their tables, and the verified corpus (CP7) must end at the target hour;
  3. every ##key## of the page must name a constant or a DATA path.

Source shorthands of deck_src.html:
  @@text@@   a name that holds a digit (D1, H3K4me3)  -> a data-src="literal" span
  ##key##    a number                                  -> a span filled from DATA.c[key]

    python build_deck.py      (build.sh also renders the PDF)
"""
import csv, hashlib, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parents[2]                         # cruxvault/
assert (VAULT / ".crux.yaml").exists(), VAULT
read = []


def load_text(rel):
    p = VAULT / rel
    read.append(p)
    return p.read_bytes().decode("utf-8")


norm = lambda s: re.sub(r"\s+", " ", s)
plan = load_text("INSTRUCTIONS/Epi4D/BUILD_PLAN.md")
nplan = norm(plan)

# ---- check 1: every constant is quoted from BUILD_PLAN.md --------------------------
c = {}
for row in csv.DictReader(load_text("INSTRUCTIONS/Epi4D/build_plan_deck/data/plan_constants.tsv").splitlines(),
                          delimiter="\t"):
    k, v, q = row["key"], row["value"], norm(row["quote"])
    assert q in nplan, f"constant {k}: quote not in BUILD_PLAN.md: {q!r}"
    assert v in q, f"constant {k}: value {v!r} not in its quote"
    c[k] = v


# ---- check 2: the calendar and the pilot strata, parsed from their tables -----------
def table_after(heading):
    lines = plan.split(heading, 1)[1].splitlines()
    rows, on = [], False
    for ln in lines:
        if ln.startswith("|"):
            on = True
            cells = [x.strip() for x in ln.strip().strip("|").split("|")]
            if not set("".join(cells)) <= set("-: "):
                rows.append(cells)
        elif on:
            break
    return rows[0], rows[1:]


HOURS = re.compile(r"^(?:from )?(\d+)(?: to (\d+))?$")
hdr, rows = table_after("## 4. Steps and dependencies")
assert hdr[:4] == ["step", "what", "cluster", "hours"], hdr
steps = []
for r in rows:
    m = HOURS.match(r[3])
    assert m, f"step {r[0]}: hours not parsed: {r[3]!r}"
    h0 = int(m.group(1)); h1 = int(m.group(2)) if m.group(2) else (None if r[3].startswith("from") else h0)
    steps.append({"step": r[0].replace("**", ""), "cluster": r[2], "h0": h0, "h1": h1, "after": r[4]})
assert len(steps) >= 15, len(steps)
assert max(s["h1"] or 0 for s in steps if s["step"] == "CP7") == int(c["target_h"]), "CP7 must end at the target hour"

hdr, rows = table_after("**The one-week fallback.**")
assert hdr == ["event", "delay", "what happens"], hdr
fallback = [{"event": r[0], "delay": r[1], "what": r[2]} for r in rows]

hdr, rows = table_after("## 9. The pilot")
assert hdr == ["stratum", "tracks"], hdr
pilot = [{"stratum": r[0].replace("**", ""), "tracks": r[1].replace("**", "")} for r in rows]

data = {"c": c, "steps": steps, "fallback": fallback, "pilot": pilot}

# ---- the manifest ---------------------------------------------------------------------
src_path = HERE / "deck_src.html"
read += [pathlib.Path(__file__).resolve(), src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}

src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
for k in re.findall(r"\b[CV]\('([A-Za-z0-9_]+)'\)", src):
    assert k in c, f"render code reads an unknown constant: {k}"


def data_span(m):                                # check 3
    k = m.group(1)
    assert k in c, f"##{k}##: no such constant"
    return f'<span data-k="c.{k}"></span>'


src = re.sub(r"##([A-Za-z0-9_]+)##", data_span, src)
src = re.sub(r"@@(.+?)@@", r'<span class="nm" data-src="literal">\1</span>', src)
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":"), sort_keys=True))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s), {len(c)} constants checked, "
      f"{len(steps)} steps, {len(fallback)} fallback events")
