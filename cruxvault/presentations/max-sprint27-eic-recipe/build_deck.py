"""Rebuild index.html from deck_src.html: a walkthrough of Max's sprint 27 report.

Inputs (vault-relative):
  presentations/max-sprint27-eic-recipe/numbers.json         Max's numbers, transcribed per report section
  presentations/max-sprint27-eic-recipe/source/report.md     Max's report (commit in numbers.json)
  presentations/max-sprint27-eic-recipe/source/figures/*.svg Max's figures, embedded as is
  results/t406/blindset/set_summary.tsv                      our blind-set diagnosis (last slides)

    python build_deck.py
"""
import base64, csv, hashlib, io, json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
read = []


def raw(rel):
    p = VAULT / rel
    read.append(p)
    return p.read_bytes()


D = "presentations/max-sprint27-eic-recipe/"
data = json.loads(raw(D + "numbers.json").decode("utf-8"))
raw(D + "source/report.md")
data["fig"] = {f: "data:image/svg+xml;base64," + base64.b64encode(raw(f"{D}source/figures/fig_{f}.svg")).decode()
               for f in ("recipe", "board", "final", "decompose", "dedup", "ladder", "frozen_cal")}

rows = list(csv.DictReader(io.StringIO(raw("results/t406/blindset/set_summary.tsv").decode("utf-8")), delimiter="\t"))
ours = {r["set"]: r for r in rows}
pick = lambda s: {"model": float(ours[s]["median_model"]), "avg": float(ours[s]["median_average"]),
                  "v": float(ours[s]["median_diff"]), "lo": float(ours[s]["boot_lo"]), "hi": float(ours[s]["boot_hi"])}
data["ours"] = {"sparse": pick("validation_sparse"), "moesm2": pick("blind_moesm2"), "moesm4": pick("blind_moesm4")}

read += [pathlib.Path(__file__).resolve(), HERE / "deck_src.html"]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
src = (HERE / "deck_src.html").read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s), {len(out) // 1024} KB")
