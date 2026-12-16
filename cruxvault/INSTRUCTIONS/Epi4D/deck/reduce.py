"""Reduce the three-source split tables to the small counts the deck draws.

Reads (all in the repository, under ../evidence/tables/):
  R6_headline.tsv           sizes per split and source
  R6_per_assay.tsv          kept measurements per assay, split and source
  R6_per_year.tsv           kept measurements per year and source
  R6_strata.tsv             the three reporting strata per split and source
  R6_processing_shift.tsv   layout, read length and depth per split and source
  R6_summary.json           the redundancy, scope, name, undated and membership counts
Writes:
  data/split_reduction.json every count the split figures use

Only the standard library is used. build_deck.py asserts that this reduction reproduces
the tables of ../VISION.md and of ../evidence/R6_three_source_split.md.

    python reduce.py
"""
import csv, json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
TAB = HERE.parent / "evidence" / "tables"
BANDS = ["train", "validation", "test"]
SRC = ["ENCODE", "EpiATLAS", "ChIP-Atlas"]


def rows(name):
    with open(TAB / name, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


out = {}

# ---- sizes ------------------------------------------------------------------------
out["size"] = {b: {} for b in BANDS}
for r in rows("R6_headline.tsv"):
    out["size"][r["split"]][r["source"]] = {
        "ct": int(r["cell_types_encode_epiatlas"]), "cs": int(r["cell_states_chipatlas"]),
        "names": int(r["chipatlas_cell_type_names"]), "units": int(r["units_plain_sum"]),
        "merged": int(r["cell_type_names_merged"]), "a": int(r["assay_types"]),
        "m": int(r["measurements"]), "controls": int(r["controls"])}

# ---- per assay --------------------------------------------------------------------
out["assay"] = {}
for r in rows("R6_per_assay.tsv"):
    out["assay"][r["assay"]] = {
        **{b: [int(r[f"{b}_{s}"]) for s in SRC] for b in BANDS},
        "total": [int(r[f"{b}_total"]) for b in BANDS],
        "test_units": [int(r["test_units_encode_epiatlas"]), int(r["test_units_chipatlas"])],
        "testable_bam": r["testable_bam_sources_only"] == "True",
        "testable": r["testable_three_sources"] == "True"}
for a, x in out["assay"].items():
    assert x["total"] == [sum(x[b]) for b in BANDS], a

# ---- per year ---------------------------------------------------------------------
out["year"] = [{"y": int(r["year"]), "E": int(r["ENCODE"]), "P": int(r["EpiATLAS"]),
                "C": int(r["ChIP-Atlas"])} for r in rows("R6_per_year.tsv")]
for r, y in zip(rows("R6_per_year.tsv"), out["year"]):
    assert int(r["total"]) == y["E"] + y["P"] + y["C"]

# ---- strata -----------------------------------------------------------------------
out["strata"] = {"validation": {}, "test": {}}
for r in rows("R6_strata.tsv"):
    out["strata"][r["split"]][r["source"]] = {
        "n": int(r["non_control"]), "new": int(r["new_cell_type"]),
        "names": int(r["new_cell_type_names"]), "new_assay": int(r["new_assay_in_known"]),
        "repeat": int(r["repeat_of_training_pair"])}
for b in out["strata"].values():
    for s in b.values():
        assert s["n"] == s["new"] + s["new_assay"] + s["repeat"]

# ---- processing shift -------------------------------------------------------------
out["shift"] = {b: {} for b in BANDS}
for r in rows("R6_processing_shift.tsv"):
    out["shift"][r["split"]][r["source"]] = {
        "n": int(r["n"]), "pe": float(r["paired_end_pct"]),
        "unknown": float(r["layout_unknown_pct"]), "short": float(r["read_length_le36_pct"]),
        "depth": float(r["median_reads_million"]), "depth_known": float(r["reads_known_pct"])}

# ---- the summary: redundancy, scope, names, undated, membership -------------------
S = json.loads((TAB / "R6_summary.json").read_text(encoding="utf-8"))
R, SC = S["redundancy"], S["scope"]
out["red"] = {
    "panel": R["ChIP-Atlas panel experiments"],
    "study": R["flagged by study (ENCODE or Roadmap deposit)"],
    "accession": R["flagged by accession (ENCODE accession in text, or read-set link)"],
    "both": R["both methods"], "study_only": R["study only (no accession evidence)"],
    "accession_only": R["accession only (outside the 5 studies)"],
    "removed": R["removed by the redundancy rule (union)"],
    "in_pool": R["removed, with a read-set link to a record of the 12,140 pool"],
    "out_pool": R["removed, with a read-set link to ENCODE or EpiATLAS outside the pool"],
    "no_link": R["removed, with no read-set link (no verified BAM-backed copy)"]}
r = out["red"]
assert r["both"] + r["study_only"] + r["accession_only"] == r["removed"]
assert r["in_pool"] + r["out_pool"] + r["no_link"] == r["removed"]
assert r["both"] + r["study_only"] == r["study"] and r["both"] + r["accession_only"] == r["accession"]
epi = R["EpiATLAS records in the survey / with public SRA or ENCODE read accessions"].split(" / ")
out["red"]["epi_records"], out["red"]["epi_controlled"] = int(epi[0]), int(epi[0]) - int(epi[1])
out["red"]["blueprint"] = int(R["EpiATLAS BLUEPRINT records / with a public read accession"].split(" / ")[0])
out["scope"] = {
    "bulk_kept": SC["bulk, named, not redundant experiments"],
    "states": SC["cell states with 3+ panel assays, after the redundancy rule"],
    "non_control": SC["experiments of those states, non-control"],
    "controls": SC["controls with the same (name, study, condition) as an in-scope state"],
    "control_states": SC["in-scope states with such a control"],
    "names": SC["cell-type names in scope"],
    "studies": int(SC["in-scope studies / with any ChIP-Atlas control in the study"].split(" / ")[0])}
out["scope"]["experiments"] = out["scope"]["non_control"] + out["scope"]["controls"]
out["names"] = {"pool": S["names"]["ENCODE + EpiATLAS cell types (pool)"],
                "match": S["names"]["exact matches after normalization"]}
U = S["undated"]
late = json.loads(U["kept measurements outside 2009 to 2024"])
out["undated"] = {"E": U["ENCODE, undated in the pool"], "P": U["EpiATLAS, undated in the pool"],
                  "C": U["ChIP-Atlas, undated in scope"],
                  "late": [late["ChIP-Atlas 2025"], late["ChIP-Atlas 2026"]]}
key = {"train": "100", "train + validation": "110", "train + test": "101",
       "train + validation + test": "111", "validation": "010", "validation + test": "011",
       "test": "001"}
out["membership"] = {
    "bam": {key[k]: v for k, v in S["straddling"]["ENCODE + EpiATLAS"].items()},
    "chipatlas": {key[k]: v for k, v in S["straddling"]["ChIP-Atlas"].items()}}

# ---- cross-checks inside the tables -----------------------------------------------
for i, b in enumerate(BANDS):
    z = out["size"][b]
    assert z["all three"]["m"] == sum(x["total"][i] for x in out["assay"].values())
    for j, s in enumerate(SRC):
        assert z[s]["m"] == sum(x[b][j] for x in out["assay"].values()) == out["shift"][b][s]["n"]
    assert z["ChIP-Atlas"]["cs"] == out["membership"]["chipatlas"][key[b]]
kept = sum(out["size"][b]["all three"]["m"] for b in BANDS)
assert kept == sum(y["E"] + y["P"] + y["C"] for y in out["year"]) + sum(out["undated"]["late"])
out["kept"] = {"all": kept,
               "bam": sum(out["size"][b]["ENCODE + EpiATLAS"]["m"] for b in BANDS),
               "chipatlas": sum(out["size"][b]["ChIP-Atlas"]["m"] for b in BANDS)}

(HERE / "data").mkdir(exist_ok=True)
p = HERE / "data" / "split_reduction.json"
p.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(f"wrote {p} ({p.stat().st_size} bytes)")
