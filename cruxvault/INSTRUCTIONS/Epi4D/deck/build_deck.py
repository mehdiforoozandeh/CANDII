"""Rebuild index.html from deck_src.html by embedding the numbers as DATA.

The paper-arc build pattern: every number on a slide is read here from a file, never typed
into the deck, and the build records the sha256 of every file it read in the deck-sources
manifest so `crux deck --verify` can prove the deck is current.

Inputs (vault-relative):
  INSTRUCTIONS/Epi4D/deck/data/split_reduction.json   counts reduced by reduce.py from the
                                                      three-source split tables
  INSTRUCTIONS/Epi4D/deck/data/matrix_panels.json     the two data-matrix panels, drawn by
                                                      build_matrix.py from the matrix tables
  INSTRUCTIONS/Epi4D/deck/data/vision_constants.tsv   every other number: key, value, and
                                                      the exact sentence that holds it
  INSTRUCTIONS/Epi4D/VISION.md                        the source of truth
  INSTRUCTIONS/Epi4D/evidence/R6_three_source_split.md   numbers that VISION.md lacks
  INSTRUCTIONS/Epi4D/evidence/A3_covariate_value_ttc.md  three points of one chart
  INSTRUCTIONS/Epi4D/evidence/tables/*                the tables behind the two reductions
  INSTRUCTIONS/Epi4D/evidence/tables/within_pair_*.tsv  the within-group covariates (DATA.w)
  INSTRUCTIONS/Epi4D/evidence/R7_fastq_alignment_timing.md and tables/R7_*.tsv
                                                      the FASTQ route of ChIP-Atlas ATAC-seq and
                                                      DNase-seq: timing, projection (DATA.f)
  INSTRUCTIONS/Epi4D/conversion_check/results/*.tsv   the development-set conversion results

Eight checks fail the build:
  1. each constant's quote must occur in its source file, and hold the value;
  2. each count of the reduction must equal the VISION.md table row that states it (or
     the row of the three-source split report, for the per-year counts);
  3. the totals of the data matrix must equal the reduction;
  4. the within-group covariate tables, and the clean-pair table of the cap rule, must equal
     VISION.md section 5a, row by row;
  5. the FASTQ-route constants (VISION.md section 7) must equal what the R7 tables and the
     conversion-check tables give: counts, mapping rates, the cost projection, the dev results;
  6. the result of the conversion check (VISION.md section 7): every pair verdict, recomputed
     from the frozen rule, must equal its table, and the pass counts, the Mint-ChIP-seq count and
     the variable-read-length counts must equal VISION.md (DATA.k feeds the result figures);
  7. the source-detection test (VISION.md section 8): every AUC of the result slide, recomputed from the
     srcdet_*.tsv tables, and the paired-end count of the kept ChIP-Atlas measurements (section 6);
  8. the third round (VISION.md sections 4, 7, 8 and 14): the verdicts of the third fresh batch, the controls
     and the variable-read-length pairs, recomputed from the frozen rule; the source-detection values before and
     after the mate-aware step; the bigWig sizes; the kept-control count; the count after the 6 dropped tracks.

Two source shorthands are expanded here (the deck source stays readable):
  @@name@@   a name or label that holds a digit (H3K4me3)  -> a data-src="literal" span
  ##key##    a number                                      -> a span the render code fills
             from DATA (c.<key> for a constant, r.<path> for the reduction, m.<path> for
             the matrix counts, w.<path> for the within-group covariates)

    python reduce.py && python build_matrix.py && python build_deck.py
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
mx = json.loads(load(EPI + "deck/data/matrix_panels.json"))
texts = {"V": norm(load(EPI + "VISION.md")),
         "R6": norm(load(EPI + "evidence/R6_three_source_split.md")),
         "A3": norm(load(EPI + "evidence/A3_covariate_value_ttc.md")),
         "R7": norm(load(EPI + "evidence/R7_fastq_alignment_timing.md"))}
V = texts["V"]
for t in ("R6_headline.tsv", "R6_per_assay.tsv", "R6_per_year.tsv", "R6_strata.tsv",
          "R6_processing_shift.tsv", "R6_summary.json", "data_matrix.tsv.gz",
          "data_matrix_units.tsv"):                       # the tables behind the reductions
    read.append(VAULT / (EPI + "evidence/tables/" + t))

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
def must(s, where="V"):
    assert norm(s) in texts[where], f"reduction does not match {where}: {s!r}"


def num(k):
    return float(c[k].replace(",", "").rstrip("%"))


B = ("train", "validation", "test")
SRC = ("ENCODE", "EpiATLAS", "ChIP-Atlas")
size, assay, red = r["size"], r["assay"], r["red"]
# the panel table (section 3)
for a, x in assay.items():
    must(f"| {a} | " + " | ".join(" / ".join(n(v) for v in x[b]) for b in B)
         + f" | {n(x['total'][2])} | {x['test_units'][0]} / {x['test_units'][1]} | "
         + ("yes" if x["testable"] else "no") + " |")
assert sum(x["testable"] for a, x in assay.items() if a != "control") == num("testable_n")
assert sum(x["testable_bam"] for a, x in assay.items() if a != "control") == num("testable_bam")
for a, x in assay.items():                               # the definition of "testable"
    assert x["testable"] == (x["total"][2] >= num("test_min_m") and sum(x["test_units"]) >= num("test_min_u")), a
only_ca = [a for a, x in assay.items() if x["testable"] and not x["testable_bam"]]
assert all(x[2] / sum(x) >= num("ca_share4") / 100 for x in (assay[a]["test"] for a in only_ca))
# the redundancy table (section 4a)
must(f"| in an ENCODE or Roadmap GEO study (study method) | {n(red['study'])} |")
must(f"(accession method) | {n(red['accession'])} |")
must(f"| found by both methods / study only / accession only | {n(red['both'])} / {red['study_only']} / {red['accession_only']} |")
must(f"| **removed** | **{n(red['removed'])}** |")
must(f"| ... with a BAM-backed copy in the pool of {c['pool_bam']} | {n(red['in_pool'])} |")
must(f"| ... linked to an ENCODE or EpiATLAS record outside the pool | {red['out_pool']} |")
must(f"| ... with no read-set link | {red['no_link']} |")
assert red["panel"] == num("red_panel") and red["in_pool"] == num("calib")
assert red["out_pool"] + red["no_link"] == num("red_nocopy")
assert red["study_only"] + red["accession_only"] == num("red_disagree")
assert red["epi_controlled"] == num("red_epi_ctrl") and red["blueprint"] == num("red_blueprint")
sc = r["scope"]
assert (sc["experiments"], sc["states"], sc["names"], sc["studies"], sc["controls"], sc["control_states"], sc["bulk_kept"]) == tuple(
    num(k) for k in ("pool_ca", "states_ca", "names_ca", "studies_ca", "ca_controls", "ca_control_states", "scope_bulk"))
assert (r["kept"]["bam"], r["kept"]["chipatlas"], r["kept"]["all"]) == (num("kept_bam"), num("kept_ca"), num("kept_all"))
assert num("pool_bam") + num("pool_ca") == num("pool_all") and num("units_bam") + num("states_ca") == num("units_all")
# the sizes (section 5)
z = lambda b, s: size[b][s]
must("| ENCODE | " + " | ".join(f"{z(b, 'ENCODE')['ct']}{' cell types' if b == 'train' else ''} / {z(b, 'ENCODE')['a']} / {n(z(b, 'ENCODE')['m'])}" for b in B) + " |")
must("| EpiATLAS | " + " | ".join(f"{z(b, 'EpiATLAS')['ct']}{' cell types' if b == 'train' else ''} / {z(b, 'EpiATLAS')['a']} / {n(z(b, 'EpiATLAS')['m'])}" for b in B) + " |")
must("| ChIP-Atlas | " + " | ".join(
    f"{n(z(b, 'ChIP-Atlas')['cs'])}{' cell states' if b == 'train' else ''} ({z(b, 'ChIP-Atlas')['names']} names) / {z(b, 'ChIP-Atlas')['a']} / {n(z(b, 'ChIP-Atlas')['m'])}" for b in B) + " |")
must("| **all three, plain sum of units** | " + " | ".join(
    f"**{n(z(b, 'all three')['units'])} / {z(b, 'all three')['a']} / {n(z(b, 'all three')['m'])}**" for b in B) + " |")
must("| all three, distinct cell-type names | " + " | ".join(str(z(b, "all three")["merged"]) for b in B) + " |")
must("ENCODE + EpiATLAS together hold " + " / ".join(str(z(b, "ENCODE + EpiATLAS")["ct"]) for b in B)
     + " cell types and " + " / ".join(n(z(b, "ENCODE + EpiATLAS")["m"]) for b in B) + " measurements")
for b, k in zip(B, ("share_train", "share_val", "share_test")):
    assert round(100 * z(b, "ChIP-Atlas")["m"] / z(b, "all three")["m"]) == num(k), k
CUT = ("ATAC-seq", "DNase-seq")                    # the two assays of the FASTQ route (ruling 17)
cut_ca = {b: sum(assay[a][b][2] for a in CUT) for b in B}       # their ChIP-Atlas measurements per split
assert (z("validation", "ChIP-Atlas")["m"] - cut_ca["validation"], z("test", "ChIP-Atlas")["m"] - cut_ca["test"]) == (num("fail_val"), num("fail_test"))
for b, k in zip(("train", "test"), ("pipe_train", "pipe_test")):  # the share through the ChIP-Atlas pipeline
    assert round(100 * (z(b, "ChIP-Atlas")["m"] - cut_ca[b]) / z(b, "all three")["m"]) == num(k), k
assert r["names"] == {"pool": num("names_all"), "match": num("names_match")}
mem = r["membership"]["bam"]
assert sum(mem.values()) == num("dated_ct") and sum(v for k, v in mem.items() if k.count("1") > 1) == num("multi_band")
must(f"train only {mem['100']}; train + validation + test {mem['111']}; train + validation {mem['110']}; "
     f"train + test {mem['101']}; test only {mem['001']}; validation + test {mem['011']}; validation only {mem['010']}", "R6")
# the strata (section 5)
for b in ("validation", "test"):
    for s in SRC + ("all three",):
        x = r["strata"][b][s]
        must(f"| {b} | {s} | {n(x['new'])} ({x['names']}) | {n(x['new_assay'])} | {n(x['repeat'])} |")
# undated and the years (section 5; the per-year table is in the three-source split report)
u = r["undated"]
assert (u["E"], u["P"], u["C"]) == (num("und_e"), num("und_p"), num("und_c"))
assert u["late"] == [num("late_a"), num("late_b")]
for y in r["year"]:
    must(f"| {y['y']} | {n(y['E'])} | {n(y['P'])} | {n(y['C'])} | {n(y['E'] + y['P'] + y['C'])} |", "R6")
assert min(y["y"] for y in r["year"] if y["E"] + y["P"] == 0 and y["y"] > 2015) == num("only_ca_year")
# the processing shift (section 8) and the covariate table (section 9)
sh = r["shift"]
for b in B:
    for s in SRC + ("all three",):
        x = sh[b][s]
        unk = f" ({x['unknown']:.1f}% unknown)" if x["unknown"] and s != "all three" else ""
        must(f"| {b} | {s} | {n(x['n'])} | {x['pe']:.1f}%{unk} | {x['short']:.1f}% | {x['depth']:.1f} |")
a3, en = lambda b: sh[b]["all three"], lambda b: sh[b]["ENCODE"]
must(f"three sources: median {a3('train')['depth']} to {a3('test')['depth']} million reads; ENCODE: {en('train')['depth']} to {en('test')['depth']}")
must(f"paired-end {a3('train')['pe']}% to {a3('test')['pe']}%; ENCODE: {en('train')['pe']}% to {en('test')['pe']}%")
must(f"36 bp or less: {a3('train')['short']}% to {a3('test')['short']}%")
must(f"ChIP-Atlas pipeline share: {c['pipe_train']} of train, {c['pipe_test']} of test")
assert c["t1"] == "2018-07-12" and c["t2"] == "2020-01-01"      # the dates the split was cut at

# ---- check 3: the data matrix equals the reduction --------------------------------
ms = mx["stats"]
assert ms["total"] == r["kept"]["all"] and ms["rows"] == num("panel_all")
for k, s, f in (("A", "ENCODE + EpiATLAS", "ct"), ("B", "ChIP-Atlas", "cs")):
    for b in B:
        assert ms[k]["by"][b] == z(b, s)["m"] and ms[k]["n_units"][b] == z(b, s)[f], (k, b)
assert ms["A"]["units"] == num("dated_ct") and ms["B"]["units"] == sum(r["membership"]["chipatlas"].values())
# ---- check 4: the within-group covariates (section 5a) equal their two tables ---------
def tsv(name):
    return list(csv.DictReader(load(EPI + "evidence/tables/" + name).splitlines(), delimiter="\t"))


FAM = {"EP": "ENCODE + EpiATLAS", "CA": "ChIP-Atlas"}
COV = ("donor", "year", "lab", "platform", "read_length", "layout", "depth by 2x or more", "source",
       "no listed covariate differs")
w = {}
for f, fam in FAM.items():
    rows_ = [x for x in tsv("within_pair_covariates.tsv") if x["scope"] == "train" and x["sources"] == fam]
    h = rows_[0]
    g = {k: int(h[k]) for k in ("groups_with_2plus", "measurements_in_them", "all_groups", "all_measurements")}
    assert all(int(x[k]) == g[k] for x in rows_ for k in g), fam
    by = {x["covariate"]: x for x in rows_}
    cov = {}
    for k in COV:
        if k not in by:
            continue
        d = int(by[k]["groups_differ"])
        assert round(d / g["groups_with_2plus"], 3) == float(by[k]["share"]), (fam, k)
        cov[k] = {"d": d, "pct": round(100 * d / g["groups_with_2plus"], 1)}
    pats = {x["pattern"]: float(x["share"]) for x in tsv("within_pair_patterns.tsv")
            if x["scope"] == "train" and x["sources"] == fam}
    w[f] = dict(n2=g["groups_with_2plus"], nm=g["measurements_in_them"], groups=g["all_groups"],
                m=g["all_measurements"], cov=cov,
                ratio=float(by["median depth ratio, max over min"]["share"]),
                known_depth=round(100 * float(by["depth by 2x or more"]["share_of_groups_with_2plus_known_values"]), 1),
                known_rl=round(100 * float(by["read_length"]["share_of_groups_with_2plus_known_values"]), 1),
                donor_only=round(100 * pats.get("donor", 0), 1),
                all_six=round(100 * pats.get("source + lab + donor + platform + layout + year", 0), 1),
                top=max(pats, key=pats.get))
assert w["EP"]["m"] == z("train", "ENCODE + EpiATLAS")["m"] and w["CA"]["m"] == z("train", "ChIP-Atlas")["m"]
w["ep_share"] = round(100 * w["EP"]["m"] / z("train", "all three")["m"])
LBL = {"read_length": "read length", "layout": "run type (single-end or paired-end)",
       "source": "source (ENCODE or EpiATLAS)", "no listed covariate differs": "none of the listed covariates"}
cell = lambda f, k: (f"{n(w[f]['cov'][k]['d'])} ({w[f]['cov'][k]['pct']:.1f}%)" if k in w[f]["cov"]
                     else "one source" if k == "source" else "not available")
must(f"| groups with 2 or more measurements, of all groups | {n(w['EP']['n2'])} of {n(w['EP']['groups'])} "
     f"({n(w['EP']['nm'])} measurements) | {n(w['CA']['n2'])} of {n(w['CA']['groups'])} ({n(w['CA']['nm'])} measurements) |")
for k in COV:
    must(f"| {LBL.get(k, k)} | {cell('EP', k)} | {cell('CA', k)} |")
must(f"| median depth ratio, larger over smaller | {w['EP']['ratio']:.2f} | {w['CA']['ratio']:.2f} |")
must(f"The most common pattern is donor alone: {w['EP']['donor_only']:.1f}% of the groups. In {w['EP']['all_six']:.1f}%, "
     "source, lab, donor, platform, run type and year all differ.")
must(f"the depth is known for both measurements in {w['EP']['known_depth']:.1f}% of the groups and the read length in {w['EP']['known_rl']:.1f}%")
must(f"{n(w['EP']['m'])} of the {n(z('train', 'all three')['m'])} training measurements, i.e. {w['ep_share']}%")
# the clean pairs of the cap rule (ruling 14): earlier rule against the new rule, per split (section 5a)
CPM = {"groups with 2 or more measurements": "n2",
       "groups with a clean pair (same donor, technical difference)": "clean",
       "groups with a clean pair, an unknown run type or read length counted as a value": "lenient",
       "groups with a noise-floor pair (same donor, no technical difference)": "floor",
       "groups whose kept clean pairs differ in run type": "k_rt",
       "groups whose kept clean pairs differ in read length": "k_rl",
       "groups whose kept clean pairs differ in depth": "k_dp"}
cp = {b: {} for b in B}
for x in tsv("within_pair_clean_pairs.tsv"):
    if x["sources"] == "ENCODE + EpiATLAS" and x["measure"] in CPM:
        cp[x["split"]][CPM[x["measure"]]] = [int(x[k]) if x[k] else None for k in
                                             ("pool_before_cap", "kept_earlier_rule", "kept_same_donor_rule")]
for b in B:
    q = cp[b]
    assert q["n2"][0] == q["n2"][2] and q["clean"][2] == q["clean"][0], b      # the new rule keeps every clean pair
    must(f"| {b} | {n(q['n2'][0])} | {q['clean'][0]} | {q['clean'][1]} | {q['clean'][2]} | {q['floor'][1]} / {q['floor'][2]} |")
assert cp["train"]["n2"][0] == w["EP"]["n2"]
t = cp["train"]
must(f"the kept clean pairs differ in run type in {t['k_rt'][2]} groups, in read length in {t['k_rl'][2]} and in depth in {t['k_dp'][2]}")
must(f"Ruling 14 quoted {t['lenient'][0]} groups in the pool and {t['lenient'][1]} under the earlier rule")
must(f"the new rule keeps {t['lenient'][2]} of the {t['lenient'][0]}")
must(f"Only {t['clean'][0]} of the {n(t['n2'][0])} training groups hold a clean pair")
w["cp"] = cp
assert max(w["EP"]["cov"], key=lambda k: w["EP"]["cov"][k]["pct"]) == "donor"
assert w["EP"]["top"] == "donor" and w["CA"]["top"] == "none of these"   # the patterns the text names
# ---- check 5: the FASTQ route of ChIP-Atlas ATAC-seq and DNase-seq (VISION.md section 7) --------
sz = tsv("R7_chipatlas_atac_dnase_fastq_sizes.tsv")
assert len(sz) == num("fq_n") == sum(cut_ca.values())
for a, k in zip(CUT, ("fq_atac", "fq_dnase")):
    assert sum(x["assay"] == a for x in sz) == num(k) == sum(assay[a][b][2] for b in B), a
assert num("kept_ca") - num("fq_n") == num("ca_chip")
rt = {k: float(v) for k, v in zip(("dl", "al", "extra"), re.search(
    r"Assumed rates: ([\d.]+) MB per second download; ([\d.]+) million bases per second alignment, plus (\d+)%",
    texts["R7"]).groups())}
hrs = [(float(x["gb"]) * 1e3 / rt["dl"] + int(x["bases"]) / (rt["al"] * 1e6) * (1 + rt["extra"] / 100)) / 3600 for x in sz]
dlh = sum(float(x["gb"]) * 1e3 / rt["dl"] for x in sz) / 3600
cores = num("fq_cores")
assert (round(sum(float(x["gb"]) for x in sz)), round(sum(hrs)), round(sum(hrs) * cores), round(dlh), round(max(hrs), 1)) == (
    num("fq_gb"), num("fq_jobh"), num("fq_coreh"), num("fq_dl_h"), num("fq_max")), "the FASTQ projection"
assert f"median {c['fq_q_med']} min" in texts["R7"]
tm = tsv("R7_fir_alignment_timing.tsv")
rates = [float(x["alignment_rate_pct"]) for x in tm]
assert (f"{min(rates):.1f}", f"{max(rates):.1f}") == (c["our_map_lo"], c["our_map_hi"])
CC = "INSTRUCTIONS/Epi4D/conversion_check/results/"
def cct(name):
    return list(csv.DictReader(load(CC + name).splitlines(), delimiter="\t"))
dp = {x["assay"]: x for x in cct("dev_pairs.tsv")}
assert (dp["ATAC-seq"]["ca_pct_mapped"], dp["DNase-seq"]["ca_pct_mapped"]) == (c["ca_map_atac"], c["ca_map_dnase"])
vp = {x["track_kind"]: x for x in cct("variants_pilot.tsv") if x["group"] == "chip"}
vi = {x["track_kind"]: x for x in cct("variants_it3.tsv") if x["group"] == "chip"}
assert float(vp["t3|center_assay"]["nmse_over_floor_median"]) == num("dev_before")
assert round(float(vi["t3|localp1_assay@mm"]["nmse_over_floor_median"]), 2) == num("dev_after")
ba = cct("before_after_dev_chr1_8_21.tsv")
fl = {x["assay"] + x["layout"]: float(x["nmse_peak"]) for x in ba if x["row"].startswith("floor")}
t3 = {x["assay"] + x["layout"]: float(x["nmse_peak"]) for x in ba if x["row"] == "track 3 after, mappable-mass scaling"}
chip = [k for k in t3 if not k.startswith(CUT)]
assert len(chip) == 6 and ["Zero", "One", "Two", "Three", "Four", "Five", "Six"][sum(t3[k] < fl[k] for k in chip)] == c["dev_below"]
assert round(t3["ATAC-seqPE"] / fl["ATAC-seqPE"], 1) == num("atac_floor")
gw = cct("before_after_dev_genome.tsv")
gwc = [float(x["nmse_over_floor"]) for x in gw if not x["assay"].startswith(CUT)]
assert len(gwc) == 6 and round(sorted(gwc)[2] / 2 + sorted(gwc)[3] / 2, 2) == num("gw_after")
assert ["zero", "one", "two", "three", "four", "five", "six"][sum(v < 1 for v in gwc)] == c["gw_below"]
assert round([float(x["nmse_over_floor"]) for x in gw if x["assay"] == "ATAC-seq"][0], 1) == num("gw_atac")
hms = lambda t: sum(int(v) * m for v, m in zip(t.split(":"), (3600, 60, 1))) / 3600
f = {"timed": [dict(exp=x["exp_id"], gb=round(int(x["fastq_bytes"]) / 1e9, 2), dl=int(x["download_s"]) / 3600,
                    proc=(int(x["trim_s"]) + int(x["align_sort_s"]) + int(x["index_s"])) / 3600,
                    total=hms(x["job_elapsed"]), rate=float(x["alignment_rate_pct"])) for x in tm]}
for x in f["timed"]:
    assert abs(x["dl"] + x["proc"] - x["total"]) < 0.01, x["exp"]         # the job time is the sum of its steps
f["timed"].sort(key=lambda x: x["gb"])

# ---- check 6: the result of the conversion check (VISION.md section 7) ----------------------------
# Every pair verdict is recomputed from the frozen rule (error <= floor and background in 0.8 to 1.4,
# for track 2 and track 3) and must equal the verdict in the table; the counts must equal VISION.md.
lo_bg, hi_bg = num("p_bg_lo"), num("p_bg_hi")
T2, T3 = "t2_localp1_assay", "t3_localp1_assay@mm"
def rule(x2, x3, b2, b3):
    return all(x <= 1 for x in (x2, x3)) and all(lo_bg <= b <= hi_bg for b in (b2, b3))
rl = {}
for name in ("dev_pairs.tsv", "heldout_list.tsv", "fresh_list.tsv", "fresh2_list.tsv"):
    for x in cct(name):
        rl[x["srx"]] = dict(assay=x["assay"], layout=x["layout"], rl=int(float(x["read_length"])),
                            mint=x.get("enc_assay_title") == "Mint-ChIP-seq")
def pairs(name, **extra):
    by = {}
    for x in cct(name):
        by.setdefault(x["srx"], {})[x["track"]] = x
    out = []
    for srx, t in by.items():
        if T2 not in t:                                       # the ATAC-seq pair is a record only
            continue
        a, b = t[T2], t[T3]
        p = dict(rl[srx], srx=srx, t2=float(a["nmse_over_floor"]), t3=float(b["nmse_over_floor"]),
                 b2=float(a["bg_varmean_ratio"]), b3=float(b["bg_varmean_ratio"]), **extra)
        p["pass"] = rule(p["t2"], p["t3"], p["b2"], p["b3"])
        assert p["pass"] == (a["pair_verdict"] == "pass"), (name, srx)
        out.append(p)
    return out
held = pairs("heldout_verdict.tsv", src="ENCODE copy") + pairs("caonly_verdict.tsv", src="ChIP-Atlas only")
assert (len(held), sum(p["pass"] for p in held)) == (num("ho_n"), num("ho_pass")) == (num("run_ho"), num("ho_pass"))
f1, f2 = pairs("fresh_verdict.tsv", batch=1), pairs("fresh2_verdict.tsv", batch=2)
assert (len(f1), sum(p["pass"] for p in f1), len(f2), sum(p["pass"] for p in f2)) == tuple(
    num(k) for k in ("f1_n", "f1_pass", "f2_n", "f2_pass"))
assert len(f1) + len(f2) == num("run_fresh")
reg = {x["srx"]: x for x in cct("fresh2_regress.tsv")}                  # the final recipe on the spent pairs
for p in f1:                                                             # a first-batch pair under the final recipe
    x = reg[p["srx"]]
    p["final"] = dict(t2=float(x["t2_x_floor_new"]), t3=float(x["t3_x_floor_new"]),
                      b2=float(x["t2_bg_new"]), b3=float(x["t3_bg_new"]))
    p["final"]["pass"] = rule(*p["final"].values())
    assert p["final"]["pass"] == (x["pair_new"] == "pass")
conv = [p for p in f1 + f2 if not p["mint"]]
mint = [p for p in f1 + f2 if p["mint"]]
assert (len(conv), sum(p["pass"] for p in conv)) == (num("conv_n"), num("conv_pass"))
assert all(p["final"]["pass"] == p["pass"] for p in f1 if not p["mint"])   # the final recipe keeps 9 of 10
assert (len(mint), sum(p["final"]["pass"] if p["batch"] == 1 else p["pass"] for p in mint)) == (num("mint_n"), num("mint_pass"))
# the three fixes, before and after: the worse of the two tracks, x floor
ba = {(x["srx"], x["track"]): x for x in cct("before_after_mask_gw.tsv")}
s0 = {(x["srx"], x["track"]): x for x in cct("fresh_step0_verdict.tsv")}
worst = lambda d, srx, col: max(float(d[(srx, t)][col]) for t in (T2, T3))
def fix(srx, before, after):
    return dict(rl[srx], before=before, after=after)
fixes = {"mask": [fix(s, worst(ba, s, "nmse_over_floor_before"), worst(ba, s, "nmse_over_floor_after"))
                  for s in ("SRX3322641", "SRX2410031")],
         "d": [fix(s, worst(ba, s, "nmse_over_floor_after"), worst(s0, s, "nmse_over_floor"))
               for s in ("SRX3322800", "SRX6367365", "SRX7267241")],
         "span": [fix(s, max(float(reg[s]["t2_x_floor_old"]), float(reg[s]["t3_x_floor_old"])),
                      max(float(reg[s]["t2_x_floor_new"]), float(reg[s]["t3_x_floor_new"]))) for s in ("SRX11167171",)]}
assert round(float(ba[("SRX3322641", T3)]["nmse_over_floor_after"]), 2) == 0.92 and \
       round(float(ba[("SRX2410031", T3)]["nmse_over_floor_after"]), 2) == 0.53     # the track 3 values VISION.md quotes
assert f"{float(reg['SRX11167171']['t2_x_floor_old']):.2f}" == "1.22" and f"{float(reg['SRX11167171']['t2_x_floor_new']):.2f}" == "0.48"
# the kept ChIP-Atlas ChIP-seq and control measurements: Mint-ChIP-seq and variable read length
kr = cct("fresh2_kept_readlength.tsv")
var = [x for x in kr if x["variable_read_length"] == "1"]
strong = [x for x in var if x["mean_mate_length"] and abs(float(x["mean_mate_length"]) / float(x["read_length_ca"]) - 1) > num("var_strong_pct") / 100]
assert (len(kr), sum(int(x["mint_text"]) for x in kr), len(var), round(100 * len(var) / len(kr), 1), len(strong)) == (
    num("ca_chip"), num("mint_kept"), num("var_n"), num("var_pct"), num("var_strong"))
# ruling 21 (VISION.md section 7, item 8): the residual differences of track 3 on the conventional fresh pairs
cs = {p["srx"] for p in conv}
res = [x for name in ("fresh_metrics.tsv", "fresh2_metrics.tsv") for x in cct(name) if x["track"] == T3 and x["srx"] in cs]
assert len(res) == len(conv) == num("conv_n")
bg = sorted(float(x["bg_varmean_ratio"]) for x in res)
ms_ = sorted(float(x["mass_ratio_peak"]) for x in res)
assert sum(v > 1 for v in bg) == num("res_bg_n") and sum(v < 1 for v in ms_) == num("res_mass_n")
assert max(res, key=lambda x: float(x["bg_varmean_ratio"]))["srx"] == "SRX2156897"   # the defective reference
assert (round(bg[0], 2), round(bg[-2], 2)) == (num("res_bg_lo"), num("res_bg_hi"))     # the nine with a sound reference
assert round(ms_[len(ms_) // 2 - 1] / 2 + ms_[len(ms_) // 2] / 2, 2) == num("res_mass_med")
# ruling 21 (VISION.md section 8): the anchor allocation, from the assay classes
anc_chip = [a for a, x in assay.items() if x["testable_bam"] and a not in CUT and a != "control"]
assert len(anc_chip) * num("anc_min") + len(only_ca) * num("anc_hi") == num("anc_n")
# ---- check 7: the source-detection test (VISION.md section 8) and the paired-end count (status block) ----
# Every AUC on the result slide is recomputed from the source-detection tables, and the paired-end count from
# the ChIP-Atlas layout column of the kept-measurement table.
assert (sum(x["layout_ca"] == "PE" for x in kr), f"{100 * sum(x['layout_ca'] == 'PE' for x in kr) / len(kr):.1f}%") == (
    num("pe_kept"), c["pe_kept_pct"])
sds = {(x["W"], x["comparison"]): x for x in cct("srcdet_auc_summary.tsv")
       if x["fset"] == "norm" and x["method"] == "lr" and x["stratum"] == "all"}
for comp, k in (("ctrl_a_halves", "null"), ("main", "main"), ("ctrl_b_countspace", "conv"), ("ctrl_c_pipeline", "pipe")):
    for W, ab in (("100", "a"), ("1000", "b")):
        x = sds[(W, comp)]
        assert int(x["count"]) == num("sd_pairs") and f"{float(x['median']):.3f}" == c[f"sd_{k}_{ab}"], (comp, W)
lopo = [x for x in cct("srcdet_auc_lopo.tsv") if x["comparison"] == "main" and x["fset"] == "norm" and x["method"] == "lr"
        and x["group"] == "main" and x["stratum"] == "all"]
for lay in ("SE", "PE"):
    for W, ab in (("100", "a"), ("1000", "b")):
        v = sorted(float(x["auc"]) for x in lopo if x["W"] == W and x["layout"] == lay)
        assert len(v) == num(f"sd_{lay.lower()}_n")
        assert f"{(v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2:.3f}" == c[f"sd_{lay.lower()}_{ab}"], (lay, W)
lyt = {x["W"]: x for x in cct("srcdet_layout.tsv") if x["fset"] == "norm"}
assert (f"{float(lyt['100']['auc_pooled']):.3f}", f"{float(lyt['1000']['auc_pooled']):.3f}") == (c["sd_lay_a"], c["sd_lay_b"])
for W, ab in (("100", "a"), ("1000", "b")):
    v = sorted(float(x["auc"]) for x in cct("srcdet_within.tsv")
               if x["W"] == W and x["fset"] == "norm" and x["comparison"] == "ctrl_d_between_experiments")
    assert len(v) == num("sd_two_n") and f"{(v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2:.3f}" == c[f"sd_two_{ab}"], W
ch = sorted(float(x["auc"]) for x in cct("srcdet_chrom_auc.tsv") if x["comparison"] == "main" and x["fset"] == "norm" and x["group"] == "main")
assert f"{(ch[(len(ch) - 1) // 2] + ch[len(ch) // 2]) / 2:.3f}" == c["sd_chrom"]
# ---- check 8: the third round, the mate-aware step (VISION.md sections 4, 7, 8 and 14) ------------------
# Every verdict of the third fresh batch and of the two extra checks is recomputed from the frozen rule; the
# source-detection values before and after the fix, the bigWig sizes and the kept-control count are recomputed.
for name in ("matefix_fresh3_pairs.tsv", "matefix_control_pairs.tsv", "matefix_varlen_pairs.tsv"):
    for x in cct(name):
        rl[x["srx"]] = dict(assay=x["assay"], layout=x["layout"], rl=int(float(x["read_length"])),
                            mint=x.get("enc_assay_title") == "Mint-ChIP-seq")
f3 = pairs("matefix_fresh3_verdict.tsv", batch=3)
assert not any(p["mint"] for p in f3)
f3pe = [p for p in f3 if p["layout"] == "PE"]
assert (len(f3), sum(p["pass"] for p in f3), len(f3pe), sum(p["pass"] for p in f3pe)) == tuple(
    num(k) for k in ("f3_n", "f3_pass", "f3_pe_n", "f3_pe_pass"))
conv3 = conv + f3                                                        # conventional ChIP-seq over three fresh batches
assert (len(conv3), sum(p["pass"] for p in conv3)) == (num("conv3_n"), num("conv3_pass"))
ctf = [p for p in f3 if not p["pass"]]
assert len(ctf) == 1 and ctf[0]["assay"] == "CTCF" and f"{ctf[0]['t3']:.2f}" == c["ctcf_fail"]
ctl = pairs("matefix_control_verdict.tsv")
assert (len(ctl), sum(p["pass"] for p in ctl)) == (num("ctl_n"), num("ctl_pass"))
vl = pairs("matefix_varlen_verdict.tsv")
assert (len(vl), sum(p["t2"] <= 1 and lo_bg <= p["b2"] <= hi_bg for p in vl), sum(p["pass"] for p in vl)) == (num("vl_n"), num("vl_t2"), num("vl_pass"))
assert sorted(f"{p['b3']:.2f}" for p in vl if not p["pass"]) == [c["vl_bg_a"], c["vl_bg_b"]]
mfa = {(x["comparison"], x["method"], x["layout"], x["W"]): x for x in cct("matefix_srcdet_auc.tsv")}
for lay in ("PE", "SE"):
    for W, ab in (("100", "a"), ("1000", "b")):
        x = mfa[("main", "lr", lay, W)]
        assert f"{float(x['auc_median_before']):.3f}" == c[f"sd_{lay.lower()}_{ab}"]          # the first run, unchanged
        assert f"{float(x['auc_median_after']):.3f}" == c[f"sd2_{lay.lower()}_{ab}"]
for W, ab in (("100", "a"), ("1000", "b")):
    assert f"{float(mfa[('ctrl_b_countspace', 'lr', 'PE', W)]['auc_median_after']):.3f}" == c[f"sd2_conv_{ab}"]
mfc = {(x["comparison"], x["layout"]): x for x in cct("matefix_srcdet_chrom.tsv")}
lay_of = {x["srx"]: x["layout"] for x in cct("srcdet_pairs.tsv")}
chm = [x for x in cct("srcdet_chrom_auc.tsv") if x["comparison"] == "main" and x["fset"] == "norm" and x["group"] == "main"]
for lay in ("PE", "SE"):
    v = sorted(float(x["auc"]) for x in chm if lay_of[x["srx"]] == lay)
    med = (v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2               # recomputed from the first-run table
    assert f"{med:.3f}" == f"{float(mfc[('main', lay)]['before']):.3f}" == c[f"sd_chr_{lay.lower()}"], lay
    assert f"{float(mfc[('main', lay)]['after']):.3f}" == c[f"sd2_chr_{lay.lower()}"], lay
shr = {(x["W"], x["feature"], x["layout"], x["when"]): x for x in cct("matefix_srcdet_shares.tsv")}
ex = lambda w: float(shr[("1000", "odd", "PE", w)]["converted"]) - float(shr[("1000", "odd", "PE", w)]["reference"])
assert f"{round(100 * (1 - ex('after') / ex('before')))}%" == c["odd_fall"]
f3s = {x["srx"]: x for x in cct("matefix_fresh3_srcdet.tsv") if x["W"] == "1000" and x["comparison"] == "main"}
f3a = {f3s[s]["assay"]: f"{float(f3s[s]['auc_lr']):.2f}" for s in f3s if f3s[s]["layout"] == "PE" and f3s[s]["assay"] in ("CTCF", "POLR2A")}
assert (f3a["CTCF"], f3a["POLR2A"]) == (c["f3_ctcf_auc"], c["f3_pol_auc"])
dts = [x for name in ("matefix_fresh3_dtable.tsv", "matefix_control_dtable.tsv", "matefix_varlen_dtable.tsv") for x in cct(name)]
assert (sum(x["d_route"] == "C" for x in dts), len(dts)) == (num("streams_fail"), num("streams_n"))
bw = {}
for name in ("dev_pairs.tsv", "heldout_list.tsv", "fresh_list.tsv", "fresh2_list.tsv", "matefix_fresh3_pairs.tsv", "matefix_control_pairs.tsv"):
    for x in cct(name):
        if x.get("ca_bw_bytes"):
            bw[x["srx"]] = int(float(x["ca_bw_bytes"]))
bv = sorted(bw.values())
bmed = (bv[(len(bv) - 1) // 2] + bv[len(bv) // 2]) / 2
assert (len(bv), round(bv[0] / 1e6), round(bv[-1] / 1e6), round(bmed / 1e6)) == tuple(num(k) for k in ("bw_n", "bw_lo", "bw_hi", "bw_med"))
assert round(num("pool_ca") * num("bw_med") / 1e6, 1) == num("mirror_tb")
assert sum(x["assay"] == "control" for x in kr) == num("ctl_kept") == sum(assay["control"][b][2] for b in B)
assert assay["control"]["test"][2] == num("ctl_test")
assert num("ca_chip") - num("var_strong") == num("conv_kept")                  # agent decision al: 6 tracks dropped
k_ = {"held": held, "fresh": f1 + f2, "fixes": fixes, "f3": f3}

r["sum"] = {"red_kept": red["panel"] - red["removed"],         # computed here, shown on slides
            "pool_kept_bam_pct": None}
del r["sum"]["pool_kept_bam_pct"]

data = {"c": c, "r": r, "m": ms, "w": w, "f": f, "k": k_, "mx": {"A": mx["A"], "B": mx["B"]}}

# ---- the manifest: every file read, plus this script and the source page ----------
src_path = HERE / "deck_src.html"
read += [pathlib.Path(__file__).resolve(), HERE / "reduce.py", HERE / "build_matrix.py", src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
           for p in read}

# bytes in, bytes out: UTF-8 and "\n" on every platform, so the build is byte-stable
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
for k in re.findall(r"\b[CV]\('([A-Za-z0-9_]+)'\)", src):     # constants the render code reads
    assert k in c, f"render code reads an unknown constant: {k}"


def data_span(m):
    k = m.group(1)
    path = k if k.startswith(("r.", "m.", "w.", "f.", "k.")) else "c." + k
    node = data
    for part in path.split("."):
        assert part in node, f"##{k}##: no such DATA path"
        node = node[part]
    return f'<span data-k="{path}"></span>'


src = re.sub(r"##([A-Za-z0-9_. +]+)##", data_span, src)
src = re.sub(r"@@(.+?)@@", r'<span class="nm" data-src="literal">\1</span>', src)
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":"), sort_keys=True))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s), {len(c)} constants checked")
