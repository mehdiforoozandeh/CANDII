"""gaze4: match each EIC cell type to one ENCODE RNA-seq experiment and download its gene quantifications.

    python rna_match.py            (network I/O only; runs on the Solar head node)
For each EIC cell type (train and val rows only; blind rows dropped at the table read):
  1. read the biosample term and the donors of its EIC experiments from the ENCODE portal;
  2. search released total / polyA plus RNA-seq experiments with the same biosample term;
  3. rank: same donor > term only; untreated and unmodified > other; no disease in the summary > disease;
     same biosample > not; replicated > not; polyA plus > total; newer > older;
  4. download the GRCh38 gene quantification tsv of each biological replicate (newest GENCODE version).
Outputs in /project/compbio-lab/mfa76/gaze4_rna/rna/: <ENCFF>.tsv, match.json, downloads.tsv, candidates.json
"""
import csv, hashlib, json, sys, time, urllib.parse, urllib.request
from collections import defaultdict
from pathlib import Path

T = Path("/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/tables_solar")
OUT = Path("/project/compbio-lab/mfa76/gaze4_rna/rna"); OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://www.encodeproject.org"
UA = "epigenome-research-script/1.0 (academic analysis; python-urllib)"


def get(path, raw=False, tries=4):
    url = path if path.startswith("http") else BASE + path
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                b = r.read()
            return b if raw else json.loads(b)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return b"" if raw else {"@graph": []}
            time.sleep(3 * (k + 1))
        except Exception:
            time.sleep(3 * (k + 1))
    raise RuntimeError("failed " + url)


def q(params):
    return "/search/?" + urllib.parse.urlencode(params, doseq=True)


def main():
    rs = [r for r in csv.DictReader(open(T / "measurements.tsv"), delimiter="\t")
          if r["in_eic"] in ("train", "val") and r["unit"] == "pooled" and r["arm_knob"] == "" and r["assay"] != "chipseq-control"]
    cells = defaultdict(list)
    for r in rs:
        cells[r["cell"]].append(r)
    match, cands, dl = {}, {}, []
    for c in sorted(cells):
        donors = sorted({r["donor"] for r in cells[c]})
        # biosample term and biosamples of the EIC experiments of this cell
        terms, eic_bs, eic_don = defaultdict(int), set(), set()
        for r in cells[c]:
            e = get(f"/experiments/{r['experiment']}/?frame=embedded&format=json")
            terms[e.get("biosample_ontology", {}).get("term_name", "")] += 1
            for rep in e.get("replicates", []):
                b = rep.get("library", {}).get("biosample", {})
                eic_bs.add(b.get("accession", "")); d = b.get("donor", {})
                eic_don.add(d.get("accession", "") if isinstance(d, dict) else d.split("/")[-2])
        term = max(terms, key=terms.get)
        res = get(q({"type": "Experiment", "assay_title": ["total RNA-seq", "polyA plus RNA-seq"], "status": "released",
                     "biosample_ontology.term_name": term, "format": "json", "limit": "all", "frame": "embedded"}))["@graph"]
        cl = []
        for e in res:
            bs = [rep.get("library", {}).get("biosample", {}) for rep in e.get("replicates", [])]
            dons = set()
            for b in bs:
                d = b.get("donor", {})
                dons.add(d.get("accession", "") if isinstance(d, dict) else str(d).split("/")[-2])
            treated = any(b.get("treatments") for b in bs) or any(b.get("genetic_modifications") or b.get("applied_modifications") for b in bs)
            summ = e.get("biosample_summary", "")
            sub = any(b.get("subcellular_fraction_term_name") for b in bs)
            fs = [f for f in e.get("files", []) if isinstance(f, dict) and f.get("output_type") == "gene quantifications"
                  and f.get("assembly") == "GRCh38" and f.get("status") == "released" and f.get("file_format") == "tsv"]
            breps = sorted({rep.get("biological_replicate_number") for rep in e.get("replicates", [])})
            cl.append({"experiment": e["accession"], "assay_title": e.get("assay_title"), "lab": e.get("lab", {}).get("title"),
                       "donors": sorted(dons), "biosamples": sorted(b.get("accession", "") for b in bs), "summary": summ,
                       "same_donor": bool(dons & eic_don), "same_biosample": bool({b.get("accession") for b in bs} & eic_bs),
                       "treated_or_modified": bool(treated), "subcellular": bool(sub), "n_bioreps": len(breps), "n_quant_files": len(fs),
                       "date_released": e.get("date_released"), "life_stage_age": sorted({str(b.get("life_stage")) + ":" + str(b.get("age")) for b in bs}),
                       "files": [{"acc": f["accession"], "annot": f.get("genome_annotation"), "bioreps": f.get("biological_replicates"),
                                  "md5": f.get("md5sum"), "href": f.get("href"), "size": f.get("file_size"),
                                  "date": f.get("date_created"), "techreps": f.get("technical_replicates")} for f in fs]})
        cands[c] = {"term": term, "eic_donors": sorted(eic_don), "table_donors": donors, "candidates": cl}
        ok = [x for x in cl if x["n_quant_files"] > 0 and not x["subcellular"]]
        ok.sort(key=lambda x: (x["same_donor"], not x["treated_or_modified"], " with " not in x["summary"].split(";")[0], x["same_biosample"], min(x["n_bioreps"], 2),
                               x["assay_title"] == "polyA plus RNA-seq", x["date_released"] or ""), reverse=True)
        if not ok:
            match[c] = {"term": term, "quality": "none", "n_candidates": len(cl)}
            print(c, term, "NONE", len(cl), flush=True); continue
        m = ok[0]
        ver = lambda f: int((f["annot"] or "V0").lstrip("V").split()[0]) if (f["annot"] or "V0").lstrip("V").split()[0].isdigit() else 0
        best = max(ver(f) for f in m["files"])
        byrep = {}
        for f in sorted(m["files"], key=lambda f: f["date"] or ""):
            if ver(f) == best:
                byrep[tuple(f["bioreps"])] = f      # newest file per biological replicate
        files = list(byrep.values())
        for f in files:
            p = OUT / (f["acc"] + ".tsv")
            if not p.exists():
                b = get(BASE + f["href"], raw=True); p.write_bytes(b)
            md5 = hashlib.md5(p.read_bytes()).hexdigest()
            dl.append({"cell": c, "term": term, "experiment": m["experiment"], "file": f["acc"], "assay_title": m["assay_title"], "lab": m["lab"],
                       "match_quality": "same donor" if m["same_donor"] else "same term only", "same_biosample": int(m["same_biosample"]),
                       "treated_or_modified": int(m["treated_or_modified"]), "rna_donors": ";".join(m["donors"]), "eic_donors": ";".join(sorted(eic_don)),
                       "n_bioreps_experiment": m["n_bioreps"], "file_bioreps": ";".join(map(str, f["bioreps"])), "annotation": f["annot"],
                       "url": BASE + f["href"], "date_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "bytes": p.stat().st_size,
                       "md5_portal": f["md5"], "md5_file": md5, "md5_ok": int(md5 == f["md5"]), "summary": m["summary"]})
        match[c] = {"term": term, "quality": "same donor" if m["same_donor"] else "same term only", **{k: m[k] for k in m if k != "files"},
                    "files": [f["acc"] for f in files], "annot": "V%d" % best, "n_candidates": len(cl)}
        print(c, term, match[c]["quality"], m["experiment"], m["assay_title"], m["lab"], len(files), "treated" if m["treated_or_modified"] else "", flush=True)
    (OUT / "match.json").write_text(json.dumps(match, indent=1))
    (OUT / "candidates.json").write_text(json.dumps(cands, indent=1))
    with open(OUT / "downloads.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dl[0]), delimiter="\t"); w.writeheader(); w.writerows(dl)
    print("DONE", len(match), sum(1 for m in match.values() if m["quality"] != "none"))


if __name__ == "__main__":
    sys.exit(main())
