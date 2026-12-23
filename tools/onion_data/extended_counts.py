"""t400 -- the EIC counts under the ENCODE counting convention (SPEC.md sections 4 and 8).

    python extended_counts.py fraglen --tables <eic_v1_2> --xcor-root <work root> \\
        --side-table <eic_v1_fraglen.tsv> --out <ext.tsv>
    python extended_counts.py run --measurement <id> --measurements <eic_v1_2 dirs> \\
        --ext-table <ext.tsv> --work-root <prefix> [--testbed-root <dir>] --out <store root>
    python extended_counts.py verify --out <store root>/<id>
    python extended_counts.py macs2gate --counts <store root>/<id>/counts.h5 \\
        --bdg <NAME_treat_pileup.bdg> --out <gate.json>
    python extended_counts.py tables --tables <eic_v1_2> --store <store root> \\
        --ext-table <ext.tsv> --out <new tables dir>

COUNT RULE (EXT_RULE). Each tagAlign line is one read (BED mode; paired-end mates one by one, as
chip-seq-pipeline2 calls MACS2). MACS2 places a read at `start` on strand `+` and at `end` on
strand `-` and covers the fragment `[pos + shift, pos + shift + extsize)` (`+`) or
`[pos - shift - extsize, pos - shift)` (`-`), start clipped at 0. The value of 25 bp bin i is the
number of fragments that cover its centre base `25 i + 12`, i.e. MACS2's treatment pileup without
`--SPMR` (`macs2 callpeak -f BED --nomodel --shift S --extsize D --keep-dup all -B`) sampled at the
bin centre. It is an integer, so the count likelihoods stay on integers. Per assay class:
  ChIP-seq histone and control: shift 0, extsize = fraglen (`--shift 0 --extsize fraglen`);
  ATAC-seq: shift -75, extsize 150 (the tagAlign already carries the Tn5 shift,
    `align_views.TN5_AWK`, so no second shift is applied);
  DNase-seq: shift -75, extsize 150 on the 5' end (PI ruling 19).
The grid and the chromosome set are those of the measurement's `eic_v1_2` files
(`read_starts.reference_grids`). The scan is `read_starts.scan(..., ext=(shift, extsize))`.

FRAGLEN (`fraglen`, one row per measurement of `--tables`, column `source` says which rule):
  0. `published`: a run staged from ENCODE's own alignment (stage_published_bams.py) carries
     ENCODE's published cross-correlation frag_len per replicate in its `arm.json`; it wins over
     every rule below (PI ruling 2026-12-20), with the same run-arm and pooled-mean rules as 1.
  1. `xcor`: the chip-seq-pipeline2 cross-correlation estimate of the measurement's own pipeline
     run, `<xcor root>/onion/work/<experiment>/<run arm>/rep<i>.xcor.qc` (column 3, first value).
     Run arm = the measurement's arm when it was a pipeline run (`base`, `crop36`, `crop50`, `se`),
     else `base` (the derived views `depth*`, `mapq*`, `nodedup`, `abproxy*`, `pe` keep their
     library's fragment length). Unit `pooled`: the rounded mean over replicates
     (`align_views.chip_fraglen`, chip.wdl); unit `br<i>...`: replicate i.
  2. `table`: the row's own `frag_len` (the testbed rows, from t112).
  3. `side_table`: a usable `frag_len_estimated` of `--side-table` for the measurement, or for
     its experiment's pooled base view (`signal_from_counts.fraglen_drop_reason`).
  4. control rows: the rounded mean of rule 1-3 fraglen of the pooled base views of every ChIP-seq
     experiment whose base rows name a view of this control experiment (MACS2 extends a control
     by its treatment's `--extsize`; one control serves several treatments, so the mean).
  5. `assay_median`: the median over the assay's experiments of their pooled base fraglen;
     controls with no treatment: the median over all ChIP-seq experiments.

GATES. `run` rebuilds the `eic_v1_2` overlap counts in the same scan and compares them with the
stored files on every bin (`read_starts.gate`, D9): the read set is the one behind `eic_v1_2`.
Any differing bin gives exit 1, after the files are written. `macs2gate` compares a written
`counts.h5` with a real MACS2 treat_pileup bedGraph, sampled at every bin centre (exact), and also
reports how far the bin mean of the bedGraph is from the stored value.

STORE. `<out>/<id>/counts.h5`, `pr1.h5`, `pr2.h5` in the `eic_v1_2` layout (one uint32 dataset per
chromosome, `align_views.write_h5`), attrs of the reference file with `counting_rule = EXT_RULE`,
`ext_shift`, `ext_extsize`, `fraglen_source`; `provenance.json` with the read files, the ext row,
every output's sha256 and the overlap gate. `tables` writes a new tables version: `eic_v1_2` with
only `counts_path` and `sha256` changed, plus `ext.tsv`, `CHANGES.md` and `build_info.json`.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import statistics
import sys
import time
from pathlib import Path

import h5py
import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
# NOT TOOLS / "onion_eval": that directory holds ladder.py, which shadows the tools/t118 `ladder`
# package that minicandi.contract imports, and the shadowing breaks any process that resolves
# imports afresh from this sys.path (a spawned DataLoader worker). Import its modules through the
# package instead, as `onion_eval.<module>`.
for _p in (TOOLS, TOOLS / "t112"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from onion_data import align_views as AV  # noqa: E402
from onion_data import read_starts as RS  # noqa: E402

RES = RS.RES
SCHEMA = 1
EXT_RULE = ("ENCODE/MACS2 rule: per tagAlign line (BED mode), MACS2 position start(+)/end(-), "
            "fragment +[pos+shift,pos+shift+extsize) -[pos-shift-extsize,pos-shift), start >= 0; "
            "bin i = fragments covering base 25*i+12 (treat_pileup without --SPMR at the bin "
            "centre); ChIP shift 0 extsize fraglen; ATAC (Tn5-shifted tagAlign) and DNase shift "
            "-75 extsize 150; grid floor(len/25)")
CHIP = ("narrow_histone", "broad_histone", "control")
ACCESS = ("accessibility_atac", "accessibility_dnase")
ACCESS_SHIFT, ACCESS_EXTSIZE = -75, 150
#: arms that were their own pipeline runs (their own xcor.qc); every other arm reads `base`
RUN_ARMS = ("base", "crop36", "crop50", "se")
EXT_COLUMNS = ("measurement_id", "experiment", "assay", "assay_class", "unit", "arm", "shift",
               "extsize", "source", "detail")
FILES = {"counts.h5": "counts", "pr1.h5": "pr1", "pr2.h5": "pr2"}


# --------------------------------------------------------------------------- fraglen

def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, columns) -> None:
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(columns), delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def arm_of(mid: str) -> str:
    return mid.split(".")[-1]


def xcor_reps(xcor_root, experiment: str, run_arm: str) -> dict:
    """{replicate number: fraglen} from `<root>/onion/work/<exp>/<run arm>/rep<i>.xcor.qc`."""
    run = Path(xcor_root) / "onion" / "work" / experiment / run_arm
    out = {}
    for p in sorted(run.glob("rep*.xcor.qc")) if run.is_dir() else []:
        m = re.fullmatch(r"rep(\d+)\.xcor\.qc", p.name)
        f = p.read_text().split("\n")[0].split("\t")
        if m and len(f) >= 3 and f[2].strip():
            out[int(m.group(1))] = int(float(f[2].split(",")[0]))
    return out


def published_reps(xcor_root, experiment: str, run_arm: str) -> dict:
    """{replicate number: fraglen} that ENCODE PUBLISHED with a fetched alignment, from the run's
    `arm.json` (`reps[].published_qc.frag_len`, written by stage_published_bams.py). PI ruling
    2026-12-20: a measurement whose counts come from a fetched alignment uses this value, never
    our own xcor. Empty when the run was not fetched or any replicate lacks a value."""
    aj = Path(xcor_root) / "onion" / "work" / experiment / run_arm / "arm.json"
    if not aj.is_file():
        return {}
    reps = json.loads(aj.read_text()).get("reps") or []
    vals = {int(r["rep"]): (r.get("published_qc") or {}).get("frag_len") for r in reps}
    if not vals or not all(vals.values()):
        return {}
    return {k: int(round(float(v))) for k, v in vals.items()}


def pipeline_rep(xcor_root, experiment: str, run_arm: str, bio: int, table_bios, n_reps: int) -> int:
    """The pipeline replicate index (`rep<k>`) of biological replicate `bio` in a run.

    fastq_uniform.unit_reps numbers a run's replicates 1..n over the SORTED biological replicate
    numbers, and align_views names the views `br<bio>`; so `br3` of a run over replicates {1, 3}
    is `rep2`. The run's `arm.json` (`reps: [{rep, bio_rep}]`) decides when it is there. Else the
    rank of `bio` among the table's `br` numbers of the experiment, when the table lists as many
    replicates as the run has; else `bio` itself (the old rule)."""
    aj = Path(xcor_root) / "onion" / "work" / experiment / run_arm / "arm.json"
    if aj.is_file():
        for r in json.loads(aj.read_text()).get("reps") or []:
            if r.get("bio_rep") is not None and int(r["bio_rep"]) == bio:
                return int(r["rep"])
    bios = sorted(set(table_bios))
    if bio in bios and len(bios) == n_reps:
        return bios.index(bio) + 1
    return bio


def chip_mean(vals) -> int:
    """chip.wdl's pooled fragment length: the rounded mean (`align_views.chip_fraglen`)."""
    return int(round(sum(vals) / len(vals)))


def fraglen_rows(tables, xcor_root, side_table=None) -> list[dict]:
    """One ext row per measurement of `tables` (module doc, FRAGLEN)."""
    from onion_eval.signal_from_counts import load_fraglen_table
    rows = read_tsv(Path(tables) / "measurements.tsv")
    side = load_fraglen_table(side_table) if side_table else {}
    by_id = {r["measurement_id"]: r for r in rows}
    br_bios: dict[tuple, set] = {}
    for r in rows:
        m = re.fullmatch(r"br(\d+)", r["unit"])
        if m:
            br_bios.setdefault((r["experiment"], r.get("layer", "")), set()).add(int(m.group(1)))

    def own(r) -> tuple[int | None, str, str]:
        exp, unit, arm = r["experiment"], r["unit"], arm_of(r["measurement_id"])
        run_arm = arm if arm in RUN_ARMS else "base"
        how = "published"
        reps = published_reps(xcor_root, exp, run_arm) if xcor_root else {}
        if not reps and run_arm != "base" and xcor_root:
            reps = published_reps(xcor_root, exp, "base")
            run_arm = "base" if reps else run_arm
        if not reps:
            how = "xcor"
            reps = xcor_reps(xcor_root, exp, run_arm) if xcor_root else {}
            if not reps and run_arm != "base" and xcor_root:
                reps, run_arm = xcor_reps(xcor_root, exp, "base"), "base"
        if reps:
            m = re.match(r"br(\d+)", unit)
            k = pipeline_rep(xcor_root, exp, run_arm, int(m.group(1)),
                             br_bios.get((exp, r.get("layer", "")), ()), len(reps)) if m else None
            if m and k in reps:
                return reps[k], how, f"{run_arm}/rep{k}"
            if not m:
                v = [reps[k] for k in sorted(reps)]
                return chip_mean(v), how, f"{run_arm} mean of {v}"
        if (r.get("frag_len") or "").strip():
            return int(round(float(r["frag_len"]))), "table", "frag_len column"
        for key in (r["measurement_id"], f"{exp}.pooled.{r['layer']}.base",
                    f"{exp}.pooled.uniform.base"):
            est = side.get(key)
            if est is not None and not est["drop_reason"]:
                return (int(round(float(est["frag_len_estimated"]))), "side_table",
                        f"{key}: {est.get('estimate_kind') or ''}")
        return None, "", ""

    ext = {}
    # treatments first: their pooled base fraglen per experiment feeds the controls and medians
    exp_fl: dict[str, int] = {}
    for r in rows:
        if r["assay_class"] in ACCESS:
            ext[r["measurement_id"]] = (ACCESS_SHIFT, ACCESS_EXTSIZE, "access_fixed",
                                        "--shift -75 --extsize 150")
        elif r["assay_class"] in ("narrow_histone", "broad_histone"):
            fl, src, det = own(r)
            if fl is not None:
                ext[r["measurement_id"]] = (0, fl, src, det)
                if r["unit"] == "pooled" and arm_of(r["measurement_id"]) == "base":
                    exp_fl.setdefault(r["experiment"], fl)
        elif r["assay_class"] not in CHIP:
            raise SystemExit(f"{r['measurement_id']}: unknown assay_class {r['assay_class']!r}")
    # experiments with no pooled base fraglen: any of their rows
    for r in rows:
        mid = r["measurement_id"]
        if r["experiment"] not in exp_fl and mid in ext and r["assay_class"] not in ACCESS:
            exp_fl[r["experiment"]] = ext[mid][1]
    assay_of = {r["experiment"]: r["assay"] for r in rows}
    per_assay: dict[str, list[int]] = {}
    for e, fl in exp_fl.items():
        per_assay.setdefault(assay_of[e], []).append(fl)
    all_chip = sorted(exp_fl.values())
    # controls: the treatments that name a view of the control experiment
    ctl_users: dict[str, set[str]] = {}
    for r in rows:
        c = r.get("control_measurement_id") or ""
        if c and c in by_id and r["assay_class"] in ("narrow_histone", "broad_histone"):
            ctl_users.setdefault(by_id[c]["experiment"], set()).add(r["experiment"])
    out = []
    for r in rows:
        mid = r["measurement_id"]
        if mid not in ext and r["assay_class"] == "control":
            users = sorted(e for e in ctl_users.get(r["experiment"], ()) if e in exp_fl)
            if users:
                v = [exp_fl[e] for e in users]
                ext[mid] = (0, chip_mean(v), "control_mean",
                            f"mean over {len(users)} treatments: {','.join(users)}")
            else:
                ext[mid] = (0, int(round(statistics.median(all_chip))), "assay_median",
                            f"control with no treatment: median of {len(all_chip)} ChIP-seq exps")
        elif mid not in ext:
            v = per_assay.get(r["assay"])
            if not v:
                raise SystemExit(f"{mid}: no fraglen by any rule")
            ext[mid] = (0, int(round(statistics.median(v))), "assay_median",
                        f"median of {len(v)} {r['assay']} experiments")
        shift, size, src, det = ext[mid]
        out.append({"measurement_id": mid, "experiment": r["experiment"], "assay": r["assay"],
                    "assay_class": r["assay_class"], "unit": r["unit"], "arm": arm_of(mid),
                    "shift": shift, "extsize": size, "source": src, "detail": det})
    return out


def load_ext(path) -> dict:
    return {r["measurement_id"]: r for r in read_tsv(path)}


# --------------------------------------------------------------------------- run

def run(measurement: str, measurements, ext_table, work_root, out, testbed_root=None) -> int:
    t0 = time.time()
    row = load_ext(ext_table).get(measurement)
    if row is None:
        raise SystemExit(f"{measurement}: not in {ext_table}")
    shift, size = int(row["shift"]), int(row["extsize"])
    mdir = Path(measurements) / measurement
    prov_in = json.loads((mdir / "provenance.json").read_text())
    reads = RS.halves_paths(prov_in, work_root, testbed_root)
    grids = RS.reference_grids(mdir)
    odir = Path(out) / measurement
    odir.mkdir(parents=True, exist_ok=True)

    # reach: an overlap box never leaves 8 bins of its start bin for reads <= 175 bp
    res = {h: RS.scan(reads[h], grids[f"{h}.h5"], reach=RS.REACH, ext=(shift, size))
           for h in RS.HALVES}
    sizes = grids["counts.h5"]
    res["counts"] = {k: {c: res["pr1"][k][c] + res["pr2"][k][c] for c in sizes}
                     for k in ("extended", "overlap")}
    res["counts"].update({k: res["pr1"][k] + res["pr2"][k]
                          for k in ("n_lines", "n_main", "n_off_grid")})

    outputs, n_diff = {}, 0
    for name, which in FILES.items():
        r = res[which]
        g = RS.gate(r["overlap"], mdir / name)
        n_diff += g["n_differing"]
        with h5py.File(mdir / name, "r") as f:
            attrs = dict(f.attrs)
        attrs.update({"counting_rule": EXT_RULE, "ext_shift": shift, "ext_extsize": size,
                      "fraglen_source": row["source"], "measurement_id": measurement})
        tmp = odir / (name + ".tmp")
        AV.write_h5(tmp, r["extended"], attrs, np.uint32)
        os.replace(tmp, odir / name)
        tot = int(sum(int(v.sum()) for v in r["extended"].values()))
        outputs[name] = {"sha256": RS.sha256_file(odir / name), "overlap_gate": g,
                         "n_lines": int(r["n_lines"]), "n_main": int(r["n_main"]),
                         "sum_extended": tot,
                         "sum_overlap": int(sum(int(v.sum()) for v in r["overlap"].values()))}
    prov = {"schema": SCHEMA, "measurement_id": measurement, "measurements": str(measurements),
            "source_provenance": str(mdir / "provenance.json"),
            "lines_per_fragment": prov_in.get("lines_per_fragment"), "read_files": reads,
            "count_rule": EXT_RULE, "ablation_count_rule": RS.COUNT_RULE,
            "ext": {k: row[k] for k in ("assay_class", "shift", "extsize", "source", "detail")},
            "ext_table": str(ext_table), "ext_table_sha256": RS.sha256_file(ext_table),
            "outputs": outputs, "gate_passed": n_diff == 0,
            "wall_s": round(time.time() - t0, 1), "peak_rss_kb": RS._peak_rss_kb(),
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    tmp = odir / "provenance.json.tmp"
    tmp.write_text(json.dumps(prov, indent=1) + "\n")
    os.replace(tmp, odir / "provenance.json")
    print(f"[extended_counts] {measurement} shift={shift} extsize={size} src={row['source']} "
          f"wall_s={prov['wall_s']} peak_rss_kb={prov['peak_rss_kb']} "
          + " ".join(f"{n}:n_differing={o['overlap_gate']['n_differing']}" for n, o in outputs.items()),
          flush=True)
    return 0 if n_diff == 0 else 1


def verify(odir) -> int:
    """Recheck each output's sha256, `counts = pr1 + pr2` on every chromosome, and the gate."""
    odir = Path(odir)
    probs = []
    try:
        prov = json.loads((odir / "provenance.json").read_text())
    except (OSError, ValueError) as e:
        print(f"[verify] {odir}: no readable provenance.json ({e})")
        return 1
    for name in FILES:
        o = prov.get("outputs", {}).get(name)
        if o is None or not (odir / name).is_file():
            probs.append(f"{name}: missing")
            continue
        if RS.sha256_file(odir / name) != o.get("sha256"):
            probs.append(f"{name}: sha256 differs from provenance")
        if o.get("overlap_gate", {}).get("n_differing") != 0:
            probs.append(f"{name}: overlap gate n_differing={o['overlap_gate'].get('n_differing')}")
    if all((odir / n).is_file() for n in FILES):
        with h5py.File(odir / "counts.h5", "r") as fc, h5py.File(odir / "pr1.h5", "r") as f1, \
                h5py.File(odir / "pr2.h5", "r") as f2:
            if set(fc) != set(f1) or set(fc) != set(f2):
                probs.append("chromosome sets differ between the three files")
            for c in fc:
                if c in f1 and c in f2:
                    s = np.asarray(fc[c], np.int64)
                    h = np.asarray(f1[c], np.int64) + np.asarray(f2[c], np.int64)
                    if s.shape != h.shape or not np.array_equal(s, h):
                        probs.append(f"{c}: counts != pr1 + pr2")
    for p in probs:
        print(f"[verify] {odir.name}: {p}")
    print(f"[verify] {odir.name}: {'OK' if not probs else 'FAIL'}")
    return 0 if not probs else 1


# --------------------------------------------------------------------------- macs2 gate

def bdg_bins(bdg, sizes: dict) -> tuple[dict, dict]:
    """A bedGraph as {chrom: value at each bin centre} and {chrom: bin mean}, on `len // 25` bins.

    Bases the bedGraph does not cover are 0, as in MACS2's pileup."""
    import pandas as pd
    nb = {c: int(sizes[c]) // RES for c in sizes}
    centre = {c: np.zeros(nb[c]) for c in sizes}
    mean = {c: np.zeros(nb[c]) for c in sizes}
    with open(bdg) as fh:
        skip = 1 if fh.readline().startswith("track") else 0
    df = pd.read_csv(bdg, sep="\t", header=None, names=["chrom", "start", "end", "v"],
                     dtype={"chrom": str, "start": np.int64, "end": np.int64, "v": np.float64},
                     skiprows=skip)
    for chrom, g in df.groupby("chrom", sort=False):
        if chrom not in sizes:
            continue
        n = nb[chrom]
        L = n * RES
        s = np.clip(g["start"].to_numpy(), 0, L)
        e = np.clip(g["end"].to_numpy(), 0, L)
        v = g["v"].to_numpy()
        keep = e > s
        s, e, v = s[keep], e[keep], v[keep]
        # centre: the interval holding base 25 i + 12
        c = np.arange(n) * RES + RES // 2
        j = np.searchsorted(e, c, side="right")
        ok = (j < len(e))
        ok[ok] = s[j[ok]] <= c[ok]
        centre[chrom][ok] = v[j[ok]]
        # mean: integral of the step function over each bin / 25
        cum = np.zeros(L + 1)
        np.add.at(cum, s, v)
        np.add.at(cum, e, -v)
        dens = np.cumsum(cum)[:L]
        mean[chrom] = dens.reshape(n, RES).mean(axis=1)
    return centre, mean


def macs2gate(counts_h5, bdg, out=None) -> int:
    with h5py.File(counts_h5, "r") as f:
        got = {c: np.asarray(f[c], np.float64) for c in f}
    sizes = {c: v.size * RES for c, v in got.items()}
    centre, mean = bdg_bins(bdg, sizes)
    n = nd = 0
    max_abs = 0.0
    se_mean = ss_mean = sm = 0.0
    for c in got:
        a, b, m = got[c], centre[c], mean[c]
        n += a.size
        nd += int(np.count_nonzero(np.abs(a - b) > 1e-6))
        if a.size:
            max_abs = max(max_abs, float(np.max(np.abs(a - b))))
        se_mean += float(np.sum((a - m) ** 2))
        sm += float(m.sum())
    mu = sm / max(n, 1)
    for c in got:
        ss_mean += float(np.sum((mean[c] - mu) ** 2))
    res = {"counts": str(counts_h5), "bdg": str(bdg), "n_bins": n, "n_differing_centre": nd,
           "max_abs_diff_centre": max_abs, "result": "pass" if nd == 0 else "fail",
           "nmse_vs_bin_mean": se_mean / ss_mean if ss_mean > 0 else float("nan"),
           "sum_counts": float(sum(v.sum() for v in got.values())), "sum_bin_mean": sm}
    print(json.dumps(res))
    if out:
        Path(out).write_text(json.dumps(res, indent=1) + "\n")
    return 0 if nd == 0 else 1


# --------------------------------------------------------------------------- tables

def tables(src, store, ext_table, out) -> int:
    """`src` with `counts_path` and `sha256` pointing at the store; refuses a missing row."""
    src, store, out = Path(src), Path(store), Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    rows = read_tsv(src / "measurements.tsv")
    columns = list(rows[0].keys())
    probs = []
    for r in rows:
        p = store / r["measurement_id"] / "provenance.json"
        try:
            prov = json.loads(p.read_text())
        except (OSError, ValueError):
            probs.append(f"{r['measurement_id']}: no provenance")
            continue
        if not prov.get("gate_passed"):
            probs.append(f"{r['measurement_id']}: overlap gate failed")
            continue
        r["counts_path"] = f"h5:{store / r['measurement_id'] / 'counts.h5'}"
        r["sha256"] = prov["outputs"]["counts.h5"]["sha256"]
    if probs:
        print("\n".join(probs[:50]))
        raise SystemExit(f"{len(probs)} rows not ready; no tables written")
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    for f in src.iterdir():
        if f.is_file() and f.name not in ("measurements.tsv", "CHANGES.md", "build_info.json"):
            shutil.copy2(f, tmp / f.name)
    write_tsv(tmp / "measurements.tsv", rows, columns)
    shutil.copy2(ext_table, tmp / "ext.tsv")
    files = {f.name: RS.sha256_file(f) for f in sorted(tmp.iterdir())}
    (tmp / "build_info.json").write_text(json.dumps(
        {"schema": 1, "tool": "tools/onion_data/extended_counts.py", "task": "t400",
         "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "base_tables": str(src), "store": str(store), "count_rule": EXT_RULE,
         "files_sha256": files}, indent=1) + "\n")
    (tmp / "CHANGES.md").write_text(
        f"# Tables {out.name}: the eic_v1_2 rows under the ENCODE counting convention (t400)\n\n"
        f"Base: `{src}` (left untouched). Same {len(rows)} rows, same columns. Only `counts_path` "
        f"and `sha256` differ: they point at `{store}`.\n\n"
        f"Count rule: {EXT_RULE}\n\nPer-row shift, extsize and fraglen source: `ext.tsv`. The "
        f"overlap counts of eic_v1_2 stay the ablation arm.\n")
    os.replace(tmp, out)
    print(f"[tables] wrote {out} ({len(rows)} rows)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fraglen")
    f.add_argument("--tables", required=True)
    f.add_argument("--xcor-root", required=True)
    f.add_argument("--side-table", default=None)
    f.add_argument("--out", required=True)
    r = sub.add_parser("run")
    r.add_argument("--measurement", required=True)
    r.add_argument("--measurements", required=True)
    r.add_argument("--ext-table", required=True)
    r.add_argument("--work-root", default=None)
    r.add_argument("--testbed-root", default=None)
    r.add_argument("--out", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--out", required=True)
    g = sub.add_parser("macs2gate")
    g.add_argument("--counts", required=True)
    g.add_argument("--bdg", required=True)
    g.add_argument("--out", default=None)
    t = sub.add_parser("tables")
    t.add_argument("--tables", required=True)
    t.add_argument("--store", required=True)
    t.add_argument("--ext-table", required=True)
    t.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "fraglen":
        rows = fraglen_rows(a.tables, a.xcor_root, a.side_table)
        write_tsv(a.out, rows, EXT_COLUMNS)
        from collections import Counter
        print(Counter((x["assay_class"], x["source"]) for x in rows))
        return 0
    if a.cmd == "run":
        return run(a.measurement, a.measurements, a.ext_table, a.work_root, a.out,
                   testbed_root=a.testbed_root)
    if a.cmd == "verify":
        return verify(a.out)
    if a.cmd == "macs2gate":
        return macs2gate(a.counts, a.bdg, a.out)
    return tables(a.tables, a.store, a.ext_table, a.out)


if __name__ == "__main__":
    sys.exit(main())
