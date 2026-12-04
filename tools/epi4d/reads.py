"""Reads stage of the Epi4D build: from the input BAMs of one measurement to one tagAlign per view
(PLAN.md section 2 step 5; DESIGN.md sections 3 and 4).

    meta = reads.prepare(m, cfg, views)          # m = Catalogue.measurement(mid), cfg = config.load()

This generalizes the `prep` stage of the pilot (`cruxvault/results/t399/pilot/pilot_run.py`:
`filter_args`, `filter_done`, `raw_index_only_failure`, `prep`, the control-mixing block of `build`,
and the `filter_se` / `bam2ta_se` steps of `pe2se`). The ENCODE steps run the task scripts of the
chip-seq-pipeline2 v2.2.2 image (`cfg["sif"]`) with the pilot's arguments. Changes from the pilot:

1. Paths and thread counts come from `cfg`; the measurement comes from `Catalogue.measurement`, and
   the filter settings from its `assays.tsv` row.
2. `base_source`: `released_filtered` converts the released filtered BAM with
   `encode_task_bam2ta.py` and runs no base filter pass; `our_filter` (unfiltered BAM) and
   `noseq_filter` (EpiATLAS noseq.bam) run the assay's ENCODE filter, then bam2ta.
3. The `nodedup` and `mapq0` filter passes run only when the view is requested. A ChIP-seq
   measurement (assay class narrow_histone, broad_histone or TF) gets its fragment length from xcor
   on its no-dedup filtered reads (chip.wdl; paired-end: read 1 only). When a replicate has no
   unfiltered or noseq BAM among the inputs, xcor runs on the released filtered BAM instead;
   `meta["fraglen_source"]` is `nodedup_filtered`, `released_filtered` or `mixed`.
4. `pe2se` (no realignment): `pe2se_source` = `unfiltered` takes both mates of the unfiltered PE BAM
   as independent single-end reads (read names get /1 and /2); `filtered` (EpiATLAS noseq.bam,
   already pair-filtered) keeps read 1 of each pair (`samtools view -f 64`). Both clear the pair
   flags (0x1, 0x2, 0x8, 0x20, 0x40, 0x80) and the mate fields, then run the single-end ENCODE
   filter with Picard dedup, bam2ta, and (ChIP-seq) single-end xcor on the single-end no-dedup
   filtered reads: `meta["view_fraglen"]["pe2se"]`. The view covers the paired-end replicates
   only (decision A36): `meta["pe2se_replicates"]`, `meta["pe2se_depth"]` (lines).
5. Every random step takes its seed from `ids.seed(view_id)` and runs inside the image: the
   `--pseudoreplication-random-seed` of `encode_task_spr.py` (the halves pr1 and pr2 of every view),
   the `srand` of each depth rung, and the `srand` of control mixing (ChIP reads: the view seed;
   control reads: `ids.seed(view_id + ":control")`). An awk `srand` gets `seed % 2147483647`
   (mawk clamps at 2^31 - 1; decision A36), recorded in `meta["awk_seeds"]`. The depth ladder is
   nested (decision A25): depth50 = base x 0.5, depth25 = depth50 x 0.5, depth10 = depth25 x 0.4,
   one draw per fragment (paired-end: per 2 lines, as the pilot).
6. `crop36` and `crop50` call `emulate.crop` on the base tagAlign; a ChIP-seq crop gets its own xcor
   fragment length on the kept reads (`meta["view_fraglen"]`; paired-end: every first line of a
   fragment).
7. Replicates of mixed run type (decision A36): an arm's replicates are pooled per run type into
   parts (`<arm>.SE.tagAlign.gz`, `<arm>.PE.tagAlign.gz`); thinning, control mixing, cropping and
   the halves run on each part in its own run type, and the view (and each half) is the
   concatenation of its parts. `spr --paired-end` never sees a single-end line.
   `meta["run_type_views"]` is SE, PE or mixed per view.
8. The base tagAlign and each filter arm that was built (`nodedup`, `mapq0`, `pe2se`) are copied to
   `<reads>/<measurement_id>/<arm>.tagAlign.gz` (decision A3). The input BAMs are deleted after the
   stage unless `keep_inputs` is set.
9. `noseq_repair` (decision A43): an EpiATLAS noseq.bam stores every mapped record as CIGAR `1M`,
   SEQ `N`, QUAL `#` (TLEN kept), so bam2ta would write 1 bp reads with each minus-strand 5' end at
   the read's left end. Before any filter (base, nodedup, mapq0, pe2se), every noseq input is
   rewritten once, streaming, inside the image: CIGAR `<L>M` with L = the measurement's
   `read_length` (a positive integer, else ValueError), SEQ L x `N`, QUAL L x `#`. A properly
   paired minus-strand mate whose TLEN implies the fragment end E = PNEXT + |TLEN| - 1 takes the
   aligned length E - POS + 1 when that is within REPAIR_TLEN_TOL_BP of L; otherwise it keeps L.
   A mapped record whose CIGAR is not `1M` stops the step (the input is not a noseq BAM).
   `meta["noseq_repair"]` records L, the tolerance and the count of records under each rule.
10. Crop applicability (decision A44): crop k is built only when the read length exceeds k. The
   read length is the catalogue's (`read_length`, else the shortest input `read_length`); when
   it is unknown, the crops wait until the base tagAlign exists and the read length is read from
   it (the longest of its first READ_LENGTH_PROBE_LINES lines, plus 4 bp under the Tn5 shift).
   A requested crop that does not apply is left out and named in `meta["skipped_views"]` with the
   reason; `meta["read_length"]` and `meta["read_length_source"]` record what the rule read.

Keys of `meta` read by the count stage: `fraglen` (base, from xcor; None when not ChIP-seq),
`view_fraglen` ({view: fraglen} for crop36, crop50 and pe2se of ChIP-seq), `pe2se_source`,
`inputs_md5` ({role: md5}, md5s joined by ',' over replicates), `views`, `halves`, `seeds`, `lines`.

Control mixing (ctlmix25, ctlmix50; ChIP-seq only) reads the control unit's base tagAlign from
`<reads>/<control_unit>/` and its `<work>/<control_unit>/meta.json`. When the control's prep has not
finished, the two views are left out and named in `meta["pending"]`; calling `prepare` again after
the control's prep builds them (every finished step is skipped).

Every step is skipped when its outputs exist, and `prepare` returns at once when `meta.json` lists
every requested view and every file exists. A runner object executes the steps (`Shell` on a
cluster; tests pass a recording stub with the same methods: `run(step)`, `call(step)`,
`capture(cmd, image)`, `fetch(row, dl_dir)`, `remove(paths)`).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

try:
    from . import download as _download
    from . import ids as _ids
    from . import registry as _registry
except ImportError:  # run as a script
    import download as _download  # type: ignore
    import ids as _ids  # type: ignore
    import registry as _registry  # type: ignore

MEM_GB = 14.0
PICARD_HEAP = "10G"
XCOR_SUBSAMPLE = 15_000_000
CTLMIX = {"ctlmix25": 0.25, "ctlmix50": 0.5}
CROPS = _registry.CROP_K
REPAIR_TLEN_TOL_BP = 5           # decision A43: a minus mate's TLEN-implied length within L +- 5
READ_LENGTH_PROBE_LINES = 100_000
FILTER_ARMS = ("nodedup", "mapq0")
KEPT_ARMS = ("base", "nodedup", "mapq0", "pe2se")
DEPTHS = tuple(d[0] for d in _registry.DEPTH_LADDER)
CHIP = _registry.CHIP_CLASSES

# Clear the pair flags 0x1, 0x2, 0x8, 0x20, 0x40, 0x80 and the mate fields of every alignment;
# with RN=1 append /1 or /2 to the read name. POSIX awk (no bitwise functions).
PE2SE_AWK = ('function clr(f, b) { return (int(f / b) % 2) ? f - b : f } '
             'BEGIN { FS = OFS = "\\t" } /^@/ { print; next } '
             '{ f = $2; s = ""; if (RN) { if (int(f / 64) % 2) s = "/1"; '
             'else if (int(f / 128) % 2) s = "/2" } '
             'f = clr(f, 1); f = clr(f, 2); f = clr(f, 8); f = clr(f, 32); f = clr(f, 64); '
             'f = clr(f, 128); $1 = $1 s; $2 = f; $7 = "*"; $8 = 0; $9 = 0; print }')


# Decision A43: give each mapped noseq record its read length. -v L (read length), T (tolerance in
# bp), C (counts file). POSIX awk (mawk in the image); counts as JSON with %.0f (no 2^31 limit).
REPAIR_AWK = (
    'function bit(f, b) { return int(f / b) % 2 } '
    'BEGIN { FS = OFS = "\\t"; S = ""; Q = ""; for (i = 0; i < L + T; i++) { S = S "N"; Q = Q "#" } } '
    '/^@/ { print; next } '
    '{ if (bit($2, 4) || $6 == "*") { nu++; print; next } '
    'if ($6 != "1M") { bad = $6; exit 3 } '
    'len = L; '
    'if (bit($2, 1) && bit($2, 2) && bit($2, 16) && $7 == "=" && $9 < 0) { '
    'a = ($8 - $9 - 1) - $4 + 1; '
    'if (a > 0 && a - L <= T && L - a <= T) { len = a; nt++; if (a != L) nc++ } else { nf++; nl++ } '
    '} else nl++; '
    '$6 = len "M"; $10 = substr(S, 1, len); $11 = substr(Q, 1, len); print } '
    'END { if (bad != "") { print "noseq_repair: mapped record with CIGAR " bad " (not 1M)" '
    '> "/dev/stderr"; exit 3 } '
    'printf "{\\"read_length\\": %.0f, \\"tolerance_bp\\": %.0f, \\"unmapped_kept\\": %.0f, '
    '\\"rule_read_length\\": %.0f, \\"rule_tlen\\": %.0f, \\"rule_tlen_changed_length\\": %.0f, '
    '\\"proper_minus_outside_tolerance\\": %.0f}\\n", L, T, nu, nl, nt, nc, nf > C }')


def repair_cmd(bam, out, counts, L: int, nth) -> str:
    """samtools view | REPAIR_AWK | samtools view -b, streaming; outputs written as .part, then moved."""
    return (f"samtools view -h {q(bam)} | awk -v L={int(L)} -v T={REPAIR_TLEN_TOL_BP} "
            f"-v C={q(str(counts) + '.part')} {q(REPAIR_AWK)} | "
            f"samtools view -@ {nth} -b -o {q(out)}.part.bam - && "
            f"mv {q(out)}.part.bam {q(out)} && mv {q(str(counts) + '.part')} {q(counts)}")


def catalogue_read_length(m: dict) -> tuple[int | None, str]:
    """(read length, source) for the crop rule (A44): the measurement's `read_length`, else the
    shortest `read_length` of its inputs when every input has one, else (None, "unknown")."""
    n = _registry.read_length_int(m.get("read_length", ""))
    if n is not None:
        return n, "catalogue"
    ins = [_registry.read_length_int(r.get("read_length", "")) for r in m.get("inputs", [])]
    if ins and None not in ins:
        return min(ins), "inputs"
    return None, "unknown"


def q(x) -> str:
    return shlex.quote(str(x))


# --------------------------------------------------------------------------- filter (pilot)

def filter_args(assay_row: dict, pe: bool, arm: str, cfg: dict) -> str:
    """The pilot's encode_task_filter.py arguments, with MAPQ, multimapping and the filtered
    chromosomes from the assay's `assays.tsv` row. `arm` is base, nodedup or mapq0."""
    mm, mapq = int(assay_row["multimapping"]), int(assay_row["mapq"])
    fc = assay_row["filter_chrs"]
    chrs = [] if fc in ("", "none") else fc.split(",")
    if arm == "mapq0":
        mapq, mm = 0, 0
    nodup = arm == "nodedup"
    return (f"{' --paired-end' if pe else ''} --multimapping {mm} --dup-marker picard"
            f" --mapq-thresh {mapq} --filter-chrs {' '.join(chrs)} --chrsz {cfg['chrsz']}"
            f"{' --no-dup-removal' if nodup else ''} --mito-chr-name chrM --nth {cfg['threads']}"
            f" --mem-gb {MEM_GB} --picard-java-heap {PICARD_HEAP}")


def filter_done(d) -> bool:
    """encode_task_filter.py finished in `d`: one BAM, its index, and the PBC QC it writes last."""
    d = Path(d)
    return (len(list(d.glob("*.bam"))) == 1 and len(list(d.glob("*.bam.bai"))) == 1
            and bool(list(d.glob("*lib_complexity.qc"))))


def raw_index_only_failure(d, raw) -> bool:
    """The filter's last step copies the raw input BAM into `d` and indexes it, for nothing but
    temp cleanup. Some ENCODE BAMs (old DNase-seq ones) cannot be indexed ("NO_COOR reads not in a
    single block at the end"). If the PBC QC exists, every output was already written: finish the
    script's cleanup (drop the raw copy and the temp BAMs, keep the final BAM and its index)."""
    d = Path(d)
    if not list(d.glob("*lib_complexity.qc")):
        return False
    final = [b for b in d.glob("*.bam") if (d / (b.name + ".bai")).exists()
             and not b.name.endswith(".dupmark.bam") and b.name != raw]
    if len(final) != 1:
        return False
    for f in list(d.glob("*.bam")) + list(d.glob("*.bai")):
        if f not in (final[0], d / (final[0].name + ".bai")):
            f.unlink()
    return True


# --------------------------------------------------------------------------- steps and runner

@dataclass
class Step:
    name: str
    view: str
    cmd: str = ""
    outputs: tuple = ()
    image: bool = False
    cwd: str | None = None
    dl: tuple = ()                      # input file names (in cfg["dl"]) the step reads
    fn: Callable | None = None          # a python step: fn(*args)
    args: tuple = ()
    done_if: Callable | None = None     # extra completion test (filter steps)
    ok_if: Callable | None = None       # accept a nonzero exit when this holds

    def done(self) -> bool:
        if self.done_if is not None and self.done_if():
            return True
        return bool(self.outputs) and all(Path(o).exists() for o in self.outputs)


class Shell:
    """Runs steps with bash; an image step runs inside `cfg["sif"]` with the cluster paths bound."""

    def __init__(self, cfg: dict):
        self.cfg = cfg

    def wrap(self, cmd: str, cwd=None) -> str:
        c = self.cfg
        tmp = Path(c["root"]) / "tmp"
        tmp.mkdir(parents=True, exist_ok=True)
        binds = sorted({str(Path(p)) for p in (c["root"], c["dl"], c["work"], c["reads"], c["store"],
                                                Path(c["chrsz"]).parent) if Path(p).exists()})
        b = " ".join(f"-B {q(p)}" for p in binds)
        return (f"{c['runtime']} exec --cleanenv --no-home {b} -B {q(tmp)}:/tmp "
                f"--pwd {q(cwd or c['root'])} {q(c['sif'])} bash -c {q(cmd)}")

    def _bash(self, cmd, cwd=None, capture=False):
        return subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], cwd=cwd,
                              capture_output=capture, text=True)

    def run(self, step: Step) -> None:
        cmd = self.wrap(step.cmd, step.cwd) if step.image else step.cmd
        r = self._bash(cmd, cwd=step.cwd)
        if r.returncode != 0:
            if step.ok_if is not None and step.ok_if():
                print(f"[sh] rc={r.returncode} accepted: outputs complete ({step.name})", flush=True)
            else:
                raise RuntimeError(f"{step.name} failed ({r.returncode}): {step.cmd[:400]}")
        missing = [o for o in step.outputs if not Path(o).exists()]
        if missing:
            raise RuntimeError(f"{step.name}: outputs missing after the step: {missing}")

    def call(self, step: Step):
        return step.fn(*step.args)

    def capture(self, cmd: str, image: bool = False) -> str:
        r = self._bash(self.wrap(cmd) if image else cmd, capture=True)
        if r.returncode != 0:
            raise RuntimeError(f"failed ({r.returncode}): {cmd[:400]}\n{r.stderr[-2000:]}")
        return r.stdout

    def fetch(self, row: dict, dl_dir) -> dict:
        return _download.fetch(row, dl_dir)

    def remove(self, paths) -> None:
        for p in paths:
            Path(p).unlink(missing_ok=True)


class StepLog:
    """steps_prep.tsv: one row per executed step (the pilot's Steps)."""

    def __init__(self, path, mid):
        self.path, self.mid, self.rows = Path(path), mid, []

    def add(self, step: Step, wall: float):
        self.rows.append({"measurement_id": self.mid, "stage": "prep", "step": step.name,
                          "view": step.view, "wall_s": round(wall, 1)})
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(self.rows[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(self.rows)
        print(f"[{time.strftime('%H:%M:%S')}] {self.mid} {step.name} {step.view} {wall:.1f}s",
              flush=True)


def _crop(ta_in, ta_out, k, umap_bed, paired_end):
    try:
        from . import emulate
    except ImportError:  # run as a script
        import emulate  # type: ignore
    return emulate.crop(ta_in, ta_out, k, umap_bed, paired_end)


def _write_text(path, text):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text)


# --------------------------------------------------------------------------- plan

def versions() -> dict[str, int]:
    out: dict[str, int] = {}
    for r in _registry.recipes():
        out[r["view"]] = max(out.get(r["view"], 0), int(r["version"]))
    return out


def _reps(rows: list[dict]) -> dict[str, dict[str, dict]]:
    """{replicate: {role: row}}; more than one file of a role in a replicate is an error."""
    out: dict[str, dict[str, dict]] = {}
    for r in rows:
        d = out.setdefault(r["replicate"], {})
        if r["role"] in d:
            raise ValueError(f"{r['unit_id']}: replicate {r['replicate']} has two {r['role']} "
                             f"files ({d[r['role']]['file']}, {r['file']})")
        d[r["role"]] = r
    return dict(sorted(out.items(), key=lambda kv: (len(kv[0]), kv[0])))


class Plan:
    """The steps of one measurement, with the paths `prepare` reads back into `meta`."""

    def __init__(self, m: dict, cfg: dict, views: list[str], pe_of: dict[str, bool],
                 ctl_meta: dict | None, read_len: tuple[int | None, str] | None = None):
        """`read_len` = (read length, source) for the crop rule (A44); default
        `catalogue_read_length(m)`. With an unknown length the crops go to `self.deferred`."""
        self.m, self.cfg, self.pe_of, self.ctl_meta = m, cfg, pe_of, ctl_meta
        self.read_len, self.read_len_src = read_len or catalogue_read_length(m)
        self.mid = m["measurement_id"]
        self.a = m["assay_row"]
        if self.a is None:
            raise ValueError(f"{self.mid}: assay {m.get('assay')!r} has no assays.tsv row")
        self.cls = self.a["assay_class"]
        self.chip = self.cls in CHIP
        unknown = [v for v in views if v not in _registry.VIEW_ORDER]
        if unknown:
            raise ValueError(f"{self.mid}: unknown views {unknown}")
        self.views = [v for v in _registry.VIEW_ORDER if v == "base" or v in views]
        self.ver = versions()
        self.W = Path(cfg["work"]) / self.mid
        self.DL = Path(cfg["dl"])
        self.R = Path(cfg["reads"]) / self.mid
        self.nth = cfg["threads"]
        self.reps = _reps(m["inputs"])
        if not self.reps:
            raise ValueError(f"{self.mid}: no inputs")
        self.steps: list[Step] = []
        self.ta: dict[str, Path] = {}          # view -> tagAlign
        self.pe_view: dict[str, bool] = {}     # view -> every line is in a 2-line fragment
        self.halves: dict[str, list[Path]] = {}
        self.parts: dict[str, list[tuple[Path, bool]]] = {}  # view -> [(tagAlign, paired-end)]
        self.rt_view: dict[str, str] = {}      # view -> SE, PE or mixed
        self.awk_seeds: dict[str, int] = {}
        self.pe2se_reps: list[str] = []
        self.xcor: dict[str, list[Path]] = {}  # "base" / "pe2se" / "cropK" -> fraglen files
        self.fraglen_src: list[str] = []
        self.pending: dict[str, str] = {}
        self.p_ctl: dict[str, dict] = {}
        self.arms_built: list[str] = []
        self.skipped: dict[str, str] = {}      # requested view -> why it was not built (A44)
        self.deferred: list[str] = []          # crops waiting for the base read length (A44)
        self.repair: dict[str, dict] = {}      # noseq file -> {bam, counts, step} (A43)
        self._build()
        self._repair_done_rules()

    # ---- helpers

    def vid(self, view):
        return _ids.view_id(self.mid, view, self.ver[view])

    def seed(self, view):
        return _ids.seed(self.vid(view))

    def add(self, **kw):
        self.steps.append(Step(**kw))

    def dl(self, row) -> Path:
        return self.DL / _download.file_name(row)

    def pe(self, row) -> bool:
        return self.pe_of[_download.file_name(row)]

    def tn5(self) -> str:
        return "" if self.a["tn5_shift"] == "1" else " --disable-tn5-shift"

    def ctype(self) -> str:
        return "tf" if self.cls == "TF" else "histone"

    def src_row(self, rep: dict):
        """The pre-filter BAM of a replicate: unfiltered, else noseq, else None."""
        return rep.get("unfiltered") or rep.get("noseq")

    def noseq_read_length(self) -> int:
        n = _registry.read_length_int(self.m.get("read_length", ""))
        if n is None:
            raise ValueError(f"{self.mid}: noseq_repair needs the measurement's read_length as a "
                             f"positive integer, got {self.m.get('read_length')!r}")
        return n

    def input_bam(self, r: str, row: dict) -> tuple[Path, tuple]:
        """(BAM, dl names) a step reads for an input row: a noseq row is read through its
        repaired copy (decision A43), made once per file by a `noseq_repair` step."""
        fname = _download.file_name(row)
        if row["role"] != "noseq":
            return self.dl(row), (fname,)
        if fname not in self.repair:
            L = self.noseq_read_length()
            d = self.W / f"rep{r}" / "noseq_repair"
            out, cnt = d / "repaired.bam", d / "noseq_repair.json"
            self.add(name="noseq_repair", view="base", image=True, cwd=str(d), dl=(fname,),
                     outputs=(out, cnt), cmd=repair_cmd(self.dl(row), out, cnt, L, self.nth))
            self.repair[fname] = {"bam": out, "counts": cnt, "step": self.steps[-1],
                                  "read_length": L}
        return self.repair[fname]["bam"], ()

    def _repair_done_rules(self):
        """A repaired BAM is needed only while a step that reads it is not done: with its counts
        file kept, the repair counts as done once every reader is done (the BAM may be gone)."""
        for rp in self.repair.values():
            step, bam = rp["step"], str(rp["bam"])
            readers = [s for s in self.steps if s is not step and (bam in s.cmd or q(bam) in s.cmd)]
            step.done_if = (lambda cnt=rp["counts"], readers=readers:
                            cnt.exists() and all(s.done() for s in readers))

    # ---- step builders

    def filter_step(self, name, view, bam: Path, d: Path, args: str, final: Path, dl=()):
        self.add(name=name, view=view, image=True, cwd=str(d), dl=dl, outputs=(),
                 cmd=f"python3 $(which encode_task_filter.py) {q(bam)}{args} --out-dir {q(d)}",
                 done_if=lambda d=d, final=final: final.exists() or filter_done(d),
                 ok_if=lambda d=d, raw=bam.name: raw_index_only_failure(d, raw))

    def bam2ta_step(self, name, view, bam_ref: str, d: Path, out: Path, pe: bool, tn5: str, dl=()):
        """bam2ta with the pipeline's default out_dir (the cwd), as chip.wdl runs it: v2.2.2
        bam2ta_pe calls samtools_name_sort(bam, nth, out_dir), so a non-empty --out-dir lands in
        mem_gb and crashes the paired-end path. `bam_ref` is a path or a directory holding one BAM."""
        self.add(name=name, view=view, image=True, cwd=str(d), dl=dl, outputs=(out,),
                 cmd=(f"{_one_bam(bam_ref)} && rm -rf ta && mkdir ta && cd ta && "
                      f"python3 $(which encode_task_bam2ta.py) \"$B\"{tn5}"
                      f"{' --paired-end' if pe else ''} --mito-chr-name chrM --nth {self.nth}"
                      f" --mem-gb {MEM_GB} && set -- *.tagAlign.gz && [ $# -eq 1 ] && "
                      f"mv \"$1\" {q(out)}"))

    def xcor_steps(self, key, view, bam_ref: str, x: Path, pe: bool, dl=()):
        """chip.wdl fragment length: xcor of read 1 (paired-end) of the no-dedup filtered BAM."""
        fl = x / "fraglen.txt"
        src = bam_ref
        if pe:
            r1 = x / "R1.bam"
            self.add(name="xcor_r1", view=view, image=True, cwd=str(x), dl=dl, outputs=(r1,),
                     done_if=lambda fl=fl: fl.exists(),
                     cmd=(f"{_one_bam(bam_ref)} && samtools view -@ {self.nth} -b -f 64 "
                          f"-o {q(r1)}.part.bam \"$B\" && mv {q(r1)}.part.bam {q(r1)}"))
            src = str(r1)
        self.add(name="xcor_bam2ta", view=view, image=True, cwd=str(x), dl=dl, outputs=(),
                 done_if=lambda fl=fl, x=x: fl.exists() or bool(list((x / "ta").glob("*.tagAlign.gz"))),
                 cmd=(f"{_one_bam(src)} && rm -rf ta && python3 $(which encode_task_bam2ta.py) "
                      f"\"$B\" --disable-tn5-shift --mito-chr-name chrM --nth {self.nth}"
                      f" --mem-gb {MEM_GB} --out-dir {q(x / 'ta')}"))
        self.xcor_ta_step(key, view, f"{q(x)}/ta/*.tagAlign.gz", x)

    def xcor_ta_step(self, key, view, ta_glob: str, x: Path):
        fl = x / "fraglen.txt"
        self.add(name="xcor", view=view, image=True, cwd=str(x), outputs=(fl,),
                 cmd=(f"set -- {ta_glob} && [ $# -eq 1 ] && "
                      f"python3 $(which encode_task_xcor.py) \"$1\" --subsample {XCOR_SUBSAMPLE}"
                      f" --chip-seq-type {self.ctype()} --exclusion-range-min -500"
                      f" --mito-chr-name chrM --nth {self.nth} --out-dir {q(x)} && "
                      f"set -- {q(x)}/*.cc.fraglen.txt && [ $# -eq 1 ] && cp \"$1\" {q(fl)}"))
        self.xcor.setdefault(key, []).append(fl)

    def pool_step(self, view, tas: list[Path], out: Path, name="pool"):
        self.add(name=name, view=view, outputs=(out, _lines(out)),
                 cmd=(f"cat {' '.join(q(t) for t in tas)} > {q(out)}.part && "
                      f"mv {q(out)}.part {q(out)} && gzip -dcf {q(out)} | wc -l > {q(_lines(out))}"))

    # ---- parts: a view is one tagAlign per run type (A36); a mixed view is their concatenation

    def part_path(self, d: Path, stem: str, parts_n: int, pe: bool) -> Path:
        return d / (f"{stem}.tagAlign.gz" if parts_n == 1 else f"{stem}.{_tag(pe)}.tagAlign.gz")

    def set_view(self, view, parts: list[tuple[Path, bool]], out: Path, requested=True):
        """Record the parts of a view; with more than one part, concatenate them into `out`."""
        self.parts[view] = parts
        if len(parts) > 1:
            self.pool_step(view, [p for p, _ in parts], out, name="join_parts")
        else:
            out = parts[0][0]
        if requested:
            self.ta[view] = out
            self.pe_view[view] = all(pe for _, pe in parts)
            self.rt_view[view] = _run_type([pe for _, pe in parts])

    # ---- the measurement

    def _build(self):
        m, a, W = self.m, self.a, self.W
        bs = m["base_source"]
        if bs not in ("released_filtered", "our_filter", "noseq_filter"):
            raise ValueError(f"{self.mid}: bad base_source {bs!r}")
        base_role = {"released_filtered": "filtered", "our_filter": "unfiltered",
                     "noseq_filter": "noseq"}[bs]
        P = W / "pooled"
        arms = ["base"] + [x for x in FILTER_ARMS if x in self.views]
        rep_tas: dict[str, list[tuple[Path, bool]]] = {x: [] for x in arms}
        for r, rep in self.reps.items():
            D = W / f"rep{r}"
            # base
            row = rep.get(base_role)
            if row is None:
                raise ValueError(f"{self.mid}: replicate {r} has no {base_role} file "
                                 f"(base_source {bs})")
            pe = self.pe(row)
            bam, f = self.input_bam(r, row)
            d = D / "base"
            out = d / "base.tagAlign.gz"
            if bs == "released_filtered":
                self.bam2ta_step("bam2ta_base", "base", str(bam), d, out, pe, self.tn5(), dl=f)
            else:
                self.filter_step("filter_base", "base", bam, d, filter_args(a, pe, "base", self.cfg),
                                 out, dl=f)
                self.bam2ta_step("bam2ta_base", "base", str(d), d, out, pe, self.tn5())
            rep_tas["base"].append((out, pe))
            # filter arms and the no-dedup reads of xcor
            src = self.src_row(rep)
            need_nd = "nodedup" in arms or (self.chip and src is not None)
            for arm in FILTER_ARMS:
                if not (arm in arms or (arm == "nodedup" and need_nd)):
                    continue
                if src is None:
                    raise ValueError(f"{self.mid}: view {arm} needs an unfiltered or noseq BAM; "
                                     f"replicate {r} has none")
                spe = self.pe(src)
                sbam, sf = self.input_bam(r, src)
                d = D / arm
                out = d / f"{arm}.tagAlign.gz"
                fl_done = D / "xcor" / "fraglen.txt"
                if arm in arms:
                    self.filter_step(f"filter_{arm}", arm, sbam, d,
                                     filter_args(a, spe, arm, self.cfg), out, dl=sf)
                    self.bam2ta_step(f"bam2ta_{arm}", arm, str(d), d, out, spe, self.tn5())
                    rep_tas[arm].append((out, spe))
                else:  # nodedup BAM for xcor only
                    self.filter_step(f"filter_{arm}", "xcor", sbam, d,
                                     filter_args(a, spe, arm, self.cfg), fl_done, dl=sf)
            if self.chip:
                if src is not None:
                    self.xcor_steps("base", "xcor", str(D / "nodedup"), D / "xcor", self.pe(src))
                    self.fraglen_src.append("nodedup_filtered")
                else:
                    self.xcor_steps("base", "xcor", str(bam), D / "xcor", pe, dl=f)
                    self.fraglen_src.append("released_filtered")
        for arm in arms:
            groups = _by_run_type(rep_tas[arm])
            parts = []
            for pe, tas in groups:
                out = self.part_path(P, arm, len(groups), pe)
                self.pool_step(arm, tas, out)
                parts.append((out, pe))
            self.set_view(arm, parts, P / f"{arm}.tagAlign.gz")
            self.arms_built.append(arm)
        if "pe2se" in self.views:
            self._pe2se(P)
        self._depth()
        if any(v in self.views for v in CTLMIX):
            self._ctlmix()
        for v, k in CROPS.items():
            if v not in self.views:
                continue
            if self.read_len is None:
                self.deferred.append(v)
            elif self.read_len > k:
                self._crop(v, k)
            else:
                self.skipped[v] = (f"read length {self.read_len} bp ({self.read_len_src}) is not "
                                   f"longer than k={k} (decision A44)")
        for v in self.views:
            if v in self.ta:
                self._halves(v)
        for arm in self.arms_built:
            src, dst = self.ta[arm], self.R / f"{arm}.tagAlign.gz"
            self.add(name="keep_reads", view=arm, outputs=(dst, _lines(dst)),
                     cmd=(f"mkdir -p {q(self.R)} && cp {q(src)} {q(dst)}.part && "
                          f"mv {q(dst)}.part {q(dst)} && cp {q(_lines(src))} {q(_lines(dst))}"))

    def _pe2se(self, P: Path):
        """The view covers the paired-end replicates only (A36): `pe2se_replicates`."""
        how = self.m.get("pe2se_source", "")
        if how not in ("unfiltered", "filtered"):
            raise ValueError(f"{self.mid}: view pe2se needs pe2se_source unfiltered or filtered, "
                             f"got {how!r}")
        role = "unfiltered" if how == "unfiltered" else "noseq"
        tas = []
        for r, rep in self.reps.items():
            row = rep.get(role)
            if row is None or not self.pe(row):
                continue
            D = self.W / f"rep{r}" / "pe2se"
            bam, f = self.input_bam(r, row)
            se = D / "se.bam"
            out = D / "pe2se.tagAlign.gz"
            sel = " -f 64" if how == "filtered" else ""
            rn = 0 if how == "filtered" else 1
            self.add(name="pe2se_se_bam", view="pe2se", image=True, cwd=str(D), dl=f,
                     outputs=(se,),
                     cmd=(f"samtools view -h{sel} {q(bam)} | awk -v RN={rn} {q(PE2SE_AWK)} | "
                          f"samtools view -@ {self.nth} -b -o {q(se)}.part.bam - && "
                          f"mv {q(se)}.part.bam {q(se)}"))
            d = D / "filter"
            self.filter_step("filter_pe2se", "pe2se", se, d,
                             filter_args(self.a, False, "base", self.cfg), out)
            self.bam2ta_step("bam2ta_pe2se", "pe2se", str(d), d, out, False, self.tn5())
            if self.chip:
                nd = D / "nodedup"
                x = D / "xcor"
                self.filter_step("filter_pe2se_nodedup", "pe2se", se, nd,
                                 filter_args(self.a, False, "nodedup", self.cfg), x / "fraglen.txt")
                self.xcor_steps("pe2se", "pe2se", str(nd), x, False)
            tas.append(out)
            self.pe2se_reps.append(r)
        if not tas:
            raise ValueError(f"{self.mid}: view pe2se requested, but no replicate has a "
                             f"paired-end {role} BAM")
        out = P / "pe2se.tagAlign.gz"
        self.pool_step("pe2se", tas, out)
        self.set_view("pe2se", [(out, False)], out)
        self.arms_built.append("pe2se")

    def _depth(self):
        want = [v for v in DEPTHS if v in self.views]
        if not want:
            return
        last = max(DEPTHS.index(v) for v in want)
        V = self.W / "views"
        for view, parent, frac, _of_base in _registry.DEPTH_LADDER[:last + 1]:
            s = awk_seed(self.seed(view))
            self.awk_seeds[view] = s
            src_parts = self.parts[parent]
            parts = []
            for src, pe in src_parts:
                out = self.part_path(V, view, len(src_parts), pe)
                self.add(name="thin", view=view, image=True, cwd=str(V),
                         outputs=(out, _lines(out)), cmd=thin_cmd(src, out, s, frac, pe))
                parts.append((out, pe))
            self.set_view(view, parts, V / f"{view}.tagAlign.gz", requested=view in self.views)

    def _ctlmix(self):
        """ChIP-seq only (synthetic): keep each ChIP fragment with probability 1 - a, add each
        control fragment with probability min(1, a * N_chip / N_ctl) (the pilot's build). Each
        run type of the ChIP reads and the control reads is its own part."""
        want = [v for v in CTLMIX if v in self.views]
        if not self.chip:
            raise ValueError(f"{self.mid}: {want} apply to ChIP-seq only")
        cu = self.m.get("control_unit", "")
        if not cu:
            raise ValueError(f"{self.mid}: {want} need a control_unit")
        ctl_ta = Path(self.cfg["reads"]) / cu / "base.tagAlign.gz"
        if self.ctl_meta is None:
            for v in want:
                self.pending[v] = f"control {cu}: {Path(self.cfg['work']) / cu / 'meta.json'} missing"
            return
        n_ctl = int(self.ctl_meta["lines"]["base"])
        ctl_pe = bool(self.ctl_meta["paired_end"])
        base = self.ta["base"]
        V = self.W / "views"
        for v in want:
            a = CTLMIX[v]
            vid = self.vid(v)
            s_chip, s_ctl = awk_seed(_ids.seed(vid)), awk_seed(_ids.seed(vid + ":control"))
            self.awk_seeds[v] = s_chip
            parts = []
            for src, pe in self.parts["base"]:
                out = V / f"{v}.chip.{_tag(pe)}.tagAlign.gz"
                self.add(name="ctlmix", view=v, image=True, cwd=str(V), outputs=(out, _lines(out)),
                         cmd=(f"gzip -dc {q(src)} | awk -v s={s_chip} -v a={a} -v st={2 if pe else 1} "
                              f"'BEGIN{{srand(s)}} {{if ((NR - 1) % st == 0) u = rand(); "
                              f"if (u >= a) print}}' | gzip -nc > {q(out)}.part && "
                              f"mv {q(out)}.part {q(out)} && gzip -dc {q(out)} | wc -l > {q(_lines(out))}"))
                parts.append((out, pe))
            out = V / f"{v}.control.{_tag(ctl_pe)}.tagAlign.gz"
            self.add(name="ctlmix", view=v, image=True, cwd=str(V), outputs=(out, _lines(out)),
                     cmd=(f"NC=$(cat {q(_lines(base))}) && gzip -dc {q(ctl_ta)} | "
                          f"awk -v s={s_ctl} -v a={a} -v nc=\"$NC\" -v nk={n_ctl} "
                          f"-v st={2 if ctl_pe else 1} 'BEGIN{{srand(s); p = a * nc / nk; "
                          f"if (p > 1) p = 1}} {{if ((NR - 1) % st == 0) u = rand(); "
                          f"if (u < p) print}}' | gzip -nc > {q(out)}.part && "
                          f"mv {q(out)}.part {q(out)} && gzip -dc {q(out)} | wc -l > {q(_lines(out))}"))
            parts.append((out, ctl_pe))
            self.set_view(v, parts, V / f"{v}.tagAlign.gz")
            self.p_ctl[v] = {"a": a, "n_ctl": n_ctl, "control_unit": cu,
                             "awk_seed_control": s_ctl}

    def _crop(self, view, k):
        V = self.W / "views"
        src_parts = self.parts["base"]
        parts = []
        for src, pe in src_parts:
            out = self.part_path(V, view, len(src_parts), pe)
            self.add(name="crop", view=view, outputs=(out,), fn=_crop,
                     args=(str(src), str(out), k, self.cfg[f"umap_k{k}"], pe))
            self.add(name="count_lines", view=view, outputs=(_lines(out),),
                     cmd=f"gzip -dc {q(out)} | wc -l > {q(_lines(out))}")
            parts.append((out, pe))
        self.set_view(view, parts, V / f"{view}.tagAlign.gz")
        if self.chip:
            x = self.W / f"xcor_{view}"
            fl = x / "fraglen.txt"
            if len(parts) == 1 and not parts[0][1]:
                self.xcor_ta_step(view, view, q(parts[0][0]), x)
                return
            # read 1 of each fragment, as chip.wdl's xcor: the first of each 2 lines of a PE part
            r1 = x / "r1.tagAlign.gz"
            sub = "; ".join(f"gzip -dc {q(p)}" + (" | awk 'NR % 2 == 1'" if pe else "")
                            for p, pe in parts)
            self.add(name="xcor_r1", view=view, image=True, cwd=str(x), outputs=(r1,),
                     done_if=lambda fl=fl: fl.exists(),
                     cmd=f"{{ {sub}; }} | gzip -nc > {q(r1)}.part && mv {q(r1)}.part {q(r1)}")
            self.xcor_ta_step(view, view, q(r1), x)

    def _halves(self, view):
        """encode_task_spr.py per part, in the part's own run type; the halves of a mixed view
        are the concatenations of the parts' halves."""
        V = self.W / "views"
        final = [V / f"{view}.pr1.tagAlign.gz", V / f"{view}.pr2.tagAlign.gz"]
        parts = self.parts[view]
        prs = []
        for src, pe in parts:
            one = len(parts) == 1
            stem = Path(src).name[:-len(".tagAlign.gz")]   # unique per part
            d = V / (f"spr_{view}" if one else f"spr_{stem}")
            pr = final if one else [V / f"{stem}.pr1.tagAlign.gz", V / f"{stem}.pr2.tagAlign.gz"]
            self.add(name="spr", view=view, image=True, cwd=str(d), outputs=tuple(pr),
                     cmd=(f"python3 $(which encode_task_spr.py) {q(src)}"
                          f"{' --paired-end' if pe else ''}"
                          f" --pseudoreplication-random-seed {self.seed(view)} --out-dir {q(d)} && "
                          f"set -- {q(d)}/*.pr1.tagAlign.gz && [ $# -eq 1 ] && mv \"$1\" {q(pr[0])} && "
                          f"set -- {q(d)}/*.pr2.tagAlign.gz && [ $# -eq 1 ] && mv \"$1\" {q(pr[1])}"))
            prs.append(pr)
        if len(parts) > 1:
            for i in (0, 1):
                self.add(name="join_halves", view=view, outputs=(final[i],),
                         cmd=(f"cat {' '.join(q(p[i]) for p in prs)} > {q(final[i])}.part && "
                              f"mv {q(final[i])}.part {q(final[i])}"))
        self.halves[view] = final


AWK_SEED_MOD = 2147483647  # mawk clamps srand at 2^31 - 1 (decision A36)


def awk_seed(seed: int) -> int:
    return int(seed) % AWK_SEED_MOD


def thin_cmd(src, out, seed: int, frac: float, pe: bool) -> str:
    """Bernoulli thinning in awk: one draw per fragment (2 lines for paired-end), keep u < frac."""
    return (f"gzip -dc {q(src)} | awk -v s={seed} -v f={frac} -v st={2 if pe else 1} "
            f"'BEGIN{{srand(s)}} {{if ((NR - 1) % st == 0) u = rand(); "
            f"if (u < f) print}}' | gzip -nc > {q(out)}.part && "
            f"mv {q(out)}.part {q(out)} && gzip -dc {q(out)} | wc -l > {q(_lines(out))}")


def _tag(pe: bool) -> str:
    return "PE" if pe else "SE"


def _run_type(pes: list[bool]) -> str:
    return "PE" if all(pes) else "SE" if not any(pes) else "mixed"


def _by_run_type(items: list[tuple[Path, bool]]) -> list[tuple[bool, list[Path]]]:
    """[(pe, [paths])], SE first, in replicate order within a run type."""
    out = []
    for pe in (False, True):
        paths = [p for p, x in items if x == pe]
        if paths:
            out.append((pe, paths))
    return out


def _lines(p: Path) -> Path:
    return Path(str(p) + ".lines")


def _one_bam(ref: str) -> str:
    """Shell that sets B to a BAM: the path itself, or the one *.bam in a directory."""
    if ref.endswith(".bam"):
        return f"B={q(ref)}"
    return f"set -- {q(ref)}/*.bam && [ $# -eq 1 ] && B=\"$1\""


# --------------------------------------------------------------------------- prepare

def _meta_complete(meta_path: Path, views: list[str]) -> dict | None:
    if not meta_path.exists():
        return None
    meta = json.loads(meta_path.read_text())
    if meta.get("pending"):
        return None
    for v in ["base"] + list(views):
        if v in meta.get("skipped_views", {}):
            continue
        if v not in meta.get("views", {}) or not Path(meta["views"][v]).exists():
            return None
        if any(not Path(h).exists() for h in meta.get("halves", {}).get(v, [])):
            return None
    return meta


def _probe_pe(runner, bam: Path) -> bool:
    out = runner.capture(f"{{ samtools view -f 1 {q(bam)} || true; }} | head -n 1 | wc -l",
                         image=True)
    return int(out.split()[0]) > 0


def _probe_read_length(runner, tas: list[Path], tn5: bool) -> int:
    """The longest read (end - start) among the first READ_LENGTH_PROBE_LINES lines of each base
    tagAlign part; the Tn5 shift (+4 on plus, -5 on minus) shortens reads, so 4 bp are added back."""
    n = 0
    for ta in tas:
        out = runner.capture(f"{{ gzip -dc {q(ta)} || true; }} | head -n {READ_LENGTH_PROBE_LINES} "
                             f"| awk 'BEGIN {{ m = 0 }} {{ if ($3 - $2 > m) m = $3 - $2 }} "
                             f"END {{ print m }}'")
        n = max(n, int(out.split()[0]))
    return n + (4 if tn5 else 0)


def _md5_by_role(inputs: list[dict]) -> dict[str, str]:
    """{role: md5}; a role with several files (one per replicate) joins their md5s with ',' in
    replicate order."""
    out: dict[str, list[str]] = {}
    for r in sorted(inputs, key=lambda r: (len(r["replicate"]), r["replicate"], r["file"])):
        out.setdefault(r["role"], []).append(r["md5"])
    return {k: ",".join(v) for k, v in sorted(out.items())}


def prepare(m: dict, cfg: dict, views: list[str], *, keep_inputs: bool | None = None,
            runner=None) -> dict:
    """Download (md5-checked), filter, pool, estimate fraglen and write one tagAlign (with its
    halves pr1, pr2) per requested view. Returns `meta`, also written to
    `<work>/<measurement_id>/meta.json`. `keep_inputs` defaults to `m["keep_inputs"]` (set by
    `epi4d build --keep-inputs`)."""
    if keep_inputs is None:
        keep_inputs = str(m.get("keep_inputs", "")).strip() in ("1", "true", "True", "yes")
    runner = runner or Shell(cfg)
    mid = m["measurement_id"]
    W = Path(cfg["work"]) / mid
    meta_path = W / "meta.json"
    done = _meta_complete(meta_path, views)
    if done is not None:
        return done
    W.mkdir(parents=True, exist_ok=True)
    rows = {_download.file_name(r): r for r in m["inputs"]}
    # run types: from the catalogue; `unknown` / `mixed` files are probed once and remembered
    rt_path = W / "run_types.json"
    pe_of = json.loads(rt_path.read_text()) if rt_path.exists() else {}
    unresolved = []
    for f, r in rows.items():
        if r["run_type"] in ("SE", "PE"):
            pe_of[f] = r["run_type"] == "PE"
        elif f not in pe_of:
            unresolved.append(f)
    cu = m.get("control_unit", "")
    ctl_meta_path = Path(cfg["work"]) / cu / "meta.json" if cu else None
    ctl_meta = (json.loads(ctl_meta_path.read_text())
                if ctl_meta_path is not None and ctl_meta_path.exists() else None)
    # pass 1 (paths only) decides the downloads; pass 2 has the resolved run types
    draft = Plan(m, cfg, views, {**{f: False for f in unresolved}, **pe_of}, ctl_meta)
    need = sorted({f for s in draft.steps if not s.done() for f in s.dl} | set(unresolved))
    with ThreadPoolExecutor(max(1, int(cfg["download_streams"]))) as ex:
        list(ex.map(lambda f: runner.fetch(rows[f], cfg["dl"]), need))
    for f in unresolved:
        pe_of[f] = _probe_pe(runner, Path(cfg["dl"]) / f)
    if unresolved:
        _write_text(rt_path, json.dumps(pe_of, indent=1, sort_keys=True) + "\n")
    plan = Plan(m, cfg, views, pe_of, ctl_meta)
    log = StepLog(Path(cfg["store"]) / mid / "steps_prep.tsv", mid)

    def run_steps(plan):
        for s in plan.steps:
            if s.done():
                continue
            if s.cwd:
                Path(s.cwd).mkdir(parents=True, exist_ok=True)
            for o in s.outputs:
                Path(o).parent.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            if s.fn is not None:
                runner.call(s)
            else:
                runner.run(s)
            log.add(s, time.time() - t0)

    run_steps(plan)
    if plan.deferred:  # A44: the read length is unknown; read it from the base reads, then crop
        rl = _probe_read_length(runner, [p for p, _ in plan.parts["base"]], plan.tn5() == "")
        plan = Plan(m, cfg, views, pe_of, ctl_meta, read_len=(rl, "base_reads"))
        run_steps(plan)

    def read_int(p):
        return int(runner.capture(f"cat {q(p)}").split()[0])

    def mean_fraglen(files):
        fl = [read_int(p) for p in files]
        return int(round(sum(fl) / len(fl)))  # chip.wdl rounded_mean (python3 round)

    built = [v for v in plan.views if v in plan.ta]
    meta = {
        "measurement_id": mid,
        "assay": m.get("assay"),
        "assay_class": plan.cls,
        "base_source": m["base_source"],
        "pe2se_source": m.get("pe2se_source", "") if "pe2se" in built else "",
        "paired_end": plan.pe_view["base"],
        "paired_end_views": {v: plan.pe_view[v] for v in built},
        "run_type_views": {v: plan.rt_view[v] for v in built},
        "awk_seeds": dict(sorted(plan.awk_seeds.items())),
        "fraglen": None,
        "fraglen_source": None,
        "view_fraglen": {},
        "lines": {v: read_int(_lines(plan.ta[v])) for v in built},
        "views": {v: str(plan.ta[v]) for v in built},
        "halves": {v: [str(p) for p in plan.halves[v]] for v in built},
        "reads": {a: str(plan.R / f"{a}.tagAlign.gz") for a in plan.arms_built},
        "versions": {v: plan.ver[v] for v in built},
        "view_ids": {v: plan.vid(v) for v in built},
        "seeds": {v: plan.seed(v) for v in built},
        "inputs_md5": _md5_by_role(m["inputs"]),
        "inputs_md5_files": {f: r["md5"] for f, r in sorted(rows.items())},
        "run_types": {f: ("PE" if pe_of[f] else "SE") for f in sorted(rows)},
        "image_sha256": cfg["sif_sha256"],
        "image_ref": cfg["image_ref"],
        "pending": plan.pending,
        "skipped_views": dict(plan.skipped),
        "read_length": plan.read_len,
        "read_length_source": plan.read_len_src,
    }
    if plan.repair:
        meta["noseq_repair"] = {
            "read_length": next(iter(plan.repair.values()))["read_length"],
            "tolerance_bp": REPAIR_TLEN_TOL_BP,
            "files": {f: json.loads(runner.capture(f"cat {q(rp['counts'])}"))
                      for f, rp in sorted(plan.repair.items())}}
    if "base" in plan.xcor:
        meta["fraglen_reps"] = [read_int(p) for p in plan.xcor["base"]]
        meta["fraglen"] = int(round(sum(meta["fraglen_reps"]) / len(meta["fraglen_reps"])))
        srcs = sorted(set(plan.fraglen_src))
        meta["fraglen_source"] = srcs[0] if len(srcs) == 1 else "mixed"
    for k, files in plan.xcor.items():
        if k != "base":
            meta["view_fraglen"][k] = mean_fraglen(files)
    if "pe2se" in built:
        meta["pe2se_replicates"] = list(plan.pe2se_reps)
        meta["pe2se_depth"] = meta["lines"]["pe2se"]
    if plan.p_ctl:
        n_chip = meta["lines"]["base"]
        meta["ctlmix"] = {v: {**d, "n_chip": n_chip,
                              "p_ctl": min(1.0, d["a"] * n_chip / d["n_ctl"])}
                          for v, d in plan.p_ctl.items()}
    _write_text(meta_path, json.dumps(meta, indent=1, sort_keys=True) + "\n")
    if not keep_inputs:
        dl = Path(cfg["dl"])
        runner.remove([p for f in sorted(rows) for p in (dl / f, dl / (f + ".md5ok"))]
                      + [rp["bam"] for _, rp in sorted(plan.repair.items())])
    return meta


# --------------------------------------------------------------------------- command line

def main(argv=None) -> int:
    """python -m epi4d.reads <measurement_id> --config <json> --catalogue <dir> [--views a,b]
    [--keep-inputs]: run the reads stage of one measurement."""
    try:
        from . import catalogue, config
    except ImportError:  # run as a script
        import catalogue  # type: ignore
        import config  # type: ignore
    ap = argparse.ArgumentParser(prog="epi4d reads")
    ap.add_argument("measurement_id")
    ap.add_argument("--config", required=True)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--views", default="")
    ap.add_argument("--keep-inputs", action="store_true")
    a = ap.parse_args(argv)
    cfg = config.load(a.config)
    m = catalogue.load(a.catalogue).measurement(a.measurement_id)
    views = [v for v in a.views.split(",") if v] or m["views"]
    m["keep_inputs"] = a.keep_inputs or m.get("keep_inputs", False)
    meta = prepare(m, cfg, views)
    print(json.dumps({"measurement_id": meta["measurement_id"], "views": sorted(meta["views"]),
                      "pending": meta["pending"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
