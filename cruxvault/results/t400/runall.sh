#!/bin/bash
# t400: the EIC counts under the ENCODE counting convention -- gate and store evidence.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv. Frozen once a finding cites it. A redo is a new
# task folder. REPORT.md is hand-written and is not an output.
#
# Steps (this script writes only in this folder):
#   1. pull       each missing out/ file -> rsync from Fir $SRC, or Nibi $SRCN (the 2.2.4 gates)
#   2. summary    out/summary_by_class.tsv missing -> per assay class table of out/store_summary.tsv
#   3. manifest   MANIFEST.tsv missing -> hash every output, plus the big cluster files as rows
#   4. check      always: re-hash every git row of MANIFEST.tsv, print MISMATCH, exit 1 on any
# Producers (rerun t400 if the cluster files are gone; never rebuilt here), all on kit T400b
# (git 0642b2a7, branch implementation/t400-encode-counts):
#   ext.tsv: `extended_counts.py fraglen` on Fir (login node).
#   store: /scratch/mforooz/onion/measurements_ext, arrays 7819492-7819498 (slurm/t400/submit_full.sh).
#   gate/*.gate.json (Fir, MACS2 2.2.9.1): jobs 7818466-7818477 on the probe store (same code).
#   gate_nibi/*.gate.json (Nibi, pipeline image MACS2 2.2.4): jobs 29283434, 29283435.
#   store_summary.tsv, verify.log: job 7841605 (slurm script in /scratch/mforooz/t400/plan/verify.sh).
# ssh exit 255 means the tunnel is down: run `hpc up fir` (or nibi), then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

SRC=/project/def-maxwl/mforooz/t400
SRCN=/scratch/mforooz/t400/gate
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
FIR_GATES=(ENCSR000DQV.pooled.uniform.base ENCSR806XIU.br1.uniform.base ENCSR000AKX.pooled.uniform.base
  ENCSR474VGQ.br1.uniform.base ENCSR000DTG.pooled.uniform.base ENCSR394DWD.br1.uniform.base
  ENCSR000EOA.br1.uniform.base ENCSR000FJH.pooled.uniform.se ENCSR851EBF.pooled.uniform.base
  ENCSR210NKB.pooled.uniform.se ENCSR738SXD.pooled.uniform.crop36 ENCSR850QKN.pooled.uniform.depth0.50)
NIBI_GATES=(ENCSR131DVD.pooled.testbed.base ENCSR903SKE.pooled.testbed.base)
PULL=(out/ext.tsv out/store_summary.tsv out/verify_tail.txt)
for m in "${FIR_GATES[@]}"; do PULL+=("out/gate/$m.gate.json"); done
NPULL=()
for m in "${NIBI_GATES[@]}"; do NPULL+=("out/gate_nibi/$m.gate.json"); done
OUTPUTS=("${PULL[@]}" "${NPULL[@]}" out/summary_by_class.tsv)
BIG=("fir:/scratch/mforooz/onion/measurements_ext" "fir:$SRC/verify.log")

sha() {
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}
fetch() {  # fetch <host> <remote path> <local path>
  mkdir -p "$(dirname "$3")"
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$1:$2" "$3" || rc=$?
  if [ "$rc" = 255 ]; then echo "the tunnel to $1 is down: run 'hpc up $1', then rerun" >&2; exit 255; fi
  [ "$rc" = 0 ] || { echo "rsync $1:$2 failed" >&2; exit 1; }
  echo "1 pull: $3"
}

# 1. pull
for f in "${PULL[@]}"; do
  [ -s "$f" ] && continue
  case "$f" in
    out/verify_tail.txt)
      mkdir -p out
      ssh -o BatchMode=yes fir "grep -c ': OK$' $SRC/verify.log; grep ': FAIL$' $SRC/verify.log | head -50" > "$f.tmp"
      mv "$f.tmp" "$f"; echo "1 pull: $f" ;;
    *) fetch fir "$SRC/${f#out/}" "$f" ;;
  esac
done
for f in "${NPULL[@]}"; do
  [ -s "$f" ] || fetch nibi "$SRCN/${f#out/gate_nibi/}" "$f"
done

# 2. summary
if [ ! -s out/summary_by_class.tsv ]; then
  "$PY" - <<'PY'
import csv, statistics
rows = list(csv.DictReader(open("out/store_summary.tsv"), delimiter="\t"))
by = {}
for r in rows:
    by.setdefault(r["assay_class"], []).append(r)
with open("out/summary_by_class.tsv.tmp", "w") as f:
    f.write("assay_class\tn_rows\tgate_passed\textsize_min\textsize_median\textsize_max\t"
            "ext_per_read_median\toverlap_per_read_median\n")
    for c, rs in sorted(by.items()):
        ex = [int(r["extsize"]) for r in rs]
        epr = [int(r["sum_extended"]) / int(r["n_lines"]) for r in rs if int(r["n_lines"])]
        opr = [int(r["sum_overlap"]) / int(r["n_lines"]) for r in rs if int(r["n_lines"])]
        f.write(f"{c}\t{len(rs)}\t{sum(int(r['gate_passed']) for r in rs)}\t{min(ex)}\t"
                f"{statistics.median(ex)}\t{max(ex)}\t{statistics.median(epr):.4f}\t"
                f"{statistics.median(opr):.4f}\n")
PY
  mv out/summary_by_class.tsv.tmp out/summary_by_class.tsv
  echo "2 summary: out/summary_by_class.tsv"
fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTPUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    for b in "${BIG[@]}"; do
      printf '%s\t\t\t%s\n' "$(basename "${b#*:}")" "$b"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  [ "$where" = git ] || continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
