#!/bin/bash
# Task t401: EIC counts under the ENCODE extension convention against the old overlap counts
# (chr19, one base view per assay), and the 3-page report built from them. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps (cluster: Fir; this script writes only in this folder and under $W):
#   1. probe   count_compare/ext_vs_overlap.json missing -> rsync from $SRC, where Fir job
#              7969996 wrote it with count_compare/ext_vs_overlap.py over the eic_v1_2 and
#              eic_v1_3 tables. The quantile arrays (ext_vs_overlap.npz, 556 KB) stay on the
#              cluster as a MANIFEST.tsv row.
#   2. figure  count_compare/ext_vs_overlap.png missing -> copy plot.py and the probe outputs
#              into $W, render there with $RPY (matplotlib 3.10.0; this laptop has no
#              matplotlib), and rsync the figure back. A re-render is not byte-identical:
#              matplotlib stamps its own version into the PNG, so the committed bytes are what
#              MANIFEST.tsv freezes.
#   3. report  recount_report/eic_recount_report.pdf missing -> latexmk -pdf on the tex.
#              recount_report/ext_vs_overlap_nohead.png is the figure with its title row cropped
#              off by hand, with no command on record, so this script never rebuilds it; it is a
#              MANIFEST.tsv row and is frozen there. A rebuilt PDF is not byte-identical either,
#              for the same reason as the figure.
#   4. manifest  MANIFEST.tsv missing -> hash every output
#   5. check     always: re-hash every row whose `where` is git, print MISMATCH, exit 1 on any
# The sources of those steps (ext_vs_overlap.py, plot.py, eic_recount_report.tex) are not outputs.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=fir
SRC=/scratch/mforooz/t401_viz
W=/project/def-maxwl/mforooz/t401
RPY=/project/def-maxwl/mforooz/candi_venv/bin/python
OUTS=(count_compare/ext_vs_overlap.json count_compare/ext_vs_overlap.png
      recount_report/ext_vs_overlap_nohead.png recount_report/eic_recount_report.pdf)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}

# 1. probe
if [ ! -s count_compare/ext_vs_overlap.json ]; then
  remote "test -s $SRC/ext_vs_overlap.json" || {
    echo "$SRC/ext_vs_overlap.json is gone; rerun count_compare/ext_vs_overlap.py on Fir" >&2
    exit 1; }
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/ext_vs_overlap.json" count_compare/
  echo "1 probe: pulled ext_vs_overlap.json"
fi

# 2. figure
if [ ! -s count_compare/ext_vs_overlap.png ]; then
  remote "mkdir -p $W && cp $SRC/ext_vs_overlap.json $SRC/ext_vs_overlap.npz $W/"
  rsync -a -e 'ssh -o BatchMode=yes' count_compare/plot.py "$H:$W/plot.py"
  remote "cd $W && $RPY plot.py . $W/ext_vs_overlap.png > /dev/null"
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/ext_vs_overlap.png" count_compare/ext_vs_overlap.png
  echo "2 figure: rendered ext_vs_overlap.png on $H"
fi

# 3. report
if [ ! -s recount_report/eic_recount_report.pdf ]; then
  [ -s recount_report/ext_vs_overlap_nohead.png ] || {
    echo "recount_report/ext_vs_overlap_nohead.png is missing. It is the hand-made crop of" >&2
    echo "count_compare/ext_vs_overlap.png and no command rebuilds it; restore it from git." >&2
    exit 1; }
  (cd recount_report && latexmk -pdf -quiet eic_recount_report.tex && latexmk -c)
  echo "3 report: built eic_recount_report.pdf"
fi

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    printf 'count_compare/ext_vs_overlap.npz\t%s\t%s\t%s\n' \
      "$(remote "stat -c %s $SRC/ext_vs_overlap.npz")" \
      "$(remote "sha256sum $SRC/ext_vs_overlap.npz" | cut -d' ' -f1)" \
      "$H:$SRC/ext_vs_overlap.npz"
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  [ "$where" = git ] || continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n git outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
