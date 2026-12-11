#!/bin/bash
# QC v2 (set-level rule) of the v5 ablation sets, v4_small and v5_small (t412, builder C21).
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. scores   seed0/<set>/{QC2.md,qc2.json,qc2_tracks.tsv}, seed1/<set>/qc2.json,
#               countmodel_<set>.json   missing -> rsync from $SRC (Slurm job 513388:
#               cd $T/code_v6_C21 && sbatch qc2_ablation_job.sh; the job script is in this folder)
#   2. summary  SUMMARY.md   missing -> python3 summarize.py (stdlib only)
#               ABLATION_QC2.md is written by hand from SUMMARY.md; it is only hashed.
#   3. manifest MANIFEST.tsv missing -> hash every output
#   4. check    always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C21
SETS=(v5_no_dedup v5_no_depth v5_no_enrich v5_no_mapq v5_no_readlen v4_small v5_small)
OUTS=()
for s in "${SETS[@]}"; do
  OUTS+=("seed0/$s/QC2.md" "seed0/$s/qc2.json" "seed0/$s/qc2_tracks.tsv" "seed1/$s/qc2.json"
         "countmodel_$s.json")
done
OUTS+=(SUMMARY.md ABLATION_QC2.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <remote path> <local path>
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $1 failed ($rc)" >&2; exit 1; }
  echo "  pulled $2"
}

# 1. scores
for f in "${OUTS[@]}"; do
  case $f in SUMMARY.md|ABLATION_QC2.md) ;; *) pull "$SRC/$f" "$f" ;; esac
done
echo "1 scores: have ${#SETS[@]} sets x 2 check seeds"

# 2. summary
[ -s SUMMARY.md ] || { python3 summarize.py > SUMMARY.md.tmp && mv SUMMARY.md.tmp SUMMARY.md; echo "2 summary: wrote SUMMARY.md"; }
[ -s ABLATION_QC2.md ] || { echo "ABLATION_QC2.md missing (hand-written; restore it from git)" >&2; exit 1; }

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
