#!/bin/bash
# Generator version 6, round 3 (t412 plan v6, builder C24r3): the Average alone (D31), dedup
# unwired, GC assay term = measured residual over the Average (priors tools/t412/priors_v6_r3.json,
# built by make_priors.py from gc_avg_fit.json), seeds 1 and 6, each scored by QC v2.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. sets   <set>/qc2.json, QC2.md, qc2_tracks.tsv, countmodel.json, effects.json
#             missing -> rsync from v6_work/C24r3/<set> (made by
#             `export SETNAME=<set> LIBVAR=off SEED=<s>; sbatch arm_job.sh` from
#             /project/compbio-lab/mfa76/t412/code_v6_C24r3; Slurm jobs in QC2.md; the sets stay
#             on Solar under /project/compbio-lab/mfa76/t412/synth/<set>)
#      fit    gc_avg_fit.json missing -> rsync from v6_work/C24r3 (made by `sbatch fit_job.sh`,
#             job 513468); tools/t412/priors_v6_r3.json is `python3 make_priors.py` from it
#   2. summary  qc2.json (the seed-1 set's, with an "arms" block) and QC2.md: written by
#             `python3 summarize.py` (the Analysis section by hand); only checked here.
#   3. manifest MANIFEST.tsv      missing -> hash every output
#   4. check  always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C24r3
SETS=(v6_r3 v6_r3_s6)
OUTS=(arm_job.sh fit_job.sh gc_avg_fit.py depths.json make_priors.py summarize.py gc_avg_fit.json
      QC2.md qc2.json)
for s in "${SETS[@]}"; do
  OUTS+=("$s/qc2.json" "$s/QC2.md" "$s/qc2_tracks.tsv" "$s/countmodel.json" "$s/effects.json")
done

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

# 1. sets
for s in "${SETS[@]}"; do
  for f in qc2.json QC2.md qc2_tracks.tsv; do pull "$SRC/$s/qc2/$f" "$s/$f"; done
  pull "$SRC/$s/countmodel.json" "$s/countmodel.json"
  pull "$SRC/$s/effects/effects.json" "$s/effects.json"
done
pull "$SRC/gc_avg_fit.json" gc_avg_fit.json
echo "1 sets: have ${SETS[*]}; fit gc_avg_fit.json"

# 2. summary
for f in QC2.md qc2.json; do
  [ -s "$f" ] || { echo "$f missing (python3 summarize.py writes it; or restore it from git)" >&2; exit 1; }
done
echo "2 summary: have QC2.md qc2.json"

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
