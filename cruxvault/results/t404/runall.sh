#!/bin/bash
# t404 EIC blind reprocessing: the 2019 depth cap (50 M reads, merged replicates) and its floor
# score on both EIC boards. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists; a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps (cluster: Nibi):
#   1. cluster   the cluster outputs exist (capped store, floor scores, board positions).
#                Missing -> stop and name the recorded command in RUN_COMMANDS.md. The jobs are
#                51 capping jobs plus 51 scoring jobs; this script does not resubmit them.
#   2. pull      each missing small table -> rsync from Nibi
#   3. manifest  MANIFEST.tsv missing -> hash every output (local + Nibi)
#   4. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Deviation from AGENTS.md 4.11 rule 4: the outputs live under /scratch/mforooz/t404 on Nibi
# (the scorer's ROOT), not /project. Hand-written files (RUN_COMMANDS.md, DIGEST.md) are not outputs.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up nibi`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=nibi
T=/scratch/mforooz/t404
E=$T/entry
PULL=(  # local path | remote path
  "blind_cap/SUMMARY.md|$E/blind_cap/SUMMARY.md"
  "blind_cap/board_moesm2.tsv|$E/blind_cap/board_moesm2.tsv"
  "blind_cap/board_moesm4.tsv|$E/blind_cap/board_moesm4.tsv"
  "blind_cap/board_stats.tsv|$E/blind_cap/board_stats.tsv"
  "blind_cap/nmse.tsv|$E/blind_cap/nmse.tsv"
  "blind_cap/JOBS.txt|$E/blind_cap/JOBS.txt"
  "cap_probe/SUMMARY.md|$E/cap_probe/SUMMARY.md"
  "cap_probe/board_moesm2.tsv|$E/cap_probe/board_moesm2.tsv"
  "cap_probe/board_moesm4.tsv|$E/cap_probe/board_moesm4.tsv"
  "cap_probe/JOBS.txt|$E/cap_probe/JOBS.txt"
  "blind_cap/cov_cap51.tsv|$E/cov_cap51.tsv"
  "store/JOBS.txt|$T/store/JOBS.txt"
)
LOCAL_ONLY=(scale_probe/scale_probe.py scale_probe/val_probe.py scale_probe/scale_chr19_21.tsv
            scale_probe/val_depth_chr19_21.tsv scale_probe/cov_blind51_ext.tsv)

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}

sha() {
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. cluster
if remote "test \$(ls -d $T/store/*.cap50000000 | wc -l) -ge 51 && test -s $E/blind_cap/board_stats.tsv && test -s $E/cap_probe/SUMMARY.md"; then
  echo "1 cluster: have the capped store, the probe and the 51-track board"
else
  echo "1 cluster: an output is missing under $T; rerun the recorded commands in RUN_COMMANDS.md (steps 3-7)" >&2
  exit 1
fi

# 2. pull
for pr in "${PULL[@]}"; do
  l=${pr%%|*}; r=${pr#*|}
  [ -s "$l" ] && continue
  mkdir -p "$(dirname "$l")"
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$r" "$l" || { echo "rsync $r failed" >&2; exit 1; }
  echo "2 pull: $l"
done
for f in "${LOCAL_ONLY[@]}"; do
  [ -s "$f" ] || { echo "$f missing: it was written by the probe in RUN_COMMANDS.md steps 1-2" >&2; exit 1; }
done

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for pr in "${PULL[@]}"; do f=${pr%%|*}
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done
    for f in "${LOCAL_ONLY[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done
    remote "cd $T/store && for d in *.cap50000000; do p=$T/store/\$d/provenance.json; printf '%s\t%s\t%s\t$H:%s\n' store/\$d/provenance.json \$(stat -c %s \$p) \$(sha256sum \$p | cut -d' ' -f1) \$p; done"
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0; rrows=""
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$where" = git ]; then
    got=$(sha "$path"); [ "$got" = "$want" ] || { echo "MISMATCH $path"; bad=$((bad + 1)); }
  else rrows+="$want  ${where#*:}"$'\n'; fi
done < MANIFEST.tsv
if [ -n "$rrows" ]; then
  out=$(printf '%s' "$rrows" | remote "sha256sum -c --quiet -" 2>&1) || true
  m=$(printf '%s' "$out" | grep -c FAILED || true)
  [ "$m" = 0 ] || { echo "$out"; bad=$((bad + m)); }
fi
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
