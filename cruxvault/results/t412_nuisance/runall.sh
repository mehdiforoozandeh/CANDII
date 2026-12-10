#!/bin/bash
# Measured bounds of the lab and platform nuisance draws (t412, builder C17): NUISANCE.md.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. track statistics  tracks.tsv   missing -> rsync the Solar copy (Slurm job in NUISANCE.md;
#                                      tools/t412/nuisance_job.sh, `nuisance.py measure`)
#   2. fit + report      nuisance_bounds.json, NUISANCE.md   missing -> rsync the Solar copies
#                                      (the same job, `nuisance.py fit`; deterministic from
#                                      tracks.tsv, seeds fixed)
#   3. manifest          MANIFEST.tsv  missing -> hash every output
#   4. check             always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# tools/t412/fits/nuisance_bounds.json is a copy of nuisance_bounds.json.
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C17
OUTS=(tracks.tsv nuisance_bounds.json NUISANCE.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <file>
  rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$1" "$1" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $SRC/$1 failed ($rc)" >&2; exit 1; }
}

# 1. track statistics
if [ -s tracks.tsv ]; then echo "1 track statistics: have tracks.tsv"
else pull tracks.tsv; echo "1 track statistics: pulled tracks.tsv"; fi

# 2. fit + report
for f in nuisance_bounds.json NUISANCE.md; do
  if [ -s "$f" ]; then echo "2 fit: have $f"
  else pull "$f"; echo "2 fit: pulled $f"; fi
done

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
