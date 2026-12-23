#!/bin/bash
# Library variation around the per-assay Average (t412 plan v6, chunk C16): LIBVAR.md.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder and in tools/t412/fits):
#   1. outputs   libvar_params.json, validation.json, tracks.tsv, LIBVAR.md
#                missing -> rsync the Solar copies (written by tools/t412/libvar_job.sh in
#                /project/compbio-lab/mfa76/t412/v6_work/C16/out; job ids in LIBVAR.md)
#   2. fit file  tools/t412/fits/libvar_params.json   missing -> copy libvar_params.json;
#                present -> check it still matches. It is the same bytes as this folder's
#                copy, so it is checked here and is not a MANIFEST.tsv row: a row may not
#                leave the folder (AGENTS.md 4.11.6).
#   3. manifest  MANIFEST.tsv      missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C16/out
OUTS=(LIBVAR.md libvar_params.json validation.json tracks.tsv)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. outputs
for f in "${OUTS[@]}"; do
  if [ -s "$f" ]; then echo "1 outputs: have $f"; continue; fi
  rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" "$f" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed ($rc)" >&2; exit 1; }
  echo "1 outputs: pulled $f"
done

# 2. fit file
FIT="$ROOT/tools/t412/fits/libvar_params.json"
if [ ! -s "$FIT" ]; then mkdir -p "$(dirname "$FIT")"; cp libvar_params.json "$FIT"; echo "2 fit file: copied"
elif [ "$(sha "$FIT")" != "$(sha libvar_params.json)" ]; then
  echo "MISMATCH tools/t412/fits/libvar_params.json differs from this folder's copy" >&2; exit 1
else echo "2 fit file: have tools/t412/fits/libvar_params.json"; fi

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
