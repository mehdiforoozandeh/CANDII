#!/bin/bash
# QC v2 covariate-effect reproduction, real reference and its calibration (t412, builder C15):
# EFFECTS.md, effects_ref.json (also committed as tools/t412/fits/effects_ref.json).
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. reference  effects_ref.json, effects_heldout.json, pair_values.tsv, EFFECTS.md   missing ->
#                 rsync the Solar copy (Slurm job 513290 wrote them with
#                 tools/t412/qc2_effects_job.sh, code dir code_v6_C15 at git 392e7149; command
#                 in the job script header)
#   3. manifest   MANIFEST.tsv      missing -> hash every output
#   4. check      always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C15/ref
OUTS=(effects_ref.json effects_heldout.json pair_values.tsv EFFECTS.md)
REMOTE=()

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

ssh_rc() {  # ssh_rc <rc>: stop on a down tunnel
  if [ "$1" = 255 ] || [ "$1" = 69 ]; then
    echo "ssh $H exited $1: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$1"
  fi
}

# 1. reference
have=1; for f in "${OUTS[@]}"; do [ -s "$f" ] || have=0; done
if [ "$have" = 1 ]; then echo "1 reference: have ${OUTS[*]}"
else
  for f in "${OUTS[@]}"; do
    [ -s "$f" ] && continue
    rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" "$f" || rc=$?
    ssh_rc "$rc"; [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed ($rc)" >&2; exit 1; }
  done
  echo "1 reference: pulled ${OUTS[*]}"
fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    for f in ${REMOTE[@]+"${REMOTE[@]}"}; do
      rc=0; line=$(ssh -o BatchMode=yes "$H" "cd $SRC && printf '%s\t%s\n' \$(wc -c < $f) \$(sha256sum $f | cut -d' ' -f1)") || rc=$?
      ssh_rc "$rc"; [ "$rc" = 0 ] || { echo "hash $SRC/$f failed ($rc)" >&2; exit 1; }
      printf '%s\t%s\t%s:%s\n' "$f" "$line" "$H" "$SRC/$f"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check (rows kept on the cluster are re-hashed there)
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$where" = git ]; then got=$(sha "$path")
  else
    rc=0; got=$(ssh -o BatchMode=yes "$H" "sha256sum ${where#*:} | cut -d' ' -f1") || rc=$?
    ssh_rc "$rc"
  fi
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
