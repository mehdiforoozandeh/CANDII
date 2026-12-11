#!/bin/bash
# QC v2 covariate effects scored on testable run-type strata only (t412 plan v6, chunk C13t, D35):
# the minimum real count per stratum, the recalibrated reference, the round-4 sets rescored.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (this script writes only in this folder):
#   1. curve    min_real_curve.tsv, min_real_curve.json missing -> `python min_real_curve.py`
#               (laptop, numpy; reads ../t412_qc2_effects/pair_values.tsv and
#               ../t412_v6_r4/diag_v6_r4/real_pair_meta.tsv)
#   2. solar    ref/{effects_ref.json, effects_heldout.json, pair_values.tsv, EFFECTS.md} and
#               <set>/effects.json missing -> rsync from Solar v6_work/C13t (Slurm job 513514
#               ran job.sh from code dir code_v6_C13t, git 50b9b3fa6725; sets under
#               /project/compbio-lab/mfa76/t412/synth/<set>)
#   3. summary  EFFECTS_TESTABLE.md missing -> `python3 summarize.py`
#   4. manifest MANIFEST.tsv missing -> hash every output
#   5. check    always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C13t
SETS=(v6_r4 v6_r4_s6 v6_r4_ctrllv)
CURVE=(min_real_curve.tsv min_real_curve.json)
PULL=(ref/effects_ref.json ref/effects_heldout.json ref/pair_values.tsv ref/EFFECTS.md)
for s in "${SETS[@]}"; do PULL+=("$s/effects.json"); done
OUTS=(min_real_curve.py job.sh summarize.py "${CURVE[@]}" "${PULL[@]}" EFFECTS_TESTABLE.md)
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

# 1. curve
have=1; for f in "${CURVE[@]}"; do [ -s "$f" ] || have=0; done
if [ "$have" = 1 ]; then echo "1 curve: have"; else python min_real_curve.py; fi

# 2. solar outputs
for f in "${PULL[@]}"; do
  [ -s "$f" ] && continue
  mkdir -p "$(dirname "$f")"
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" "$f" || rc=$?
  ssh_rc "$rc"; [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed ($rc)" >&2; exit 1; }
  echo "2 solar: pulled $f"
done

# 3. summary
[ -s EFFECTS_TESTABLE.md ] && echo "3 summary: have" || python3 summarize.py

# 4. manifest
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
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check (rows kept on the cluster are re-hashed there)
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
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
