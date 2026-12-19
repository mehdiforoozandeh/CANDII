#!/bin/bash
# t434 C7 base model (BASE.md). From any directory on the Mac:
#
#   bash runall.sh                 push kit T434C7 if Fir lacks it; submit every job name not yet in
#                                  JOBS.tsv (slurm/t434/submit_base.sh: budget gate, never
#                                  resubmits); pull the small evidence that exists and is not here
#   bash runall.sh --status        one line per JOBS.tsv row (sacct state, elapsed); exits 0
#   bash runall.sh --verify-copy   md5 of the blind Average and the 3 train+val checkpoints on Fir
#                                  and on Nibi -> copy_manifest.tsv; exit 0 only when all match
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../.." && pwd)
JOBS=$HERE/JOBS.tsv
KIT=/project/def-maxwl/mforooz/onion_kit/T434C7
O=/project/def-maxwl/mforooz/ONION
RUNS=$O/runs_t434
AUX=/scratch/mforooz/t434/aux
SSH=(ssh -o BatchMode=yes)

case "${1:-}" in
  --status)
    [ -f "$JOBS" ] || { echo "base: no JOBS.tsv yet"; exit 0; }
    ids=$(tail -n +2 "$JOBS" | cut -f3 | paste -sd, -)
    acct=$("${SSH[@]}" fir "sacct -j $ids -X -n -P -o JobID,State,Elapsed" 2>/dev/null) || acct=""
    printf '%s\n' "$acct" | awk -F'|' 'NR==FNR{if(NF>=3)s[$1]=$2" "$3; next}
      FNR>1{print $1, $2, $3, ($3 in s ? s[$3] : "UNKNOWN"), "cap=" $7, "submitted=" $8}' - FS='\t' "$JOBS"
    exit 0 ;;
  --verify-copy)
    out=$HERE/copy_manifest.tsv
    files=("$AUX/eic_v1_3_nd_trainval_blind_average.h5")
    for s in 0 1 2; do files+=("$RUNS/base_mm_nd_trainval/seed$s/ckpt.pt"); done
    printf 'path\tfir_md5\tnibi_md5\tmatch\n' > "$out"
    bad=0
    for f in "${files[@]}"; do
      a=$("${SSH[@]}" fir "md5sum $f 2>/dev/null" 2>/dev/null | awk '$1 ~ /^[0-9a-f]{32}$/{print $1}' || true)
      b=$("${SSH[@]}" nibi "md5sum $f 2>/dev/null" 2>/dev/null | awk '$1 ~ /^[0-9a-f]{32}$/{print $1}' || true)
      m=$([ -n "$a" ] && [ "$a" = "$b" ] && echo 1 || echo 0)
      [ "$m" = 1 ] || bad=1
      printf '%s\t%s\t%s\t%s\n' "$f" "${a:-missing}" "${b:-missing}" "$m" >> "$out"
    done
    cat "$out"
    exit "$bad" ;;
  "") ;;
  *) echo "usage: runall.sh [--status|--verify-copy]" >&2; exit 2 ;;
esac

rc=0; "${SSH[@]}" fir "test -d $KIT/tools/t434" 2>/dev/null || rc=$?
if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then echo "tunnel to fir is down: run 'hpc up fir'" >&2; exit 69; fi
if [ "$rc" != 0 ]; then (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C7); fi
bash "$REPO/slurm/t434/submit_base.sh"

# small evidence, pulled once each when it exists on Fir
pull() {  # pull <remote path> <local name>
  [ -e "$HERE/$2" ] && return
  if "${SSH[@]}" fir "test -s $1" 2>/dev/null; then
    rsync -q -e 'ssh -o BatchMode=yes' "fir:$1" "$HERE/$2" && echo "pulled $2"
  fi
}
pull "$RUNS/base_smoke/smoke.json" smoke.json
pull "$RUNS/base_smoke/ndcheck.json" ndcheck.json
for t in nd_average nd_trainval_average nd_trainval_blind_average; do
  pull "$AUX/rolecheck_$t.tsv" "rolecheck_$t.tsv"
  pull "$AUX/eic_v1_3_$t.h5.digest.json" "eic_v1_3_$t.digest.json"
done
for v in trainonly trainval; do
  for s in 0 1 2; do pull "$RUNS/base_mm_nd_$v/seed$s/run.json" "run_${v}_s$s.json"; done
done
echo "base runall: done"
