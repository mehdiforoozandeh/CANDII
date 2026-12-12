#!/bin/bash
# Generator version 6, round 7 (t412 plan v6, builder C24r7): round 6 without the DNase-seq
# library field, plus the covariate-effect repairs (dedup arm, MAPQ-0 GC weights, depth arms
# only where a real reference exists), at seeds 1, 6 and 11, each scored by the committed QC v2
# checks with the D40 gate.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   0. diagnose diag_summary.json missing -> rsync diag.json (2.2 MB, stays on Solar; made by
#             `sbatch diag_job.sh` from /project/compbio-lab/mfa76/t412/code_v6_C24r7, Slurm job
#             513588; 513587 died in its summary step) to a temp dir, check its sha256, then
#             `python3 summarize_diag.py diag.json > diag_summary.json`
#   1. fit    fits_r7.json missing -> python3 fit_r7.py; tools/t412/priors_v6_r7.json is written
#             by `python3 make_priors.py` (committed; only checked here)
#   2. sets   <set>/qc2.json, QC2.md, qc2_tracks.tsv, countmodel.json, effects.json missing ->
#             rsync from v6_work/C24r7/<set> (the set made by
#             `export SETNAME=<set> LIBVAR=fitted SEED=<s>; sbatch arm_job.sh` from code_v6_C24r7;
#             jobs 513590-513592; sets stay on Solar under /project/compbio-lab/mfa76/t412/synth)
#   3. summary tables.md missing -> python3 summarize.py > tables.md; QC2.md is written by hand
#             around it (only checked here)
#   4. manifest MANIFEST.tsv missing -> hash every output
#   5. check  always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
W=/project/compbio-lab/mfa76/t412/v6_work/C24r7
DIAG_SHA=08a1b665c7d60b1eca7b3942cb82f9230790f2bea16d4f10d9fed2930cfbb622
SETS=(v6_r7 v6_r7_s6 v6_r7_s11)
OUTS=(diag.py diag_job.sh arm_job.sh summarize_diag.py fit_r7.py make_priors.py summarize.py
      diag_summary.json fits_r7.json tables.md QC2.md)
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

# 0. diagnose
if [ ! -s diag_summary.json ]; then
  tmp=$(mktemp -d)
  pull "$W/diag/diag.json" "$tmp/diag.json"
  [ "$(sha "$tmp/diag.json")" = "$DIAG_SHA" ] || { echo "diag.json hash differs" >&2; exit 1; }
  python3 summarize_diag.py "$tmp/diag.json" > diag_summary.json
  rm -rf "$tmp"
fi
echo "0 diagnose: have diag_summary.json"

# 1. fit
[ -s fits_r7.json ] || python3 fit_r7.py
[ -s ../../../tools/t412/priors_v6_r7.json ] || { echo "priors_v6_r7.json missing (make_priors.py)" >&2; exit 1; }
echo "1 fit: have fits_r7.json, priors_v6_r7.json"

# 2. sets
for s in "${SETS[@]}"; do
  for f in qc2.json QC2.md qc2_tracks.tsv; do pull "$W/$s/qc2/$f" "$s/$f"; done
  pull "$W/$s/countmodel.json" "$s/countmodel.json"
  pull "$W/$s/effects/effects.json" "$s/effects.json"
done
echo "2 sets: have ${SETS[*]}"

# 3. summary
[ -s tables.md ] || python3 summarize.py > tables.md
[ -s QC2.md ] || { echo "QC2.md missing (written by hand around tables.md; restore it from git)" >&2; exit 1; }
echo "3 summary: have tables.md QC2.md"

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    printf 'diag.json\t2235895\t%s\tsolar:%s/diag/diag.json\n' "$DIAG_SHA" "$W"
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check (rows kept on Solar are checked in step 0)
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  [ "$where" = git ] || continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
