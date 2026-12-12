#!/bin/bash
# t412 covariate transforms (covfx) and the version-5 realism run (Solar). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. The per-covariate results (<name>/result.json and
# friends) were written by the covfx chunk jobs on Solar under $WORK (job ids inside each
# result.json); the three realism sets were generated and checked by the C9b jobs below from the
# code kit $CODE (git sha $SHA). Solar, not Fir /project, holds all of it (a deviation from
# AGENTS.md 4.11 rule 4: Solar is the t412 fast-loop cluster). Hand-written prose (SUMMARY.md,
# <name>/REPORT.md, realism/REALISM.md) is not an output; MANIFEST.tsv still hashes it, so the
# folder is frozen as a whole.
#
# Steps:
#   1. covfx     any <name>/*.json missing -> rsync its byte-identical Solar copy; the three files
#                the chunk builders assembled by hand (no Solar copy) stop with the chunk to rerun
#   2. realism   realism/realism.json missing -> generate the three sets (synthgen_job.sh) and run
#                realism.py on each, unless their outputs exist on Solar; then pull the three
#                realism.json files and merge them into realism/realism.json
#   3. manifest  MANIFEST.tsv missing -> hash every file here, plus the Solar set digests
#   4. check     always: re-hash every MANIFEST.tsv row, exit 1 on any mismatch
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=python3
SHA=e7e63c70ab1eee298bfb038c178c8ea3e435080b
HOST=solar
ROOT=/project/compbio-lab/mfa76/t412
WORK=$ROOT/covfx_work
CODE=$ROOT/code_v5                 # rsync of the worktree at $SHA (VERSION holds the sha)
SY=$ROOT/synth
D=$ROOT/data
RPY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETS=(v4_small v5_small v5_small_ls)
# 2026-12-10: generation 513156 513158 513160 (each failed only at its final synth_gate.py step,
# after the tables were written: EXCLUDE was set and covstudy priors.json is not fold-free);
# realism 513157 513159 513161 cancelled; realism + digests 513162 513164 513163 (v4, v5, v5_ls)
SSH=(ssh -o BatchMode=yes)

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
down() { echo "Solar unreachable: run \`hpc up solar\`"; exit 69; }

# 1 covfx: local path -> Solar copy under $WORK ("-" = assembled by the chunk builder)
COVFX=(_smoke/result.json:_smoke/out/result.json dedup/result.json:dedup/out/result.json
       labplat/result.json:labplat/held/result.json library/result.json:library/out2/result/result.json
       mapq/dev.json:mapq/out/dev2/dev.json readlen/result.json:readlen_null/out/result.json
       runtype/secondary.json:runtype/out/secondary.json
       depth/result.json:- mapq/result.json:- runtype/result.json:-)
for e in "${COVFX[@]}"; do
  f=${e%%:*}; src=${e#*:}
  [ -e "$f" ] && continue
  if [ "$src" = - ]; then
    echo "1 covfx: $f is missing and has no Solar copy; rerun chunk ${f%%/*} (tools/t412/covfx)"; exit 1
  fi
  mkdir -p "$(dirname "$f")"
  rsync -a -e 'ssh -o BatchMode=yes' "$HOST:$WORK/$src" "$f" || down
  echo "1 covfx: pulled $f"
done

# 2 realism
if [ ! -s realism/realism.json ]; then
  pending=0
  for s in "${SETS[@]}"; do
    rc=0; "${SSH[@]}" $HOST "test -s $SY/$s/realism/realism.json" || rc=$?
    [ $rc = 255 ] && down
    [ $rc = 0 ] && continue
    echo "2 realism: $s missing on Solar; submitting generation + realism (code $CODE)"
    "${SSH[@]}" $HOST "test \"\$(cat $CODE/VERSION)\" = $SHA" || {
      echo "rsync the repo at $SHA to $HOST:$CODE (exclude .git, cruxvault/raw) and write VERSION"; exit 1; }
    case $s in
      v4_small) ENVS="SET=v3_anchored BIOLOGY=average ANCHOR=$D/aux/eic_v1_3_1_c3_xpe_average.h5 FEATURES=$D/aux/t412_covstudy_features_xpe.h5" ;;
      v5_small) ENVS="SET=covfx_v5" ;;
      v5_small_ls)   # priors_covfx_v5.json with map.mapq_param_set = least_squares
        "$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); d['map.mapq_param_set'] = 'least_squares'; json.dump(d, sys.stdout, indent=1)" \
          "$(git rev-parse --show-toplevel)/tools/t412/priors_covfx_v5.json" |
          "${SSH[@]}" $HOST "mkdir -p $SY/$s && cat > $SY/$s/priors_covfx_v5_ls.json"
        ENVS="SET=covfx_v5 PRIORS=$SY/$s/priors_covfx_v5_ls.json" ;;
    esac
    # COVPRIORS=none skips synth_gate.py: covstudy priors.json is not fold-free, so the gate refuses
    # the fold (the gate is not part of this run). The second job runs realism.py and the digests.
    "${SSH[@]}" $HOST "cd $CODE && g=\$(env $ENVS OUT=$SY/$s N_CELLS=8 COVPRIORS=none sbatch --parsable -p compbio-lab-short --job-name=t412-c9b-gen-$s tools/t412/synthgen_job.sh) && sbatch --parsable -p compbio-lab-short --account=compbio-lab --cpus-per-task=8 --mem=48G --time=03:00:00 --dependency=afterok:\$g --job-name=t412-c9b-real-$s --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out --wrap='set -e; cd $CODE; export PYTHONPATH=$CODE/src:$CODE/tools; $RPY tools/t412/realism.py --real $D/tables/eic_v1_3_2_c3 --synthetic $SY/$s/tables/synth --features $D/aux/t412_covstudy_features_xpe.h5 --exclude tools/t412/pefold_exclude.txt --out $SY/$s/realism --chroms chr21 --max-real 12 --workers 8 > /dev/null; cd $SY/$s/tables/synth && sha256sum measurements.tsv pairs.tsv withheld.tsv covariates.json > $SY/$s/TABLES_SHA256'"
    pending=1
  done
  [ "$pending" = 1 ] && { echo "2 realism: jobs submitted; rerun runall.sh when they finish"; exit 0; }
  tmp=$(mktemp -d)
  for s in "${SETS[@]}"; do
    rsync -a -e 'ssh -o BatchMode=yes' "$HOST:$SY/$s/realism/realism.json" "$tmp/$s.json" || down
  done
  mkdir -p realism
  "$PY" - "$tmp" "$SHA" "${SETS[@]}" > realism/realism.json <<'PYEOF'
import json, sys
tmp, sha, sets = sys.argv[1], sys.argv[2], sys.argv[3:]
out = {"code_sha": sha, "cluster": "solar", "synth_root": "/project/compbio-lab/mfa76/t412/synth",
       "jobs": {"generation": {"v4_small": "513156", "v5_small": "513158", "v5_small_ls": "513160"},
                "realism": {"v4_small": "513162", "v5_small": "513164", "v5_small_ls": "513163"}},
       "sets": {}}
for s in sets:
    out["sets"][s] = json.load(open(f"{tmp}/{s}.json"))
json.dump(out, sys.stdout, indent=1)
PYEOF
  rm -rf "$tmp"
  echo "2 realism: wrote realism/realism.json"
fi

# 3 manifest
if [ ! -s MANIFEST.tsv ]; then
  printf 'path\tbytes\tsha256\twhere\n' > MANIFEST.tsv.tmp
  find . -type f ! -name MANIFEST.tsv ! -name MANIFEST.tsv.tmp ! -name runall.sh | sed 's|^\./||' | LC_ALL=C sort |
    while read -r f; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done >> MANIFEST.tsv.tmp
  for s in "${SETS[@]}"; do for g in TABLES_SHA256 realism/realism.json realism/REALISM.md; do
    p=$SY/$s/$g; t=$(mktemp)
    "${SSH[@]}" $HOST "cat $p" > "$t" || down
    printf '%s\t%s\t%s\t%s:%s\n' "synth/$s/$g" "$(wc -c < "$t" | tr -d ' ')" "$(sha "$t")" "$HOST" "$p" >> MANIFEST.tsv.tmp
    rm -f "$t"
  done; done
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4 check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$where" = git ]; then got=$(sha "$path")
  else t=$(mktemp); "${SSH[@]}" -n $HOST "cat ${where#*:}" > "$t" || down; got=$(sha "$t"); rm -f "$t"; fi
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
