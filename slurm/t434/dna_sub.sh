# usage: sub <tag> "<seeds>" '<json set>' [m6] [win]
cd /project/compbio-lab/mfa76/explore/dna; E=$PWD; S=code/slurm/t434
sub() { local tag=$1 seeds=$2; export SET="$3"; unset ROOT CHROMS WIN
  if [ "${4:-}" = "m6" ]; then export ROOT=$E/root_m6 CHROMS=chr1,chr2,chr3,chr4,chr5,chr6; fi
  [ -n "${5:-}" ] && export WIN=$5
  sbatch -p cs-gpu-research -J dn_${tag}_${seeds// /} -o $E/logs/%x-%j.out $S/dna_train_solar.sh $tag "$seeds" | tr '\n' ' '; echo "$tag $seeds"; }
_sub=$(declare -f sub); eval "sub_raw${_sub#sub}"
sub() { local n=$(squeue -u $USER -h -o "%j" | grep -c "^dn_"); if [ $n -ge 8 ]; then echo "REFUSED (8 jobs in the queue): $1 $2"; else sub_raw "$@"; fi; }
