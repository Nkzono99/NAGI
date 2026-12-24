#!/bin/bash
#============ Slurm Options ===========
#SBATCH -p gr10451a
#SBATCH -t 0:05:00
#SBATCH --rsc p=14:t=8:c=8
#SBATCH -J nagi-nodes
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err
#============ Shell Script ============
# Speed on whole nodes of 112 cores. Submit from the repository root, e.g. with 14 ranks of 8 cores per node:
#   sbatch --rsc p=56:t=8:c=8 bench/nodes.sbatch 4 [EXECUTABLE [MORE_INPUTS...]]
set -uo pipefail
nodes=$1
exe=$(realpath "${2:-build/release/bin/nagi-sim}")
shift $(($# < 2 ? $# : 2))
dir=$PWD/logs/nodes.$SLURM_JOB_ID
.venv/bin/python bench/make_case.py "$dir" "$nodes"
for f in "$@"; do cp "$f" "$dir/"; done
cd "$dir"
export OMP_PLACES=cores OMP_PROC_BIND=close KMP_AFFINITY=noverbose
echo "nodes $nodes: $SLURM_JOB_NODELIST, $SLURM_NTASKS ranks, $OMP_NUM_THREADS threads each"
for k in 1 2; do
  for f in *.toml; do
    timeout 100 srun "$exe" "$f" > log 2>&1
    echo "$nodes ${f%.toml} $k |$(grep 'wall time' log || tail -n 2 log)|$(grep -o 'cut into.*' log)"
  done
done
