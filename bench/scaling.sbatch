#!/bin/bash
#============ Slurm Options ===========
#SBATCH -p gr10451a
#SBATCH -t 0:15:00
#SBATCH --rsc p=1:t=32:c=32
#SBATCH -J nagi-bench
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err
#============ Shell Script ============
# Speed on one node for 1..32 cores, as ranks x threads. Submit from the repository root:
#   sbatch bench/scaling.sbatch [EXECUTABLE]
set -euo pipefail
unset I_MPI_PMI_LIBRARY
exe=${1:-$(ls -t build/*/app/nagi-sim | head -1)}
exe=$(realpath "$exe")
dir=$PWD/logs/bench.$SLURM_JOB_ID
.venv/bin/python bench/make_case.py "$dir"
cd "$dir"
numactl -s | grep -i cpubind || true
taskset -cp $$
export OMP_PLACES=cores OMP_PROC_BIND=close KMP_AFFINITY=noverbose

one() { # case ranks threads
  local t0=$SECONDS
  echo "== $1 ranks $2 threads $3"
  OMP_NUM_THREADS=$3 I_MPI_PIN_DOMAIN=omp timeout 170 mpiexec.hydra -bootstrap fork -n "$2" "$exe" "$1.toml" \
    | grep -E 'wall time|velocity|million' || echo "failed or too slow"
  echo "   $((SECONDS - t0)) s with start-up"
}
one strong_2d2v 1 1
one strong_2d2v 1 8
one strong_2d2v 1 32
one strong_2d2v 4 8
one strong_2d2v 8 4
one strong_2d2v 32 1
one strong_2d3v 1 1
one strong_2d3v 4 8
one strong_2d3v 16 2
one strong_3d3v 1 1
one strong_3d3v 4 8
one strong_3d3v 8 4
