#!/bin/bash
#============ Slurm Options ===========
#SBATCH -p gr10451a
#SBATCH -t 0:20:00
#SBATCH --rsc p=1:t=32:c=32
#SBATCH -J nagi-verify
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err
#============ Shell Script ============
# The whole test suite on one node, tests side by side. Submit from the repository root:
#   sbatch scripts/verify.sbatch [pytest arguments]
# Change -p to a queue you can use.
set -euo pipefail

# Every test starts its own ranks on this node, so the ranks do not go through Slurm.
unset I_MPI_PMI_LIBRARY
export I_MPI_PIN=0 OMP_PROC_BIND=false
export NAGI_MPIRUN="mpiexec.hydra -bootstrap fork -n {n}"

fortran=$(ls -t build/*/test/test-advect | head -1)
"$fortran"
# Tests with several ranks go last and few at a time: ranks spin while they wait.
.venv/bin/python -m pytest -q -n 14 --durations=5 -m "not mpi" "$@"
.venv/bin/python -m pytest -q -n 4 --durations=5 -m mpi "$@"
