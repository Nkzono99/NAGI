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
export OMP_PROC_BIND=false I_MPI_PIN_DOMAIN=omp
export NAGI_MPIRUN="taskset -c {cores} mpiexec.hydra -bootstrap fork -n {n}"

profile=${PROFILE:-release} # PROFILE=debug tests the build with run-time checks
export NAGI_SIM=$PWD/build/$profile/bin/nagi-sim
"build/$profile/bin/test-advect"
failed=0
# Tests with several ranks go last and few at a time: ranks spin while they wait.
.venv/bin/python -m pytest -q -n 14 --durations=5 -m "not mpi" "$@" || failed=1
.venv/bin/python -m pytest -q -n 4 --durations=5 -m mpi "$@" || failed=1
exit $failed
