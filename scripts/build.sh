#!/usr/bin/env bash
# Build NAGI with fpm. Usage: scripts/build.sh [build|test|install] [fpm arguments]
#   FC       MPI compiler wrapper (default: mpiifx, else mpiifort, else mpifort, else mpif90)
#   PROFILE  release (default) or debug
#   ARCH     x86 target for Intel compilers (default CORE-AVX512), or -march value for GNU
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
action="${1:-build}"
[[ $# -gt 0 ]] && shift
if [[ -z "${FC:-}" || "${FC}" == f77 || "${FC}" == ifort || "${FC}" == ifx || "${FC}" == gfortran ]]; then
  FC=""
  for c in mpiifx mpiifort mpifort mpif90; do
    if command -v "$c" >/dev/null 2>&1; then FC="$c"; break; fi
  done
fi
[[ -n "$FC" ]] || { echo "no MPI Fortran compiler found; load an MPI module or set FC" >&2; exit 1; }
profile="${PROFILE:-release}"
# Without if/pipefail trouble: ask the wrapper which compiler it calls.
version="$("$FC" --version 2>/dev/null || true)"
case "$version" in
  *IFORT*|*IFX*|*ifx*|*ifort*)
    base="-fpp -qopenmp -standard-semantics -assume nostd_mod_proc_name -diag-disable=10448,5268"
    if [[ "$profile" == debug ]]; then
      flags="$base -O0 -g -traceback -check all,noarg_temp_created -fpe0 -ftz"
    else
      flags="$base -O3 -x${ARCH:-CORE-AVX512} -qopt-zmm-usage=high -fp-model precise -ftz -g -traceback"
      [[ "$version" == *IFX* || "$version" == *ifx* ]] || flags="$flags -no-prec-div"
    fi ;;
  *)
    base="-cpp -fopenmp -ffree-line-length-none"
    if [[ "$profile" == debug ]]; then
      flags="$base -O0 -g -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow"
    else
      flags="$base -O3 -march=${ARCH:-native} -fno-math-errno -fno-trapping-math -g"
    fi ;;
esac
omp="-qopenmp"; [[ "$flags" == *-fopenmp* ]] && omp="-fopenmp"
export FPM_FC="$FC" FPM_FFLAGS="$flags" FPM_LDFLAGS="$omp"
fpm="${FPM:-fpm}"
echo "[nagi] $fpm $action ($FC, $profile)"
if [[ "$action" == install ]]; then
  prefix="${PREFIX:-$PWD}"
  exec "$fpm" install --prefix "$prefix" --no-rebuild "$@"
fi
exec "$fpm" "$action" "$@"
