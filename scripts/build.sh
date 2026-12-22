#!/usr/bin/env bash
# Build NAGI with fpm. Usage: scripts/build.sh [build|test|install] [fpm arguments]
#   build    puts nagi-sim and test-advect in build/PROFILE/bin
#   test     builds and runs the Fortran test
#   install  copies nagi-sim to PREFIX/bin
#   FC       MPI compiler wrapper (default: mpiifx, else mpiifort, else mpifort, else mpif90)
#   PROFILE  release (default) or debug
#   PREFIX   for install (default: the repository, so bin/nagi-sim)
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
# Ask the wrapper which compiler it calls.
version="$("$FC" --version 2>/dev/null || true)"
case "$version" in
  *IFORT*|*IFX*|*ifx*|*ifort*)
    base="-fpp -qopenmp -diag-disable=10448,5268"
    if [[ "$profile" == debug ]]; then
      flags="$base -O0 -g -traceback -check all,noarg_temp_created,nouninit -fpe0 -ftz"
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
bin="build/$profile/bin"
case "$action" in
  build)
    "$fpm" build --tests "$@"
    # fpm names its directories after the compiler flags; ask it for the paths.
    mkdir -p "$bin"
    for kind in run test; do
      cp -p "$("$fpm" "$kind" --runner echo 2>/dev/null | grep -E '/(nagi-sim|test-advect) *$' | tail -1 | xargs)" "$bin/"
    done
    ls -l "$bin" ;;
  install)
    "$fpm" install --prefix "${PREFIX:-$PWD}" "$@" ;;
  *)
    "$fpm" "$action" "$@" ;;
esac
