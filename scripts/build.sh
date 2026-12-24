#!/usr/bin/env bash
# Build NAGI with fpm. Usage: scripts/build.sh [build|test|install] [fpm arguments]
#   build    puts nagi-sim, test-advect and test-writer in build/PROFILE/bin
#   test     builds and runs the Fortran test
#   install  copies nagi-sim to PREFIX/bin
#   FC       MPI compiler wrapper (default: mpiifx, else mpiifort, else mpifort, else mpif90)
#   PROFILE  release (default) or debug
#   PREFIX   for install (default: the repository, so bin/nagi-sim)
#   CC       C compiler (default: icx or icc with an Intel FC, else gcc)
#   ARCH     CPU to build for: the value of -x for Intel compilers, of -march for GNU (default: this
#            machine; set it if the machine that runs the program is another kind)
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
cpu_has() { grep -qw "$1" /proc/cpuinfo 2>/dev/null; }
# Whether the compiler knows these options and says nothing against them.
accepts() {
  local dir said
  dir="$(mktemp -d)"
  echo end > "$dir/a.f90"
  said="$("$FC" "$@" -c "$dir/a.f90" -o "$dir/a.o" 2>&1)" && [[ -z "$said" ]]
  local known=$?
  rm -r "$dir"
  return $known
}
# Ask the wrapper which compiler it calls.
version="$("$FC" --version 2>/dev/null || true)"
case "$version" in
  *IFORT*|*IFX*|*ifx*|*ifort*)
    base="-fpp -qopenmp -diag-disable=10448,5268"
    if [[ "$profile" == debug ]]; then
      flags="$base -O0 -g -traceback -check all,noarg_temp_created,nouninit -fpe0 -ftz"
      cflags="-O0 -g"
    else
      # Programs built with -x stop on CPUs of other makers; -march does not check.
      if [[ -n "${ARCH:-}" ]]; then target="-x$ARCH"
      elif cpu_has avx512f && cpu_has GenuineIntel; then target="-xCORE-AVX512"
      elif cpu_has avx512f; then target="-march=skylake-avx512"
      else target="-march=core-avx2"; fi
      cflags="-O3 $target -g"
      flags="$base -O3 $target -qopt-zmm-usage=high -fp-model precise -ftz -g -traceback"
      if [[ "$version" == *IFX* || "$version" == *ifx* ]]; then
        # "precise" keeps the order of operations but also turns off multiply-add; ifort uses it anyway.
        fma="-mllvm -fp-contract=fast"
        # shellcheck disable=SC2086
        if accepts $fma; then flags="$flags $fma"; fi
      else
        flags="$flags -no-prec-div"
      fi
    fi
    cc="${CC:-$(command -v icx || command -v icc || command -v gcc || command -v cc)}"
    # Another C compiler does not know -x. With ARCH it gets no option, which leaves the Fortran kernels.
    if [[ "$profile" != debug && "$cc" != *icx && "$cc" != *icc ]]; then
      cflags="-O3 -g"
      if [[ -z "${ARCH:-}" ]]; then cflags="$cflags -march=native"; fi
    fi ;;
  *)
    base="-cpp -fopenmp -ffree-line-length-none"
    if [[ "$profile" == debug ]]; then
      flags="$base -O0 -g -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow"
      cflags="-O0 -g"
    else
      cflags="-O3 -march=${ARCH:-native} -g"
      flags="$base -O3 -march=${ARCH:-native} -fno-math-errno -fno-trapping-math -g"
      # GNU uses half of an AVX-512 register unless told otherwise.
      if accepts -mprefer-vector-width=512; then flags="$flags -mprefer-vector-width=512"; fi
    fi
    cc="${CC:-$(command -v gcc || command -v cc)}" ;;
esac
omp="-qopenmp"; [[ "$flags" == *-fopenmp* ]] && omp="-fopenmp"
# Without a -march option (debug) nagi_vector.c is empty and the Fortran kernels run.
export FPM_FC="$FC" FPM_FFLAGS="$flags" FPM_CC="$cc" FPM_CFLAGS="$cflags" FPM_LDFLAGS="$omp"
fpm="${FPM:-fpm}"
echo "[nagi] $fpm $action ($FC, $(basename "$FPM_CC"), $profile)"
bin="build/$profile/bin"
case "$action" in
  build)
    "$fpm" build --tests "$@"
    # fpm names its directories after the compiler flags; ask it for the paths.
    mkdir -p "$bin"
    for name in nagi-sim test-advect test-writer; do
      kind=test; [[ $name == nagi-sim ]] && kind=run
      cp -p "$("$fpm" "$kind" --runner echo 2>/dev/null | grep -E "/$name *\$" | tail -1 | xargs)" "$bin/"
    done
    ls -l "$bin" ;;
  install)
    "$fpm" install --prefix "${PREFIX:-$PWD}" "$@" ;;
  *)
    "$fpm" "$action" "$@" ;;
esac
