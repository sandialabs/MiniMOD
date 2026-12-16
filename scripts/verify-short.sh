#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
MINIMOD_BIN="${MINIMOD_BIN:-$BUILD_DIR/minimod}"
MPIRUN="${MPIRUN:-mpirun}"
RUN_OPENMP_CHECK="${RUN_OPENMP_CHECK:-auto}"

if [[ ! -x "$MINIMOD_BIN" ]]; then
  echo "error: minimod executable not found at $MINIMOD_BIN" >&2
  echo "hint: build first with: cmake -S . -B build && cmake --build build -j" >&2
  exit 1
fi

BUILD_HAS_OPENMP=0
if [[ -f "$BUILD_DIR/CMakeFiles/minimod.dir/flags.make" ]] && grep -q -- '-DHAVE_OMP' "$BUILD_DIR/CMakeFiles/minimod.dir/flags.make"; then
  BUILD_HAS_OPENMP=1
fi

should_run_openmp=0
case "$RUN_OPENMP_CHECK" in
  1|true|TRUE|yes|YES|on|ON)
    should_run_openmp=1
    ;;
  0|false|FALSE|no|NO|off|OFF)
    should_run_openmp=0
    ;;
  auto|AUTO)
    if [[ "$BUILD_HAS_OPENMP" -eq 1 ]]; then
      should_run_openmp=1
    fi
    ;;
  *)
    echo "error: RUN_OPENMP_CHECK must be one of auto|true|false" >&2
    exit 1
    ;;
esac

run_check() {
  local name="$1"
  shift
  echo
  echo "==> $name"
  echo "    $*"
  "$@"
}

echo "MiniMOD short verification subset"
echo "  root:   $ROOT_DIR"
echo "  build:  $BUILD_DIR"
echo "  binary: $MINIMOD_BIN"

echo
echo "Running core checks..."
run_check "heat_diffusion_2d pthreads" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2

run_check "cmb fine" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1

run_check "cmb bins_nminus" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1

run_check "collective_bench targeted collectives" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify

if [[ "$should_run_openmp" -eq 1 ]]; then
  echo
  echo "Running conditional OpenMP check..."
  run_check "heat_diffusion_2d openmp" \
    "$MPIRUN" -n 1 "$MINIMOD_BIN" heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
else
  echo
  echo "Skipping conditional OpenMP check (RUN_OPENMP_CHECK=$RUN_OPENMP_CHECK, build_has_openmp=$BUILD_HAS_OPENMP)"
fi

echo
echo "Short verification subset completed successfully."
