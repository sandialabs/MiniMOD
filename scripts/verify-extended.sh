#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
MINIMOD_BIN="${MINIMOD_BIN:-$BUILD_DIR/minimod}"
MPIRUN="${MPIRUN:-mpirun}"
RUN_OPENMP_CHECK="${RUN_OPENMP_CHECK:-auto}"

"$ROOT_DIR/scripts/verify-short.sh"

echo
echo "Running extended verification checks..."
echo
echo "==> collective_bench mpi_pers"
echo "    $MPIRUN -n 2 $MINIMOD_BIN collective_bench mpi_pers bulk pthreads"
"$MPIRUN" -n 2 "$MINIMOD_BIN" collective_bench mpi_pers bulk pthreads

echo
echo "Extended verification checks completed successfully."
