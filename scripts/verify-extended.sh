#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
MINIMOD_BIN="${MINIMOD_BIN:-$BUILD_DIR/minimod}"
MPIRUN="${MPIRUN:-mpirun}"
RUN_OPENMP_CHECK="${RUN_OPENMP_CHECK:-auto}"

run_check() {
  local name="$1"
  shift
  echo
  echo "==> $name"
  echo "    $*"
  "$@"
}

"$ROOT_DIR/scripts/verify-short.sh"

echo
echo "Running extended verification checks..."

run_check "collective_bench targeted collectives mpi_pers" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" collective_bench mpi_pers bulk pthreads \
  --iters 2 --min-exp 0 --max-exp 3 --verify

run_check "collective_bench targeted collectives mpi_rma" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" collective_bench mpi_rma bulk pthreads \
  --iters 2 --min-exp 0 --max-exp 3 --verify

run_check "granularity_bench targeted mpi_pers" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" granularity_bench mpi_pers bulk pthreads \
  --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify

run_check "granularity_bench targeted mpi_rma" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" granularity_bench mpi_rma bulk pthreads \
  --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify

run_check "channel_bench targeted mpi_pers" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" channel_bench mpi_pers bulk pthreads \
  --iters 1 --min-exp 0 --max-exp 2 --verify

run_check "channel_bench targeted mpi_rma" \
  "$MPIRUN" -n 2 "$MINIMOD_BIN" channel_bench mpi_rma bulk pthreads \
  --iters 1 --min-exp 0 --max-exp 2 --verify

echo
echo "Extended verification checks completed successfully."
