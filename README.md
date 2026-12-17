# MiniMOD

A modular HPC communication benchmark for research on communication behavior,
granularity policies, threading models, and the overheads introduced by runtime
abstraction layers.

For session-specific verification results, commands actually run, and current
revival-status notes, see [VERIFICATION.md](VERIFICATION.md).

A wiki-style documentation tree now exists under [docs/](docs/index.md)
so the project is easier to explore by topic:
- [Getting Started](docs/getting-started.md)
- [Support Matrix](docs/support-matrix.md)
- [Build and Running](docs/build-and-running.md)
- [Architecture Overview](docs/architecture-overview.md)
- [Kernels](docs/kernels/index.md)
- [Communication Backends](docs/communication/index.md)
- [Granularity Modules](docs/granularity/index.md)
- [Threading Backends](docs/threading/index.md)
- [Testing and Verification](docs/testing/index.md)
- [Research Directions](docs/research-directions/index.md)

Common quick-reference pages inside that tree:
- [Kernel CLI Reference](docs/kernels/cli-reference.md)
- [Communication Surface Reference](docs/communication/surface-reference.md)
- [Granularity Policy Reference](docs/granularity/policy-reference.md)
- [Threading Execution Model](docs/threading/execution-model.md)
- [Verification Coverage Map](docs/testing/coverage-map.md)

## Overview

MiniMOD is organized as a runtime-selected framework with four main layers:

- **kernels** — the benchmark or mini-application behavior being executed
- **communication backends** — the messaging substrate
- **granularity modules** — the communication/computation granularity policy
- **threading backends** — the local threading model

Key dispatch and entry files:
- `src/driver.cpp`
- `src/kernel.cpp`
- `src/comm.cpp`
- `src/gran.cpp`
- `src/threads.cpp`

## Build requirements

The current top-level build expects:
- CMake 3.10+
- a C++11 compiler
- MPI with C++ support
- platform threads

Optional components:
- OpenMP
- MPI 4 partitioned communication support
- OpenSHMEM
- Cray SHMEM

Notable current build characteristics:
- MPI is required by the current top-level build
- OpenMP is discovered conditionally
- native tuning (`-march=native -mtune=native`) is opt-in
- the CMB kernel no longer depends on Boost

## Build

Typical configure/build flow:

```sh
cmake -S . -B build
cmake --build build -j
```

The executable is produced as:

```sh
build/minimod
```

## CMake options

The top-level build currently exposes these options:

- `ENABLE_MPI_PART` — enable the MPI partitioned communication backend when the
  MPI implementation supports it
- `ENABLE_OPENMP` — enable the OpenMP threading backend when OpenMP is found
- `ENABLE_OPEN_SHMEM` — enable OpenSHMEM support
- `ENABLE_CRAY_SHMEM` — enable Cray SHMEM support
- `ENABLE_NATIVE_TUNING` — enable `-march=native -mtune=native`

Example:

```sh
cmake -S . -B build -DENABLE_OPENMP=ON -DENABLE_MPI_PART=ON
```

## Run syntax

The driver currently expects:

```sh
./minimod <kernel_module> <comm_module> <gran_module> <thread_module> [kernel_args...]
```

In a build-tree workflow this typically means:

```sh
./build/minimod <kernel_module> <comm_module> <gran_module> <thread_module> [kernel_args...]
```

`kernel_args` are kernel-specific.

## Verification scripts

The project now includes two script entry points for practical verification:

```sh
./scripts/verify-short.sh
./scripts/verify-extended.sh
```

- `verify-short.sh` is the fast regression baseline for the revived active path,
  including a short targeted `collective_bench` run that exercises barrier,
  broadcast, `allreduce`, `reduce`, and `allgather`
- `verify-extended.sh` runs the short baseline first, then adds broader active-
  backend validation using the same short verified command shapes for
  `collective_bench`, `granularity_bench`, and `channel_bench` on `mpi_pers`
  and `mpi_rma`

By default, `verify-short.sh` auto-detects whether the current build includes
OpenMP and runs the conditional OpenMP check only when that path is available.
You can override that behavior with `RUN_OPENMP_CHECK=true|false`.

## Example commands

A few commands have now been exercised successfully during the current revival
work; detailed outcomes are recorded in `VERIFICATION.md`.

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

## Current status snapshot

For the detailed per-module view, use:
- [Support Matrix](docs/support-matrix.md)
- [Build and Running](docs/build-and-running.md)
- [Testing and Verification](docs/testing/index.md)
- [Verification Coverage Map](docs/testing/coverage-map.md)

At a high level, the current revival status is:

- **Actively verified core kernels:** `heat_diffusion_2d`, `cmb`,
  `collective_bench`, `channel_bench`, `granularity_bench`, and
  `partitioned_send_bench`
- **Active but lightly verified kernels:** `jacobi_residual_2d` and
  `heat_diffusion_3d`
- **Actively verified communication backends:** `mpi_pt2pt`, `mpi_pers`, and
  `mpi_rma`
- **Actively verified granularity modules:** `bulk`, `fine`, `bins`,
  `bins_nminus`, `offload`, `offload_bins`, and `offload_bins_nminus`
- **Actively verified baseline threading backend:** `pthreads`
- **Conditional / verified when enabled:** `openmp`
- **Conditional communication backends:** `mpi_part`, `openshmem`, and
  `crayshmem`
- **Dormant or separately tracked paths:** `mpi_pcl`, `kernel_config.cpp`, and
  conditionally referenced-in-code kernels such as `minimd` / `minife`

The support labels used throughout the docs are:
- **Actively verified** — on the active path and exercised successfully in the
  current revival effort
- **Active but lightly verified** — on the active path, but not yet in the
  practical scripted subset or broader backend matrix
- **Conditional** — available only when the corresponding build feature and
  environment support are present
- **Dormant** — present in the tree but not on the active default path, or not
  presently buildable/usable as-is

## CMB notes relevant to current research use

From source inspection, the `cmb` kernel currently includes support for:
- fixed computation time
- injected noise
- laggard-style behavior
- computation-time input from file

That makes it a strong existing foundation for future work on:
- thread-variation measurement
- replayable timing inputs
- proxy/instrumentation-generated timing traces

## Remaining documentation gaps

The wiki and top-level docs now cover the active module surface, build/run model,
verification lanes, and the current support matrix.

The main user-facing documentation gaps that still remain are:
- fuller kernel-by-kernel argument reference coverage
- more operational explanation of CMB timing-input and replay semantics
- optional-backend build/runtime guidance for environments that actually provide
  `mpi_part`, OpenSHMEM, or Cray SHMEM
- a longer-term maintained support/verification policy as the active surface continues to evolve
