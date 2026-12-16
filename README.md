# MiniMOD

A modular HPC communication benchmark for research on communication behavior,
granularity policies, threading models, and the overheads introduced by runtime
abstraction layers.

For session-specific verification results, commands actually run, and current
revival-status notes, see [VERIFICATION.md](VERIFICATION.md).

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
- `verify-extended.sh` runs the short baseline first, then adds heavier checks
  such as the full heavier `collective_bench` sweep on `mpi_pers`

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

## Module inventory and status snapshot

The lists below distinguish between what is present in the source tree, what is
on the active build/loader path, and what has actually been exercised during the
current revival work. See `VERIFICATION.md` for the exact commands and runtime
notes behind these labels.

### Status legend

- **Actively verified** — on the active path and exercised by successful runtime
  checks in the current revival effort
- **Active but lightly verified** — on the active path, but not yet covered by
  the practical smoke-test subset used so far
- **Conditional** — available only when the corresponding build feature and
  environment support are present
- **Dormant** — present in the tree but not on the active default path, or not
  presently buildable in this tree as-is

### Kernels

**Actively verified kernels**
- `heat_diffusion_2d` *(canonical public heat-diffusion kernel; used with both
  `pthreads` and `openmp` threading backends in the current verification work)*
- `cmb`
- `collective_bench`

**Active but lightly verified kernels**
- `channel_bench` *(active, but too heavy for the current short smoke-test
  subset)*
- `gran_bench`
- `partsend`

**Conditionally referenced in code, but not part of the current default tree**
- `minimd`
- `minife`

**Dormant / not on the active path**
- `kernel_config.cpp` defines `kernel_config_load(...)`, but it is not currently
  wired into the active kernel registration/build path
- the older `sample` and `sample_thread` heat-diffusion development-step paths
  have been removed from the source tree and are no longer part of the project’s
  public kernel surface

### Communication backends

**Actively verified communication backends**
- `mpi_pt2pt`
- `mpi_pers`
- `mpi_rma`

Current verification coverage over these active backends includes successful
runtime checks with `cmb`, `collective_bench`, and `heat_diffusion_2d`.
The verification notes also include targeted range-send seam checks, covering:
- fallback `comm_channel_send_range(...)` behavior through `mpi_pt2pt`
- native `channel_send_range(...)` behavior through `mpi_rma`

Current collective-coverage note:
- the short verification lane now includes a targeted `collective_bench` run that
  exercises barrier, broadcast, `allreduce`, `reduce`, and `allgather` on the
  active `mpi_pt2pt` path
- the heavier extended lane still remains useful for broader collective behavior
  over additional communication backends such as `mpi_pers`

**Conditional communication backends**
- `mpi_part` *(only when MPI partitioned communication is enabled and supported)*
- `openshmem` *(only when `ENABLE_OPEN_SHMEM=ON`)*
- `crayshmem` *(only when `ENABLE_CRAY_SHMEM=ON`)*

**Dormant / separately tracked communication backend**
- `mpi_pcl`

### Granularity modules

**Actively verified granularity modules**
- `bulk`
- `fine`
- `bins`
- `bins_nminus`
- `offload`
- `offload_bins`
- `offload_bins_nminus`

The current revival work has exercised at least one minimal two-rank CMB smoke
test for each of these active loader-path granularity names. The verification
notes also include targeted `mpi_rma` checks for the range-send-style
granularity modules (`bins_nminus` and `offload_bins_nminus`).

Note: these names are taken from the current source tree. Their presence does
**not** by itself confirm accelerator/GPU support in the repository.

### Threading backends

**Actively verified threading backend**
- `pthreads`

**Conditional / verified when enabled**
- `openmp` *(only when OpenMP is enabled and found; exercised by the current
  `heat_diffusion_2d` verification run)*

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

## Documentation gaps

The following still need fuller user-facing documentation:
- kernel-specific argument reference
- more operational explanation of CMB timing-input modes
- a deliberately maintained long-term support matrix
- scripted short-verification guidance separate from heavier benchmark runs
