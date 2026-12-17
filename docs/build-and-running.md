# Build and Running MiniMOD

This page explains how the current MiniMOD tree is configured, built, and
invoked as a runtime-composed benchmark framework.

## Build requirements

The current top-level build expects:
- CMake 3.10+
- a C++11 compiler
- MPI with C++ support
- platform threads

Optional features currently recognized by the build:
- OpenMP
- MPI partitioned communication support (MPI 4+)
- OpenSHMEM
- Cray SHMEM
- native tuning flags (`-march=native -mtune=native`)

## Typical configure/build flow

From the repository root:

```sh
cmake -S . -B build
cmake --build build -j
```

The executable is produced as:

```sh
build/minimod
```

## Key CMake options

The current build exposes these top-level options:

- `ENABLE_MPI_PART` — include the `mpi_part` backend when the MPI implementation supports partitioned communication
- `ENABLE_OPENMP` — enable the `openmp` threading backend when OpenMP is found
- `ENABLE_OPEN_SHMEM` — include the `openshmem` communication backend
- `ENABLE_CRAY_SHMEM` — include the `crayshmem` communication backend
- `ENABLE_NATIVE_TUNING` — enable compiler-native tuning flags

Example:

```sh
cmake -S . -B build -DENABLE_OPENMP=ON -DENABLE_MPI_PART=ON
```

## What gets built by default

From the current CMake configuration, the default active build includes:

### Kernels
- `heat_diffusion_2d`
- `heat_diffusion_3d`
- `jacobi_residual_2d`
- `collective_bench`
- `channel_bench`
- `granularity_bench`
- `cmb`
- `partitioned_send_bench`

### Granularity modules
- `bulk`
- `fine`
- `bins`
- `bins_nminus`
- `offload`
- `offload_bins`
- `offload_bins_nminus`

### Communication backends
- `mpi_pt2pt`
- `mpi_rma`
- `mpi_pers`

### Threading backends
- `pthreads`
- `openmp` when OpenMP is found and enabled

Conditional communication backends may also be compiled in when configured:
- `mpi_part`
- `openshmem`
- `crayshmem`

For how those names move from source presence to build inclusion to runtime
availability, see
[docs/communication/optional-backends.md](communication/optional-backends.md).

## Runtime invocation model

The driver expects four module selections first, then kernel-specific arguments:

```sh
./build/minimod <kernel_module> <comm_module> <gran_module> <thread_module> [kernel_args...]
```

Examples:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

## How the driver composes a run

From the current driver implementation, startup proceeds in this order:
1. load the threading backend
2. load the granularity module
3. load the communication backend
4. initialize granularity
5. initialize communication with the granularity module’s thread requirement
6. obtain rank and job size
7. load the kernel
8. pass the remaining CLI arguments to the kernel parser
9. run the kernel
10. clean up kernel, granularity, communication, and threading state

This order matters because MiniMOD is not selecting one pre-wired benchmark. It is
building an execution stack at runtime.

## Common operational implications

- kernel arguments begin only **after** the four module names
- a backend can exist in the source tree but still fail to load at runtime if it
  was not compiled into the current executable
- conditional module availability depends on both CMake configuration and the
  target environment’s libraries/capabilities
- some kernels impose additional semantic constraints on their own arguments,
  which are documented on their kernel pages

## Error messages worth recognizing

The driver currently reports a few common loader/initialization cases explicitly:
- `Module not found` — the requested module name is not available in the active executable
- `Loaded comm module doesn't support threads` — the communication backend could
  not satisfy the granularity module’s thread requirement
- `Funtionality Under Development` — the code returned the project’s generic
  in-development status code

## Kernel argument reference

For a compact kernel-by-kernel invocation guide, see
[docs/kernels/cli-reference.md](kernels/cli-reference.md).

## Verification entry points

Two practical verification scripts are currently part of the active workflow:

```sh
./scripts/verify-short.sh
./scripts/verify-extended.sh
```

Use:
- [`verify-short.sh`](testing/verify-short.md) for the fast regression baseline
- [`verify-extended.sh`](testing/verify-extended.md) for broader active-backend validation

## See also

- [Documentation home](index.md)
- [Architecture Overview](architecture-overview.md)
- [Support Matrix](support-matrix.md)
- [Kernels](kernels/index.md)
- [Communication Backends](communication/index.md)
- [Optional and Conditional Communication Backends](communication/optional-backends.md)
- [Granularity Modules](granularity/index.md)
- [Threading Backends](threading/index.md)
- [Testing and Verification](testing/index.md)
