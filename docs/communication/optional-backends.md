# Optional and Conditional Communication Backends

This page explains what it means for a MiniMOD communication backend to be
present in the source tree, conditionally buildable, compiled into the current
executable, and actually runtime-verified.

## Why this page exists

MiniMOD’s communication tree contains more backend names than the current active
verified core.

That can mean several different things:
- the backend exists in source, but the current build did not include it
- the backend can be included only when a CMake option is enabled
- the backend also depends on external library/runtime support
- the backend is compiled in, but has not yet been verified in this environment
- the backend is not merely optional, but currently dormant or blocked

## The four practical states to distinguish

### 1. Present in source

A backend can exist under `src/communication/` but still not be part of the
current executable.

That alone does **not** mean the name will load successfully at runtime.

### 2. Conditionally included by the build

A backend may only be compiled when certain CMake options and feature checks pass.

Examples from the current build system:
- `mpi_part` depends on `ENABLE_MPI_PART=ON` **and** MPI 4 partitioned
  communication support being detected
- `openshmem` depends on `ENABLE_OPEN_SHMEM=ON`
- `crayshmem` depends on `ENABLE_CRAY_SHMEM=ON`

### 3. Available in the current executable

Even if a backend is conditionally supported in principle, it still has to be
compiled into the specific `build/minimod` binary you are running.

If it was not included, runtime loading will fail with:
- `Module not found`

### 4. Runtime-verified in the current environment

Even when a backend builds and loads, MiniMOD still distinguishes that from
actual runtime verification in the current environment.

That last step is what upgrades a path from merely available to a verified part
of the support story.

## Current conditional backends

### `mpi_part`

What has to line up:
- `ENABLE_MPI_PART=ON`
- MPI 4+ partitioned communication support detected at configure time
- backend compiled into the current executable

Current revival status:
- present in source
- conditionally buildable
- not available in the built executable used during the recorded runtime attempt
- documented runtime attempt failed with `Module not found`

### `openshmem`

What has to line up:
- `ENABLE_OPEN_SHMEM=ON`
- OpenSHMEM headers/libraries available to the build and runtime environment
- backend compiled into the current executable

Current revival status:
- present in source
- conditionally buildable
- not runtime-verified in the current environment

### `crayshmem`

What has to line up:
- `ENABLE_CRAY_SHMEM=ON`
- Cray SHMEM-capable environment/toolchain
- backend compiled into the current executable

Current revival status:
- present in source
- conditionally buildable
- not runtime-verified in the current environment

## Dormant is different from conditional

`mpi_pcl` should not be read the same way as the optional backends above.

It is not just “available when enabled.” The current verification record shows it
is blocked by a missing dependency/header and is therefore treated as dormant
rather than merely conditional.

## Practical troubleshooting order

If a backend name does not work, check in this order:
1. is it listed as conditional or dormant in the [Support Matrix](../support-matrix.md)?
2. was the right CMake option enabled for the build?
3. did the target environment actually provide the needed MPI/SHMEM capability?
4. is the backend compiled into the current `build/minimod` executable?
5. is there any actual runtime evidence for it in `VERIFICATION.md`?

## Where to look next

Use:
- [Build and Running](../build-and-running.md) for the build/configuration entry point
- [Communication index](index.md) for the backend family pages
- [Support Matrix](../support-matrix.md) for the current status labels
- `VERIFICATION.md` for what has actually been tried and observed

## See also

- [Communication index](index.md)
- [Communication Surface Reference](surface-reference.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- `VERIFICATION.md`
