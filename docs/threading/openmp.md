# `openmp`

`openmp` is the conditional OpenMP threading backend in MiniMOD.

## What it provides

This backend implements the current local SPMD-style threading abstraction using
OpenMP parallel regions and an OpenMP lock for the critical-section helpers.

The active threading wrapper expects backends to support:
- request initialization
- one parallel `run(...)` entry over some number of local threads
- barrier synchronization
- critical-section helpers
- request cleanup

## Why it matters

`openmp` is valuable because it gives MiniMOD a second local threading backend
under the same public abstraction, making it possible to compare backend
realizations of the same kernel shape.

It is also useful because:
- it is available through standard compiler/runtime support when enabled
- it allows the canonical `heat_diffusion_2d` kernel to be exercised without a
  separate OpenMP-specific kernel name

## Implementation notes

From the current implementation:
- the backend stores the requested thread count in a request object
- `threads_run(...)` sets the OpenMP thread count and enters an OpenMP parallel
  region
- each thread calls the shared MiniMOD worker function with its thread id and
  the team size
- critical sections are implemented with an OpenMP lock

## Current status

**Conditional / verified when enabled**

This backend is only available when OpenMP is enabled and found during the build,
but it has been exercised successfully in the current environment through the
canonical `heat_diffusion_2d` path.

## Verification evidence

See:
- `VERIFICATION.md` for the executed OpenMP-backed heat-diffusion command
- `README.md` for the current threading-backend status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- availability depends on build-time OpenMP discovery
- the current threading abstraction remains bulk-SPMD oriented, so this backend
  does not represent a task-runtime or executor-style execution model

## See also

- [Threading index](index.md)
- [Support Matrix](../support-matrix.md)
- [`pthreads`](pthreads.md)
