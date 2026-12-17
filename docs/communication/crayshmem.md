# `crayshmem`

`crayshmem` is a conditional MiniMOD communication backend implemented on top of
Cray SHMEM.

## What it provides

From the current source, this backend implements:
- the standard MiniMOD collective wrapper surface: barrier, broadcast, reduce,
  allreduce, and allgather
- channel setup/start/send/end/finalize
- the “unknown-size” channel helper hooks used by older unstructured paths

Its point-to-point path is built around `shmem_putmem(...)` over symmetric SHMEM
buffers.

## Why it matters

This backend represents an in-tree SHMEM-family transport option for systems
where Cray SHMEM is the relevant PGAS/runtime environment.

It is therefore mainly valuable for:
- portability to SHMEM-oriented HPC environments
- comparing transport families under the same MiniMOD wrapper surface
- preserving an experimental path beyond the currently active MPI-family backends

## Implementation notes

From the current implementation:
- initialization uses `shmem_init()` or `shmemx_init_thread(...)` depending on
  thread requirements
- channels use symmetric SHMEM buffers and `shmem_putmem(...)`
- collectives are realized through SHMEM broadcast/reduction/fcollect routines
- unlike `openshmem`, the current load surface does not advertise a native
  `channel_send_range(...)` hook

## Current status

**Conditional**

This backend is present in the source tree, but depends on optional build and
runtime Cray SHMEM availability.

It has not been runtime-verified in the current revival environment.

## Verification evidence

See:
- `VERIFICATION.md` for what has and has not yet been exercised
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)

## Known caveats

- this backend is not part of the currently verified active-core path
- practical availability depends on a Cray SHMEM-capable build/runtime
- the backend appears to preserve some older helper-hook surface that is less
  central to the current actively documented public path

## See also

- [Communication index](index.md)
- [`openshmem`](openshmem.md)
- [`mpi_pt2pt`](mpi_pt2pt.md)
