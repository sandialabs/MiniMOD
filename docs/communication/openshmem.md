# `openshmem`

`openshmem` is a conditional MiniMOD communication backend implemented on top of
OpenSHMEM.

## What it provides

From the current source, this backend implements:
- the standard MiniMOD collective wrapper surface: barrier, broadcast, reduce,
  allreduce, and allgather
- channel setup/start/send/end/finalize
- a native `channel_send_range(...)` implementation

Its point-to-point path is built around OpenSHMEM one-sided puts via
`shmem_putmem(...)`.

## Why it matters

This backend is useful because it provides a PGAS-style transport option under
the same public MiniMOD wrapper used by the MPI-family backends.

It is especially relevant for:
- backend comparison studies
- one-sided communication experiments under the current wrapper shape
- granularity policies that benefit from native range-send support

## Implementation notes

From the current implementation:
- initialization uses `shmem_init()` or `shmem_init_thread(...)` depending on thread requirements
- channel sends use `shmem_putmem(...)`
- `channel_send_range(...)` is implemented directly for contiguous ranges
- collectives are realized with SHMEM broadcast/reduction/fcollect operations

## Current status

**Conditional**

This backend is present in the source tree, but depends on optional build and
runtime OpenSHMEM availability.

It has not been runtime-verified in the current revival environment.

## Verification evidence

See:
- `VERIFICATION.md` for what has and has not yet been exercised
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)

## Known caveats

- this backend is outside the currently verified active-core build/runtime path
- current status is conditional rather than actively verified
- any practical support claim still depends on having an OpenSHMEM-capable build
  and runtime environment

## See also

- [Communication index](index.md)
- [`mpi_rma`](mpi_rma.md)
- [`bins_nminus`](../granularity/bins_nminus.md)
- [`offload_bins_nminus`](../granularity/offload_bins_nminus.md)
