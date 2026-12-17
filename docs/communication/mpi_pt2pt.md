# `mpi_pt2pt`

`mpi_pt2pt` is the baseline active MPI communication backend in MiniMOD.

## What it provides

This backend implements the current public communication wrapper over MPI using
conventional point-to-point and collective MPI operations.

The active public wrapper surface includes:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

## Why it matters

`mpi_pt2pt` is the simplest active communication backend to reason about and is
the default baseline for much of the current verification work.

It is especially useful because:
- it has broad runtime evidence in the current revival effort
- it provides the generic fallback path for `comm_channel_send_range(...)` when a
  native backend-specific range-send hook is not supplied
- it is the least environment-specific of the active communication backends

## Implementation notes

From the current implementation:
- communication requests allocate receive buffers and manage MPI request objects
- channel sends use `MPI_Isend`
- channel completion uses `MPI_Waitall`
- collective operations map directly to MPI collectives
- threaded initialization requests `MPI_THREAD_MULTIPLE` when the caller says the
  thread level is needed

## Current status

**Actively verified**

This backend has broad runtime evidence across the current active kernels and is
the baseline path used in the short regression lane.

## Verification evidence

See:
- `VERIFICATION.md` for executed commands involving `mpi_pt2pt`
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- although this backend can participate in range-send-style granularity modes,
  the public `send_range` behavior is satisfied via the generic wrapper fallback
  rather than a native backend-specific range-send implementation
- it does not by itself solve the current communication-surface gaps around
  collectives such as `alltoallv`

## See also

- [Communication index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
