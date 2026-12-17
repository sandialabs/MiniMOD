# `mpi_rma`

`mpi_rma` is the active MPI communication backend in MiniMOD that realizes the
channel abstraction using MPI one-sided window operations.

## What it provides

This backend implements the current public communication wrapper using MPI
collectives plus RMA-style channel movement.

The active public wrapper surface includes:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

## Why it matters

`mpi_rma` is the clearest active backend for studying how MiniMOD’s abstractions
behave over a one-sided communication realization rather than request-driven
send/recv behavior.

It is also important because it supplies a native `channel_send_range(...)`
implementation, which makes it valuable for comm/gran seam verification.

## Implementation notes

From the current implementation:
- receive storage is allocated with `MPI_Win_allocate`
- channel phases use `MPI_Win_fence`
- individual sends use `MPI_Put`
- range sends are implemented natively with a single `MPI_Put` over the selected
  contiguous region
- collective operations still map directly to MPI collectives

## Current status

**Actively verified**

This backend is on the active path and is included in the broader backend-
spanning verification work.

## Verification evidence

See:
- `VERIFICATION.md` for executed `mpi_rma` commands and the noted environment-
  local OSC/UCX warnings
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- successful runs in the current environment have emitted recurring Open MPI
  OSC/UCX warnings on stderr, though the commands still completed successfully
- the backend expands the *realization* of the current wrapper, but not the set
  of public collectives the wrapper exposes

## See also

- [Communication index](index.md)
- [Support Matrix](../support-matrix.md)
- [`mpi_pt2pt`](mpi_pt2pt.md)
- [`mpi_pers`](mpi_pers.md)
