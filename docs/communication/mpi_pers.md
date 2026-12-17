# `mpi_pers`

`mpi_pers` is the active MPI communication backend in MiniMOD that builds its
channel behavior around MPI persistent communication requests.

## What it provides

This backend implements the current public communication wrapper using MPI
collectives plus persistent request-based channel setup.

The active public wrapper surface includes:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

## Why it matters

`mpi_pers` is useful because it represents a distinct communication realization
from the baseline `mpi_pt2pt` path while still fitting the same public wrapper.

It allows MiniMOD to compare:
- regular point-to-point request setup and launch
- persistent-request setup with repeated start/wait execution
- backend-sensitive differences under the same kernel/granularity shape

## Implementation notes

From the current implementation:
- receive and send operations are created with `MPI_Recv_init` / `MPI_Send_init`
- each communication phase reuses those persistent requests via `MPI_Start`
- completion is handled with `MPI_Waitall`
- collective operations map directly to MPI collectives

## Current status

**Actively verified**

This backend is on the active path and is included in the broader backend-
spanning verification work.

## Verification evidence

See:
- `VERIFICATION.md` for executed `mpi_pers` commands
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- like the rest of the current communication wrapper, it still does not expose
  redistribution collectives such as `alltoallv`
- its value is in comparing backend realization under the current wrapper, not
  in expanding the public communication surface by itself

## See also

- [Communication index](index.md)
- [Support Matrix](../support-matrix.md)
- [`mpi_pt2pt`](mpi_pt2pt.md)
- [`mpi_rma`](mpi_rma.md)
