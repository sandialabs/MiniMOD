# Communication Backends

MiniMOD communication backends implement the messaging substrate behind the
public communication wrapper.

## Current active backends
- [`mpi_pt2pt`](mpi_pt2pt.md)
- [`mpi_pers`](mpi_pers.md)
- [`mpi_rma`](mpi_rma.md)

## Conditional or dormant backends
- [`mpi_part`](mpi_part.md)
- [`openshmem`](openshmem.md)
- [`crayshmem`](crayshmem.md)
- [`mpi_pcl`](mpi_pcl.md)

## Quick reference

- [Communication Surface Reference](surface-reference.md)
- [Optional and Conditional Communication Backends](optional-backends.md)

## Current public communication surface

The current public wrapper supports:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

That means redistribution-style collectives such as `alltoall` / `alltoallv`
remain roadmap items rather than current public capabilities.

See also:
- [Documentation home](../index.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Research Directions](../research-directions/index.md)

## Current source of truth

See:
- [Communication Surface Reference](surface-reference.md) for the current wrapper/back-end overview
- `VERIFICATION.md` for runtime evidence
- `ROADMAP.md` for communication-surface expansion plans
