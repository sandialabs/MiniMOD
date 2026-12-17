# Communication Surface Reference

This page summarizes the public communication wrapper MiniMOD exposes today and
how the current backend family fits underneath it.

## Current public wrapper surface

MiniMOD’s current public communication layer exposes two kinds of operations.

### Channel operations

The current wrapper supports:
- init
- start
- send
- `send_range`
- end
- finalize

These are the operations most directly involved in the active stencil and
message-progression paths.

### Collective operations

The current wrapper supports:
- barrier
- broadcast
- reduce
- allreduce
- allgather

These are enough for the currently active kernels, including the newer
`jacobi_residual_2d` residual-reduction path and the collective benchmark.

## What is actively verified today

The currently active and verified MPI-family backends are:
- [`mpi_pt2pt`](mpi_pt2pt.md)
- [`mpi_pers`](mpi_pers.md)
- [`mpi_rma`](mpi_rma.md)

The current verification record establishes that all three have direct runtime
coverage on the declared collective wrapper surface.

## Important backend distinctions

### `mpi_pt2pt`

- baseline active backend
- broad runtime evidence
- used as the main default-path communication reference
- does not provide a native range-send hook, so `send_range` uses the generic
  wrapper fallback path

### `mpi_pers`

- persistent-request MPI backend
- active and verified in targeted backend-spanning checks
- useful for comparing persistent communication semantics against the default
  point-to-point path

### `mpi_rma`

- one-sided / RMA-oriented backend
- active and verified in targeted backend-spanning checks
- important because it provides a native `send_range` path
- in the current environment, successful runs emitted Open MPI OSC/UCX warnings,
  which are documented in the verification record

## Conditional and dormant backends

The source tree also contains:
- [`mpi_part`](mpi_part.md)
- [`openshmem`](openshmem.md)
- [`crayshmem`](crayshmem.md)
- [`mpi_pcl`](mpi_pcl.md)

These matter for understanding the overall communication story, but they are not
part of the currently verified active core.

## Native vs fallback `send_range`

One important verified seam in the current MiniMOD communication story is the
`send_range` path:
- on `mpi_pt2pt`, it goes through the generic wrapper fallback
- on `mpi_rma`, it goes through a backend-native range-send implementation

That distinction matters because several granularity policies, especially the
`*_nminus` forms, are sensitive to whether a range send is realized natively or
by repeated per-entry sends.

## Current communication limits

The wrapper does **not** currently expose public support for:
- `alltoall`
- `alltoallv`
- `scatter` / `gather` families
- neighborhood collectives
- richer atomic/accumulate/fetch-op one-sided semantics

Those remain roadmap items rather than current public capabilities.

## Why this page is useful

Use this page when you need a compact answer to:
- what the communication abstraction currently exposes
- which backends are part of the active verified core
- which backend differences matter to current granularity behavior
- where the communication roadmap starts requiring wrapper expansion rather than
  just another backend name

## See also

- [Communication index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Verification Coverage Map](../testing/coverage-map.md)
- [Surface Expansion and Gaps](../research-directions/surface-expansion-and-gaps.md)
