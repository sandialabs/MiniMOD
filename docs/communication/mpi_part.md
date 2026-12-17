# `mpi_part`

`mpi_part` is a conditional MiniMOD communication backend built around MPI
partitioned point-to-point communication.

## What it provides

From the current source, this backend implements:
- the standard MiniMOD collective wrapper surface: barrier, broadcast, reduce,
  allreduce, and allgather
- channel setup/start/end/finalize
- channel progression using MPI partitioned communication calls

Its channel path uses:
- `MPI_Psend_init(...)`
- `MPI_Precv_init(...)`
- `MPI_Pready(...)`

## Why it matters

`mpi_part` is the clearest in-tree path toward standards-based partitioned
communication experiments under the current MiniMOD communication abstraction.

That makes it relevant to:
- partitioned progression studies
- comparisons against `mpi_pt2pt`, `mpi_pers`, and `mpi_rma`
- future partition-aware kernels and threaded communication experiments

## Current status

**Conditional**

This backend is present in the source tree, but its availability depends on a
build and MPI environment that expose the needed partitioned-communication
support.

In the current revival environment, a runtime attempt to load `mpi_part` failed
with `Module not found`, so it was not available in the built executable used for
verification.

## Verification evidence

See:
- `VERIFICATION.md` for the failed runtime load attempt and interpretation
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)

## Known caveats

- current support is environment-dependent rather than part of the verified core
- the backend is only as usable as the MPI implementation’s partitioned
  communication support in the target environment
- there is no current executed evidence for this backend in the active build used
  during the revival work

## See also

- [Communication index](index.md)
- [`mpi_pt2pt`](mpi_pt2pt.md)
- [`mpi_pers`](mpi_pers.md)
- [`partitioned_send_bench`](../kernels/partitioned_send_bench.md)
