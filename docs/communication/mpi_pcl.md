# `mpi_pcl`

`mpi_pcl` is a dormant MiniMOD communication backend built around an MPIX-style
partitioned communication interface.

## What it provides

From the current source, this backend implements:
- the standard MiniMOD collective wrapper surface: barrier, broadcast, reduce,
  allreduce, and allgather
- channel setup/start/send/end/finalize
- channel progression using MPIX partitioned communication calls such as
  `MPIX_Psend_init(...)`, `MPIX_Precv_init(...)`, `MPIX_Start(...)`,
  `MPIX_Pready(...)`, and `MPIX_Wait(...)`

## Why it matters

Historically, this backend appears to represent an earlier or alternate
partitioned-communication path relative to `mpi_part`.

It remains useful to document because it explains why MiniMOD has more than one
partition-communication-shaped backend name in the tree and why only one of them
is still a realistic revival target.

## Current status

**Dormant**

This backend is not on the active build path and is currently not buildable in
this tree as verified during the revival work.

A standalone syntax check failed because `src/communication/comm_mpi_pcl.h`
includes a missing `mpipcl.h` header.

## Verification evidence

See:
- `VERIFICATION.md` for the standalone syntax-check failure and interpretation
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)

## Known caveats

- this backend is not merely unverified in the current environment; it is also
  currently blocked by a missing dependency/header
- it should therefore be treated differently from conditional-but-otherwise-
  plausible backends such as `mpi_part`, `openshmem`, and `crayshmem`
- any revival would first need to restore a buildable dependency story before
  runtime testing would make sense

## See also

- [Communication index](index.md)
- [`mpi_part`](mpi_part.md)
- [`partitioned_send_bench`](../kernels/partitioned_send_bench.md)
- [Support Matrix](../support-matrix.md)
