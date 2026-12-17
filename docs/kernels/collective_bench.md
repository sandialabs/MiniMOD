# `collective_bench`

`collective_bench` is the active MiniMOD kernel for exercising and timing the
public collective communication wrapper surface.

## What it models

- barrier behavior
- broadcast behavior
- reduction behavior
- allreduce behavior
- allgather behavior
- optional short correctness-oriented verification mode over a bounded size range

## Why it matters

This kernel is the clearest direct check that the declared collective wrapper is
aligned with real runtime behavior.

It is especially useful because it keeps collective-surface verification separate
from application kernels and makes it easier to validate the communication layer
itself.

## CLI shape

The active kernel supports short-run controls including:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--verify`

Example verified command:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

## Communication / granularity / threading shape

- communication shape: collective operations rather than stencil-style halo exchange
- granularity shape: not the main subject here; `bulk` is typically used for the
  practical short verification path
- threading shape: usually exercised with `pthreads` in the current verification lanes

## Current status

**Actively verified**

Targeted short collective verification now exists across the active MPI backends,
and the `mpi_pt2pt` form is part of the short regression lane.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed commands and backend coverage
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- it is a communication-surface verification kernel rather than a representative
  application kernel
- the broader/heavier collective sweep remains distinct from the practical short
  verification shape

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
