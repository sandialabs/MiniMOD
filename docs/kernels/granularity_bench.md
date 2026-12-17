# `granularity_bench`

`granularity_bench` is the active MiniMOD kernel for exercising granularity-
policy behavior more directly than the application kernels do.

## What it models

- granularity-policy behavior over a size/chunk sweep
- chunk-count variation over a bounded range
- optional correctness-oriented verification mode
- short verification-oriented command shapes suitable for backend-spanning checks

## Why it matters

This kernel is one of the clearest built-in tools for studying how MiniMOD’s
communication/computation progression policies differ in practice.

It is especially relevant to the project because it can help separate:
- policy overhead
- backend realization effects
- kernel/application effects

## CLI shape

The active kernel supports:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--min-chunks <n>`
- `--max-chunks <n>`
- `--verify`

Example verified command:

```sh
mpirun -n 2 ./build/minimod granularity_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
```

## Communication / granularity / threading shape

- communication shape: backend-selected communication used to realize the tested
  granularity behavior
- granularity shape: the subject of the benchmark rather than just a kernel parameter
- threading shape: currently exercised with `pthreads` in the verification work

## Current status

**Actively verified**

This kernel now has verification-friendly CLI controls and successful targeted
short runtime coverage across the active MPI backends.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed commands and backend coverage
- `README.md` for the current support snapshot
- `ROADMAP.md` for its role in the overhead/policy-evaluation direction

## Known caveats

- the short verification shape is useful for smoke coverage, but it is not a
  substitute for full performance study methodology
- the kernel is most useful when interpreted alongside the application kernels,
  not in isolation

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [Research Directions](../research-directions/index.md)
