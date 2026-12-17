# `channel_bench`

`channel_bench` is the active MiniMOD kernel for directly exercising the public
channel communication abstraction.

## What it models

- direct channel-based communication behavior
- a fine-grained mode that sends one element at a time
- a bulk mode that sends one large message
- optional correctness verification over a bounded size range

## Why it matters

This kernel is useful because it isolates the channel abstraction from more
application-shaped kernels.

It therefore provides a clearer view of:
- per-entry send behavior
- bulk-send behavior
- backend differences in the channel layer
- correctness and timing of the active channel wrapper surface

## CLI shape

The active kernel supports:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--verify`
- `--no-verify`

Example verified command:

```sh
mpirun -n 2 ./build/minimod channel_bench mpi_pt2pt bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
```

## Communication / granularity / threading shape

- communication shape: direct channel communication rather than stencil-style exchange
- granularity shape: usually paired with `bulk` in the practical verification
  path because the channel abstraction itself is the subject
- threading shape: exercised with `pthreads` in the current verification work

## Current status

**Actively verified**

This kernel now has verification-friendly CLI controls and successful targeted
short runtime coverage across the active MPI backends.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed commands and backend coverage
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the original default sweep was too heavy for practical smoke-test use, which is
  why the shorter CLI-controlled verification shape was added
- this is a communication-surface benchmark rather than an application kernel

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [`collective_bench`](collective_bench.md)
