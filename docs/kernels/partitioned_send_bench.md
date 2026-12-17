# `partitioned_send_bench`

`partitioned_send_bench` is an active MiniMOD kernel for studying threaded,
partitioned-send-style behavior over a range of buffer sizes and thread counts.

## What it models

- thread-count scaling over a message-size sweep
- partitioned work decomposition across local threads
- communication/computation interplay with configurable compute time and noise
- a more benchmark-shaped trial loop than the current short smoke-test kernels

## Why it matters

This kernel is useful because it exercises a different corner of the framework
from the simpler channel and collective benchmarks: it combines threading,
partitioning, and communication behavior in one place.

It is especially relevant for:
- thread-count sensitivity
- partitioned progression studies
- comparing the cost of abstraction layers under a more involved trial structure

## CLI shape

The active kernel supports options including:
- `--i <iterations>`
- `--minT <threads>`
- `--maxT <threads>`
- `--numT <threads>`
- `--minB <bytes>`
- `--maxB <bytes>`
- `--ct <time>`
- `--n <noise>`

Example verified command:

```sh
mpirun -n 2 ./build/minimod partitioned_send_bench mpi_pt2pt bulk pthreads --i 1 --numT 1 --minB 64 --maxB 64 --ct 0 --n 0
```

## Communication / granularity / threading shape

- communication shape: partitioned-send-style threaded messaging behavior
- granularity shape: currently verified with `bulk` in the short smoke path
- threading shape: strongly central to the benchmark; thread count is one of the
  main experimental parameters

## Current status

**Actively verified**

This kernel is runnable on the active MPI backends and has short smoke coverage,
but it remains more benchmark-shaped than the shortest practical verification lane.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed commands and the testing-driven fixes
  that made the CLI-controlled short shape actually apply
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the current run loop still performs an additional built-in 56-thread trial,
  which makes it less verification-friendly than the newer compact benchmark shapes
- it is therefore active and verified, but not yet aligned with the lightest
  practical regression style used elsewhere

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [`channel_bench`](channel_bench.md)
