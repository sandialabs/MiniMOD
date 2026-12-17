# `cmb`

`cmb` is the core timing-driven communication benchmark kernel in MiniMOD and is
currently the strongest existing foundation for the project’s research-oriented
replay and thread-variation goals.

## What it models

- configurable peer-to-peer message exchange over the selected communication backend
- repeated iterations of local compute followed by communication progression
- per-thread computation time derived from a fixed value, noisy sampling,
  laggard mode, or file-driven input
- optional correctness validation of the transferred buffer contents
- machine-readable summary output for timing, message rate, and bandwidth results

## Why it matters

`cmb` is the clearest current bridge between MiniMOD’s modular runtime surface and
its research direction around:
- replayable timing inputs
- thread-variation studies
- proxy/instrumentation-generated traces
- abstraction-overhead evaluation under controlled timing conditions

It is important not just because it communicates, but because it lets MiniMOD
change communication backend, granularity policy, and threading backend while
keeping the timing-driven kernel shape recognizable.

## CLI shape

The kernel currently supports options including:
- `-p <num>` number of peers
- `-i <num>` iterations
- `-m <num>` messages per peer per iteration
- `-s <size>` message size in bytes
- `-b <size>` total buffer size in bytes
- `-c <size>` cache size
- `-n <num>` processes per node
- `-t <num>` threads
- `-ct <ns>` simulated compute time
- `-cn <num>` noise fraction
- `-f <path>` file-driven compute-time input
- `-l` single laggard thread
- `-o` machine-readable output
- `-v` correctness validation

Important current semantics from the implementation:
- exactly one of `-s` or `-b` should be used; if neither is set, the kernel
  defaults to `-s 1024`
- `nmsgs` must equal `threads`
- message size must divide cleanly into doubles
- the job size must be even and large enough for the chosen peer pattern
- when `-f <path>` is used, each iteration reads one comma-separated line of
  per-thread compute times from the input file

Example verified commands:

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

## Output shape

On successful runs, rank 0 prints a `#STARTRESULTS` / `#ENDRESULTS` block with
aggregated timing, message-rate, and bandwidth metrics.

With `-o`, those values are emitted in a machine-oriented form instead of the more
verbose label-oriented output.

## Communication / granularity / threading shape

- communication shape: peer messaging driven through the selected comm backend
- granularity shape: depends strongly on the chosen granularity module, which is
  one reason this kernel is so useful for abstraction-overhead studies
- threading shape: local threaded compute plus communication progression, with
  one message partition per thread in the current implementation

## Current status

**Actively verified**

This kernel has broad active-path smoke coverage across the currently active MPI
backends and across the active loader-path granularity family.

## Verification evidence

See:
- `VERIFICATION.md` for the executed CMB commands and outcomes
- `ROADMAP.md` for replay/instrumentation and overhead-study directions
- [`verify-short.sh`](../testing/verify-short.md) for the current fast regression baseline
- [`verify-extended.sh`](../testing/verify-extended.md) for the broader active-backend lane

## Known caveats

- this kernel is powerful but still not fully documented as a complete argument-by-argument user manual
- file-driven timing input exists, but the broader trace-producer and replay workflow around it are still roadmap items
- validation mode is useful for correctness checking, but not for collecting meaningful performance data

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [Thread Variation and Replay](../research-directions/thread-variation-and-replay.md)
- [Framework Overhead Evaluation](../research-directions/framework-overhead.md)
