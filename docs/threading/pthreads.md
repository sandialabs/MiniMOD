# `pthreads`

`pthreads` is the baseline active threading backend in MiniMOD.

## What it provides

This backend implements the current local SPMD-style threading abstraction using
POSIX threads.

The active threading wrapper expects backends to support:
- request initialization
- one parallel `run(...)` entry over some number of local threads
- barrier synchronization
- critical-section helpers
- request cleanup

## Why it matters

`pthreads` is the default actively verified threading backend and the one most of
the current runtime evidence relies on.

It is the clearest baseline for:
- on-node threading behavior in the current tree
- comparing against the conditional `openmp` path
- future work such as serial or affinity-aware backends

## Implementation notes

From the current implementation:
- a request owns the thread array, argument wrappers, barrier, and mutex
- `threads_run(...)` launches `num_threads - 1` worker threads and executes the
  final worker inline in the caller thread
- barrier operations use `pthread_barrier_wait`
- critical sections use a request-owned mutex

## Current status

**Actively verified**

This backend is the primary active local-threading path in the current revival
work.

## Verification evidence

See:
- `VERIFICATION.md` for the many executed commands using `pthreads`
- `README.md` for the current threading-backend status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the current threading abstraction is still bulk-SPMD oriented rather than
  task-oriented
- there is not yet a separate always-available `serial` backend for lower-noise
  local-overhead baselines

## See also

- [Threading index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
