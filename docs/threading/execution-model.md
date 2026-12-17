# Threading Execution Model

This page summarizes the local threading abstraction MiniMOD exposes today.

## Current public threading surface

From the current `src/threads.h` / `src/threads.cpp` wrapper, MiniMOD exposes a
small request-oriented local execution model:

- `threads_load(name)`
- `threads_init(request, num_threads)`
- `threads_run(request, func, args)`
- `threads_synch(request)`
- `threads_begin_critical(request)`
- `threads_end_critical(request)`
- `threads_clean(request)`
- `threads_unload()`

The backend-specific state is carried through an opaque `threads_request*`.

## The simplest way to think about it

MiniMOD’s current threading layer is a local SPMD-style execution wrapper.

The expected lifecycle is:
1. load a threading backend
2. initialize a request for some number of threads
3. run one function across those local threads
4. use barrier / critical helpers inside that execution when needed
5. clean the request
6. unload the backend

That means the abstraction is centered on **parallel function execution**, not on
persistent task submission or general executor semantics.

## What current backends must provide

A threading backend in the current MiniMOD model is expected to provide:
- request creation/destruction
- a way to run one function across the requested local thread count
- barrier-style synchronization
- critical-section helpers

This is why the current active backends are straightforwardly:
- [`pthreads`](pthreads.md)
- [`openmp`](openmp.md)

Both match the current “run one function across local threads” model well.

## Why this matters for the roadmap

This abstraction shape explains a major roadmap distinction:

### Natural additions under the current model

These fit reasonably well without changing the public threading contract much:
- serial backend
- `std::thread` backend
- affinity-aware variants of the current local-thread model

### Additions that likely require abstraction growth

These do **not** fit as naturally because they want a different local execution
model:
- persistent worker / executor-style models
- task runtimes and work-stealing systems
- device/GPU execution backends

Those are not just “another backend name” under the current surface; they likely
require widening the threading API itself.

## Relationship to kernels

The current kernel family assumes this request-oriented model directly.

In practice that means kernels are generally written to:
- initialize a local thread request during kernel execution
- run one threaded worker function over that request
- use the threading wrapper for barriers where needed
- clean the request before returning

This model is visible in the active benchmark and application kernels and is one
reason why the current threading story is easy to reason about but less flexible
than a task/executor design.

## What this page is useful for

Use this page when you need a compact answer to:
- what MiniMOD currently means by a “threading backend”
- why `pthreads` and `openmp` are first-class active fits
- why future task/executor/device work is classified as a larger abstraction change

## See also

- [Threading index](index.md)
- [Support Matrix](../support-matrix.md)
- [Build and Running](../build-and-running.md)
- [Surface Expansion and Gaps](../research-directions/surface-expansion-and-gaps.md)
- `src/threads.h`
- `src/threads.cpp`
