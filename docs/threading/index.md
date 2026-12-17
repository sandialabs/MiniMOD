# Threading Backends

MiniMOD threading backends control local parallel execution within each rank.

## Current active / conditional backends
- [`pthreads`](pthreads.md)
- [`openmp`](openmp.md) *(conditional when OpenMP is enabled and found)*

## Quick reference

- [Threading Execution Model](execution-model.md)

## Current shape of the abstraction

The current threading abstraction is a simple local SPMD-style execution model:
- initialize a request
- run one function over some number of local threads
- use barrier / critical helpers when needed
- clean the request

That makes `serial` and `std::thread` style additions relatively natural, while
more task-oriented or executor-style backends would likely require widening the
abstraction.

See also:
- [Documentation home](../index.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Research Directions](../research-directions/index.md)

## Current source of truth

See:
- [Threading Execution Model](execution-model.md) for the current API/abstraction summary
- `VERIFICATION.md` for runtime evidence
- `ROADMAP.md` for threading expansion plans and gap analysis
