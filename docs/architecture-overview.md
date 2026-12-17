# Architecture Overview

This page summarizes how MiniMOD fits together as a runtime-composed benchmark
framework.

## The four runtime-selected layers

MiniMOD is organized around four selectable module families:
- kernels
- communication backends
- granularity modules
- threading backends

A run does not pick one monolithic benchmark configuration compiled in advance.
Instead, the executable builds a stack from those four module names at runtime.

## The key orchestration files

The most important top-level orchestration files are:
- `src/driver.cpp`
- `src/kernel.cpp`
- `src/comm.cpp`
- `src/gran.cpp`
- `src/threads.cpp`

A useful way to think about them is:
- `driver.cpp` assembles and tears down the run
- the other four files are family-specific loader/wrapper layers

## Driver role

The driver expects:

```sh
./build/minimod <kernel> <comm> <granularity> <threading> [kernel_args...]
```

From the current implementation, startup proceeds in this order:
1. load the threading backend
2. load the granularity module
3. load the communication backend
4. initialize granularity
5. initialize communication with the granularity module’s thread requirement
6. discover rank and job size
7. load the kernel
8. pass remaining arguments to the kernel parser
9. run the kernel
10. clean up kernel, granularity, communication, and threading state

That order is an important part of the architecture, not just an implementation
detail.

## Loader / dispatch pattern

Each major family uses the same broad pattern:
- allocate a function-table object
- match a public module name string
- call the module-specific `*_load(...)` routine
- use the populated function pointers through a thin wrapper layer

Examples:
- `src/kernel.cpp` owns `active_kernel`
- `src/comm.cpp` owns `active_comm`
- `src/gran.cpp` owns `active_gran`
- `src/threads.cpp` owns `active_threads`

This design is why public loader names are such an important part of MiniMOD’s
interface contract.

## Kernel layer

The kernel wrapper is responsible for:
- resolving the public kernel name
- carrying rank/job metadata into the loaded kernel table
- parsing kernel-specific trailing arguments
- invoking kernel init/run/clean behavior

One subtle detail of the current implementation is that kernels inherit a default
`parse_args(...)` hook unless they provide a real one.

## Communication layer

The communication wrapper exposes the current public communication surface:
- channel init/start/send/send_range/end/finalize
- barrier, broadcast, reduce, allreduce, allgather

A key architectural detail is that `comm_channel_send_range(...)` is allowed to be
backend-native, but the wrapper also provides a generic fallback by repeatedly
calling `channel_send(...)` when a backend does not implement a dedicated range
hook.

That fallback matters to current range-send-sensitive granularity policies.

## Granularity layer

The active public granularity wrapper is centered on structured stencil-style
progression through the `gran_stencil_*` family:
- `gran_stencil_init(...)`
- `gran_stencil_start(...)`
- `gran_stencil_ready(...)`
- `gran_stencil_end(...)`
- `gran_stencil_finish(...)`

The wrapper also exposes `gran_thread_req()`, which is how the granularity module
communicates whether the selected communication backend must support threaded use.

This is one of the clearest cross-layer couplings in the current architecture.

## Threading layer

The threading wrapper exposes a small request-oriented local execution model:
- load a backend
- initialize a `threads_request*`
- run one function across local threads
- use synchronization/critical helpers as needed
- clean the request
- unload the backend

This is why `pthreads` and `openmp` fit the current architecture naturally, while
executor/task/device-oriented backends would likely require widening the public
threading abstraction.

## Where the current abstraction boundaries are

The architecture is deliberately modular, but not infinitely general.

Important current boundaries include:
- communication only exposes a modest collective surface today
- granularity is strongly structured/stencil-oriented in its public wrapper
- threading is request-oriented and SPMD-style rather than task/executor-oriented

Many roadmap items are really about whether those boundaries should widen.

## Why this page is useful

Use this page when you need a compact answer to:
- how MiniMOD assembles a run from module names
- why loader names and support labels matter so much
- where the current architecture is flexible versus where it is intentionally narrow

Then move to the family pages for deeper detail:
- [Communication Surface Reference](communication/surface-reference.md)
- [Granularity Policy Reference](granularity/policy-reference.md)
- [Threading Execution Model](threading/execution-model.md)
- [Kernel Classes and Coverage](kernels/classes-and-coverage.md)

## See also

- [Documentation home](index.md)
- [Getting Started](getting-started.md)
- [Build and Running](build-and-running.md)
- [Support Matrix](support-matrix.md)
- [Surface Expansion and Gaps](research-directions/surface-expansion-and-gaps.md)
