# Surface Expansion and Gaps

A major current research direction for MiniMOD is to broaden the framework so it
covers more application classes and more communication, granularity, and
threading behaviors without losing the clarity of the active core.

## Why this direction matters

Right now MiniMOD is no longer just a single canonical heat-diffusion path plus a
small set of communication microbenchmarks, but it is also not yet broad enough
to represent the full range of modern HPC application behavior.

The roadmap therefore treats expansion as selective and research-driven rather
than “add every backend and every kernel.”

## Current expansion foundation

The current revival has already expanded the active surface with:
- `jacobi_residual_2d` — adding stencil-plus-global-reduction behavior
- `heat_diffusion_3d` — adding 3D 6-face halo exchange behavior
- broader active documentation for communication, granularity, and threading modules
- support-matrix status labels that distinguish active, conditional, and dormant paths

These additions matter because they make it easier to see where the current
abstractions still fit well and where they start to run out of expressive power.

## Kernel-expansion direction

The roadmap’s next notable kernel classes include:
- `csr_spmv` for sparse iterative and irregular memory-access behavior
- `summa_lite` for dense collective-heavy panel movement
- `particle_exchange` for dynamic migration and irregular ownership changes
- `transpose_fft` / `alltoallv_redistribute` for global redistribution workloads

These do not all fit equally well under the current abstractions.

## Granularity-expansion direction

The current active public granularity family is rich in structured stencil-style
variants, but still narrow in scope.

The roadmap highlights possible additions such as:
- wavefront / directional readiness
- tile / block-step progression
- adaptive granularity
- unstructured neighborhood granularity
- device-aware / staged granularity

This is important because “more module names” is not the same thing as broader
policy coverage.

## Communication-expansion direction

The current public communication surface supports:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

That is enough for the current active kernels, but it leaves gaps for kernel
classes that need:
- `alltoall` / `alltoallv`
- `scatter` / `gather` families
- neighborhood collectives
- richer RMA atomics/accumulate/fetch-op semantics

## Threading-expansion direction

The current threading abstraction is still SPMD-style and centered on
`threads_run(...)` plus synchronization helpers.

That makes some additions relatively easy:
- serial backend
- `std::thread` backend
- affinity-aware variants

and makes others much more structural:
- persistent worker / executor models
- task runtimes
- device execution backends

## Key abstraction gaps

The roadmap currently identifies several especially important gaps:
- no public all-to-all redistribution surface in the communication wrapper
- latent unstructured granularity hooks that are not yet exposed as a supported public interface
- a threading API that is bulk-SPMD oriented rather than task/executor oriented
- no always-available serial backend for low-noise local-overhead baselining

These gaps matter because they determine whether a desired new kernel is a
straightforward addition or a real framework change.

## Practical use of this page

This page is best read as the bridge between the support matrix and the roadmap:
- the [Support Matrix](../support-matrix.md) explains what exists and how supported it is
- this page explains what kinds of new work are scientifically interesting next
- `ROADMAP.md` remains the detailed planning source with difficulty estimates and likely file touch points

## See also

- [Research Directions index](index.md)
- [Thread Variation and Replay](thread-variation-and-replay.md)
- [Framework Overhead Evaluation](framework-overhead.md)
- [Kernels](../kernels/index.md)
- [Communication Backends](../communication/index.md)
- [Granularity Modules](../granularity/index.md)
- [Threading Backends](../threading/index.md)
- `ROADMAP.md`
