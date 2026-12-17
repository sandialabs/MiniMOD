# Kernel Classes and Coverage

This page summarizes what kinds of workload behavior the current active MiniMOD
kernel set covers today.

## Why this page exists

MiniMOD’s kernel list is no longer just one heat-diffusion path plus one timing
benchmark, but the current set still does not cover every important HPC
application class.

This page helps answer two questions quickly:
- what kinds of workloads the current active kernels already represent
- what important workload classes are still missing or only roadmap-level

## Current active kernel families

The current active kernel set falls into two broad groups.

### Structured stencil / PDE-style kernels

- [`heat_diffusion_2d`](heat_diffusion_2d.md)
- [`jacobi_residual_2d`](jacobi_residual_2d.md)
- [`heat_diffusion_3d`](heat_diffusion_3d.md)

These cover the most important current application-shaped path in MiniMOD:
structured nearest-neighbor halo exchange.

### Timing / communication / policy benchmarks

- [`cmb`](cmb.md)
- [`collective_bench`](collective_bench.md)
- [`channel_bench`](channel_bench.md)
- [`granularity_bench`](granularity_bench.md)
- [`partitioned_send_bench`](partitioned_send_bench.md)

These cover timing-driven messaging, collective behavior, direct channel
behavior, granularity-policy effects, and threaded partitioned-send-style
experiments.

## What each current kernel class contributes

### `heat_diffusion_2d`

Current role:
- canonical structured 2D halo-exchange application kernel
- baseline public heat-diffusion path
- main user-facing stencil reference in the active core

### `jacobi_residual_2d`

Current role:
- extends the 2D structured stencil class with a per-iteration global reduction
- covers the “stencil plus collective convergence metric” class that
  `heat_diffusion_2d` does not

### `heat_diffusion_3d`

Current role:
- extends structured stencil coverage into 3D with 6-face halo exchange
- makes the active application set less tied to only 2D decomposition behavior

### `cmb`

Current role:
- timing-driven peer messaging benchmark
- strongest current foundation for replay and thread-variation research
- useful across many communication and granularity combinations

### `collective_bench`

Current role:
- direct exercise of the declared collective wrapper surface
- keeps barrier, broadcast, reduce, allreduce, and allgather grounded in runtime evidence

### `channel_bench`

Current role:
- direct exercise of the public channel abstraction
- separates channel behavior from more application-shaped kernel logic

### `granularity_bench`

Current role:
- direct exercise of policy-oriented progression behavior
- one of the clearest built-in tools for comparing granularity modules more directly

### `partitioned_send_bench`

Current role:
- thread-count and partitioned-send-style benchmark path
- covers a more threaded, communication/computation-interplay-heavy benchmark shape

## What the current set covers well

The current active kernel set now covers:
- structured 2D halo exchange
- structured 3D halo exchange
- stencil-plus-global-reduction behavior
- direct channel behavior
- declared collective wrapper behavior
- timing-driven peer messaging
- granularity-policy comparison
- threaded partitioned-send-style experiments

That is a much broader surface than a single canonical stencil plus a few legacy
microbenchmarks.

## Important classes still missing

The roadmap still identifies several important workload classes that are not yet
first-class active kernels.

### Sparse / irregular iterative solver behavior

Example roadmap candidate:
- `csr_spmv`

Gap filled:
- sparse memory access
- irregular neighbor/import behavior
- reduction-heavy iterative outer loops

### Dense collective-heavy panel movement

Example roadmap candidate:
- `summa_lite`

Gap filled:
- dense linear algebra communication shapes
- 2D process-grid panel movement
- heavier rooted/broadcast-style redistribution patterns

### Dynamic migration / irregular ownership change

Example roadmap candidate:
- `particle_exchange`

Gap filled:
- moving ownership sets
- irregular variable-sized exchanges
- churnier communication than structured halos

### Global redistribution / transpose workloads

Example roadmap candidate:
- `transpose_fft` / `alltoallv_redistribute`

Gap filled:
- all-to-all redistribution
- packing/unpacking dominated communication
- workloads outside the current nearest-neighbor bias

## Why these gaps matter

These missing classes are not all equivalent.

Some can likely be added under the current abstractions with moderate effort,
while others require communication or granularity wrapper expansion. That is why
kernel expansion in MiniMOD is tightly linked to the broader roadmap discussion
about abstraction gaps.

## How to use this page

Use this page when you need a compact answer to:
- what current workload classes MiniMOD already represents
- why the active kernel set is broader than it first appears
- what application classes still justify future kernel work

Then move to:
- the individual kernel pages for module-specific details
- the research-direction pages for why these gaps matter scientifically
- `ROADMAP.md` for the detailed planning view

## See also

- [Kernels index](index.md)
- [Kernel CLI Reference](cli-reference.md)
- [Surface Expansion and Gaps](../research-directions/surface-expansion-and-gaps.md)
- [Support Matrix](../support-matrix.md)
- `ROADMAP.md`
