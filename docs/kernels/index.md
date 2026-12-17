# Kernels

MiniMOD kernels represent the benchmark or mini-application behavior being
executed over the selected communication, granularity, and threading modules.

## Current kernel groups

### Structured stencil / PDE-style kernels
- [`heat_diffusion_2d`](heat_diffusion_2d.md)
- [`jacobi_residual_2d`](jacobi_residual_2d.md)
- [`heat_diffusion_3d`](heat_diffusion_3d.md)

### Timing / benchmark kernels
- [`cmb`](cmb.md)
- [`collective_bench`](collective_bench.md)
- [`channel_bench`](channel_bench.md)
- [`granularity_bench`](granularity_bench.md)
- [`partitioned_send_bench`](partitioned_send_bench.md)

## Quick reference

- [Kernel CLI Reference](cli-reference.md)
- [Kernel Classes and Coverage](classes-and-coverage.md)

## What should live here over time

Each kernel page should eventually record:
- public loader name
- what application/communication class it represents
- CLI arguments
- expected communication shape
- granularity/threading behavior worth noting
- current verification evidence
- known caveats

See also:
- [Documentation home](../index.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Research Directions](../research-directions/index.md)

## Current source of truth

For the most current cross-cutting kernel details, use:
- [Kernel CLI Reference](cli-reference.md) for compact invocation guidance
- [Kernel Classes and Coverage](classes-and-coverage.md) for the current workload-class view
- `VERIFICATION.md` for commands actually run
- `ROADMAP.md` for planned kernel-class expansion
