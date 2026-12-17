# `heat_diffusion_2d`

`heat_diffusion_2d` is the canonical public heat-diffusion kernel in MiniMOD.
It is the current reference structured-stencil mini-application in the active
surface.

## What it models

- a 2D structured heat-diffusion style computation
- a 5-point stencil
- 4-direction halo exchange
- threaded local computation over each rank-local subdomain

## Why it matters

This kernel is the clearest current “application kernel” baseline in the active
MiniMOD tree. It is the anchor point for comparing:
- communication backends
- granularity policies
- threading backends
- future sibling kernels such as `jacobi_residual_2d` and `heat_diffusion_3d`

## CLI shape

The active kernel uses:
- `-x <halo_x>`
- `-y <halo_y>`
- `-t <threads>`
- `-p <part_size>`

Example verified commands:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

## Communication / granularity / threading shape

- communication shape: nearest-neighbor 2D halo exchange
- granularity shape: structured stencil release through the `gran_stencil_*`
  interface
- threading shape: local SPMD-style threaded loop execution

## Current status

**Actively verified**

This kernel is currently the canonical public heat-diffusion path and has direct
runtime evidence on both:
- `pthreads`
- `openmp` *(when enabled/found)*

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed commands and outcomes
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing/verification entry point

## Known caveats

- it represents the canonical structured 2D stencil path, but not the full range
  of application classes MiniMOD now aims to cover
- it should remain stable and clearly named; future variants should be added as
  distinct kernels rather than reviving older legacy names

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [`jacobi_residual_2d`](jacobi_residual_2d.md)
- [`heat_diffusion_3d`](heat_diffusion_3d.md)
