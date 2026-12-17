# `jacobi_residual_2d`

`jacobi_residual_2d` is a 2D structured-stencil kernel that adds a per-iteration
global residual reduction to the same general problem shape as
`heat_diffusion_2d`.

## What it models

- a 2D structured stencil / Jacobi-style update
- 4-direction halo exchange
- threaded local compute
- a per-iteration global residual calculation via `allreduce`

## Why it matters

This kernel expands MiniMOD’s application coverage beyond pure halo-exchange
stencil timing by introducing a solver-style synchronization point in each
iteration.

That makes it a useful bridge between:
- structured PDE-like kernels
- iterative solver behavior
- communication patterns that mix local halo exchange with global reduction

## CLI shape

The active kernel uses:
- `-x <halo_x>`
- `-y <halo_y>`
- `-t <threads>`
- `-p <part_size>`
- `-i <iterations>`

Example verified command:

```sh
mpirun -n 2 ./build/minimod jacobi_residual_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2 -i 2
```

## Communication / granularity / threading shape

- communication shape: 2D nearest-neighbor halo exchange plus per-iteration
  global `allreduce`
- granularity shape: structured stencil release through the same general
  `gran_stencil_*` family used by the 2D heat kernel
- threading shape: local SPMD-style threaded loop execution

## Current status

**Active but lightly verified**

This kernel is on the active build/loader path and has initial successful short
runtime coverage on `mpi_pt2pt`, but it is not yet part of the broader scripted
verification lanes.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed command and output summary
- `ROADMAP.md` for how this kernel fits the broader kernel-class expansion plan
- `docs/testing/index.md` for the verification entry point

## Known caveats

- current runtime evidence is still limited to an initial short `mpi_pt2pt`
  smoke shape
- it has not yet been promoted into broader backend-spanning scripted coverage

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [`heat_diffusion_2d`](heat_diffusion_2d.md)
- [`heat_diffusion_3d`](heat_diffusion_3d.md)
