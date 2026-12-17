# `heat_diffusion_3d`

`heat_diffusion_3d` is the new 3D structured heat-diffusion style kernel in the
active MiniMOD tree.

## What it models

- a 3D structured stencil
- 6-face halo exchange
- threaded local computation over a rank-local volume
- flattened storage rather than the older 2D double-pointer style

## Why it matters

This kernel expands MiniMOD’s application surface from 2D stencil behavior into
3D surface/volume exchange behavior.

That makes it valuable for studying:
- larger nearest-neighbor communication surfaces
- higher-dimensional halo exchange
- the interaction between granularity policy and 3D decomposition

## CLI shape

The active kernel uses:
- `-x <halo_x>`
- `-y <halo_y>`
- `-z <halo_z>`
- `-t <threads>`
- `-p <part_size>`
- `-i <iterations>`

Example verified command:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_3d mpi_pt2pt bulk pthreads -x 4 -y 4 -z 4 -t 2 -p 4 -i 2
```

## Communication / granularity / threading shape

- communication shape: 6-face nearest-neighbor halo exchange
- granularity shape: structured stencil release over six directions
- threading shape: local SPMD-style threaded loop execution

## Current status

**Active but lightly verified**

This kernel is on the active build/loader path and has initial successful short
runtime coverage on `mpi_pt2pt`, but it is not yet part of the scripted
verification lanes.

## Verification evidence

See:
- `VERIFICATION.md` for the exact executed command and the initial cleanup bug
  that was found and fixed during bring-up
- `ROADMAP.md` for how this kernel fits the broader kernel-class expansion plan
- `docs/testing/index.md` for the verification entry point

## Known caveats

- current runtime evidence is still limited to an initial short `mpi_pt2pt`
  smoke shape
- the first bring-up run exposed a cleanup ownership bug, which was fixed before
  the current documented successful run

## See also

- [Kernels index](index.md)
- [Support Matrix](../support-matrix.md)
- [`heat_diffusion_2d`](heat_diffusion_2d.md)
- [`jacobi_residual_2d`](jacobi_residual_2d.md)
