# MiniMOD Support Matrix

This page is the durable support/status map for MiniMOD.

The intent is to separate:
- what exists in the source tree,
- what is on the active build/loader path,
- what is conditionally available,
- and what has actually been runtime-verified.

## Status labels

- **Actively verified** — on the active path and exercised successfully in the current revival effort
- **Active but lightly verified** — on the active path, but not yet in the practical scripted subset or broader backend matrix
- **Conditional** — available only when specific build/runtime features are present
- **Dormant** — present in the tree but not active by default, or not currently buildable/usable as-is

## Current support/status snapshot

### Kernels

| Name | Status | Notes |
|---|---|---|
| [`heat_diffusion_2d`](kernels/heat_diffusion_2d.md) | Actively verified | Canonical public heat-diffusion kernel; verified on `pthreads` and `openmp` |
| [`jacobi_residual_2d`](kernels/jacobi_residual_2d.md) | Active but lightly verified | New 2D stencil + residual-reduction kernel; initial `mpi_pt2pt` smoke coverage |
| [`heat_diffusion_3d`](kernels/heat_diffusion_3d.md) | Active but lightly verified | New 3D 6-face stencil kernel; initial `mpi_pt2pt` smoke coverage |
| [`cmb`](kernels/cmb.md) | Actively verified | Core timing/replay-oriented kernel with broad active-path smoke coverage |
| [`collective_bench`](kernels/collective_bench.md) | Actively verified | Targeted short collective coverage now part of the practical verification story |
| [`channel_bench`](kernels/channel_bench.md) | Actively verified | Verification-friendly CLI controls added; active-backend smoke coverage exists |
| [`granularity_bench`](kernels/granularity_bench.md) | Actively verified | Verification-friendly CLI controls added; extended lane includes non-default backends |
| [`partitioned_send_bench`](kernels/partitioned_send_bench.md) | Actively verified | Runnable on active backends, but still more benchmark-shaped than the shortest verification lane |
| `minimd` / `minife` | Conditional | Referenced in code, not part of the current default tree |
| `kernel_config.cpp` | Dormant | Present in tree but not on active build/registration path |

### Communication backends

| Name | Status | Notes |
|---|---|---|
| [`mpi_pt2pt`](communication/mpi_pt2pt.md) | Actively verified | Baseline active communication backend; broad runtime evidence |
| [`mpi_pers`](communication/mpi_pers.md) | Actively verified | Active and exercised in targeted backend-spanning checks |
| [`mpi_rma`](communication/mpi_rma.md) | Actively verified | Active and exercised in targeted backend-spanning checks; environment-local OSC/UCX warnings observed |
| [`mpi_part`](communication/mpi_part.md) | Conditional | Build/runtime availability depends on MPI-4 partitioned communication support |
| [`openshmem`](communication/openshmem.md) / [`crayshmem`](communication/crayshmem.md) | Conditional | Depend on optional build configuration and environment support |
| [`mpi_pcl`](communication/mpi_pcl.md) | Dormant | Not on active build path and currently blocked by missing dependency |

### Granularity modules

| Name | Status | Notes |
|---|---|---|
| [`bulk`](granularity/bulk.md) | Actively verified | Baseline bulk progression mode |
| [`fine`](granularity/fine.md) | Actively verified | Fine-grained active path verified via CMB |
| [`bins`](granularity/bins.md) | Actively verified | Active structured binned mode |
| [`bins_nminus`](granularity/bins_nminus.md) | Actively verified | Canonical public name for the former `bins_tmp` path |
| [`offload`](granularity/offload.md) | Actively verified | Active offload-family mode |
| [`offload_bins`](granularity/offload_bins.md) | Actively verified | Active offload + bins mode |
| [`offload_bins_nminus`](granularity/offload_bins_nminus.md) | Actively verified | Active range-send-oriented offload mode |

### Threading backends

| Name | Status | Notes |
|---|---|---|
| [`pthreads`](threading/pthreads.md) | Actively verified | Baseline active threading backend |
| [`openmp`](threading/openmp.md) | Conditional / verified when enabled | Verified in the current environment through `heat_diffusion_2d` |

## Current source of truth

During the transition to the wiki-style docs, the most current status details are still maintained in:
- `README.md`
- `VERIFICATION.md`
- `ROADMAP.md`

This page is now the concise cross-module summary and should continue linking
outward to the more detailed module pages below `docs/`.

See also:
- [Documentation home](index.md)
- [Build and Running](build-and-running.md)
- [Kernels](kernels/index.md)
- [Communication Backends](communication/index.md)
- [Granularity Modules](granularity/index.md)
- [Threading Backends](threading/index.md)
- [Testing and Verification](testing/index.md)
