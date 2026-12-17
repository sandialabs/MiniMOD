# Kernel CLI Reference

This page is a compact invocation-oriented reference for the current active
MiniMOD kernels.

For the overall runtime composition model, see
[Build and Running](../build-and-running.md).

## Common invocation shape

All MiniMOD runs start with four module selections:

```sh
./build/minimod <kernel_module> <comm_module> <gran_module> <thread_module> [kernel_args...]
```

Everything after the first four module names is kernel-specific.

## Structured stencil / PDE-style kernels

### `heat_diffusion_2d`

Typical arguments:
- `-x <halo_x>`
- `-y <halo_y>`
- `-t <threads>`
- `-p <parts>`
- `-i <iterations>`

Typical verified shapes:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

See also: [kernel page](heat_diffusion_2d.md)

### `jacobi_residual_2d`

Typical arguments:
- `-x <halo_x>`
- `-y <halo_y>`
- `-t <threads>`
- `-p <parts>`
- `-i <iterations>`

Typical verified shape:

```sh
mpirun -n 2 ./build/minimod jacobi_residual_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2 -i 2
```

See also: [kernel page](jacobi_residual_2d.md)

### `heat_diffusion_3d`

Typical arguments:
- `-x <halo_x>`
- `-y <halo_y>`
- `-z <halo_z>`
- `-t <threads>`
- `-p <parts>`
- `-i <iterations>`

Typical verified shape:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_3d mpi_pt2pt bulk pthreads -x 4 -y 4 -z 4 -t 2 -p 4 -i 2
```

See also: [kernel page](heat_diffusion_3d.md)

## Timing / benchmark kernels

### `cmb`

Typical arguments:
- `-p <peers>`
- `-i <iterations>`
- `-m <messages>`
- `-s <message_size>` or `-b <buffer_size>`
- `-c <cache_size>`
- `-n <ppn>`
- `-t <threads>`
- `-ct <compute_time_ns>`
- `-cn <noise_fraction>`
- `-f <timing_file>`
- `-l`
- `-o`
- `-v`

Important current semantics:
- exactly one of `-s` or `-b` should be set
- `nmsgs` must equal `threads`
- file input uses one comma-separated line of per-thread times per iteration

Typical verified shapes:

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

See also: [kernel page](cmb.md)

### `collective_bench`

Typical arguments:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--verify`

Typical verified shapes:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod collective_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

See also: [kernel page](collective_bench.md)

### `channel_bench`

Typical arguments:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--verify`
- `--no-verify`

Typical verified shape:

```sh
mpirun -n 2 ./build/minimod channel_bench mpi_pt2pt bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
```

See also: [kernel page](channel_bench.md)

### `granularity_bench`

Typical arguments:
- `--iters <n>`
- `--min-exp <n>`
- `--max-exp <n>`
- `--min-chunks <n>`
- `--max-chunks <n>`
- `--verify`

Typical verified shape:

```sh
mpirun -n 2 ./build/minimod granularity_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
```

See also: [kernel page](granularity_bench.md)

### `partitioned_send_bench`

Typical arguments:
- `--i <iterations>`
- `--minT <threads>`
- `--maxT <threads>`
- `--numT <threads>`
- `--minB <bytes>`
- `--maxB <bytes>`
- `--ct <time>`
- `--n <noise>`

Additional parsed options are present in the implementation, but the short
verified shape currently relies on the compact subset above.

Typical verified shape:

```sh
mpirun -n 2 ./build/minimod partitioned_send_bench mpi_pt2pt bulk pthreads --i 1 --numT 1 --minB 64 --maxB 64 --ct 0 --n 0
```

See also: [kernel page](partitioned_send_bench.md)

## How to use this page

Use this page when you need a quick reminder of:
- which option style a kernel uses
- which arguments are commonly needed to get a short run working
- which verified example shape is closest to the experiment you want to start from

Then move to the individual kernel page for a more descriptive explanation of
what that kernel models and why it matters.

## See also

- [Kernels index](index.md)
- [Build and Running](../build-and-running.md)
- [Testing and Verification](../testing/index.md)
- [Support Matrix](../support-matrix.md)
