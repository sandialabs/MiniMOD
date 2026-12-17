# `verify-short.sh`

`verify-short.sh` is the current fast regression baseline for the revived active
MiniMOD interface.

## What it is for

This script is meant to answer a narrow but important question:

> does the core active public surface still work in a practical, quick-to-run
> verification shape?

It is intentionally smaller than the full executed verification history recorded
in `VERIFICATION.md`.

## Current coverage

The script currently runs:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

When OpenMP support is present in the build, it also runs:

```sh
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

## Why these checks are here

This short lane is deliberately shaped around the current supported core:
- `heat_diffusion_2d` keeps the canonical application kernel under regression coverage
- `cmb` with `fine` keeps the timing-oriented messaging path under coverage
- `cmb` with `bins_nminus` keeps the renamed range-send-sensitive granularity path under coverage
- `collective_bench` keeps the declared collective wrapper surface exercised in a compact form
- the conditional OpenMP check keeps the active alternate threading backend from drifting when available

## Current status

**Executed successfully in the current revival effort**

The script was run successfully in the current environment and is now the best
current fast verification entry point for routine regression checking.

## Operational notes

- the script expects `build/minimod` to exist unless `MINIMOD_BIN` is overridden
- `RUN_OPENMP_CHECK=auto` runs the OpenMP check only when the build exposes `HAVE_OMP`
- the script is intended to stay fast enough to be practical during normal cleanup and development work

## What it does not claim

This script does **not** by itself establish:
- full backend coverage across all active MPI communication backends
- coverage of every active granularity module
- coverage of newly added kernels such as `jacobi_residual_2d` and `heat_diffusion_3d`
- performance or numerical regression baselines

Those broader claims belong to `verify-extended.sh` and the fuller executed
record in `VERIFICATION.md`.

## See also

- [Testing and Verification index](index.md)
- [`verify-extended.sh`](verify-extended.md)
- [Support Matrix](../support-matrix.md)
- `VERIFICATION.md`
