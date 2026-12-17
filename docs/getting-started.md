# Getting Started

This page is the shortest practical path into the revived MiniMOD tree.

It is intentionally not a full reference. Instead, it points to the safest
verified entry paths depending on what you are trying to learn or test first.

## 1. Build the project

From the repository root:

```sh
cmake -S . -B build
cmake --build build -j
```

Then use:

```sh
./build/minimod
```

For the fuller build/configuration model, see
[Build and Running](build-and-running.md).

## 2. Understand the runtime model

MiniMOD is a runtime-composed executable. Every run starts by selecting:

```sh
./build/minimod <kernel> <comm> <granularity> <threading> [kernel_args...]
```

That means your first four positional arguments define the experiment stack, and
only the trailing arguments are kernel-specific.

## 3. Start from a known-good canonical application path

If you want the clearest “does the core application path work?” command, start
here:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
```

Why this is a good first run:
- it uses the canonical public heat-diffusion kernel
- it uses the baseline active communication backend
- it uses a well-exercised active granularity policy
- it is part of the short verification baseline

## 4. Start from a known-good timing/replay-oriented path

If your interest is the CMB/timing side of the framework, start here:

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Why this is a good first run:
- it exercises the timing-driven kernel most central to the research direction
- it stays on the baseline active communication path
- it uses a direct fine-grained granularity mode
- it is part of the short verification baseline

## 5. Start from a collective-surface check

If you want to verify the declared collective wrapper surface rather than an
application kernel, start here:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

This is the compact collective check used in the short verification lane.

## 6. Start from a backend-variation check

If you want to see whether the non-default active MPI backends are still healthy,
use the scripted lanes instead of hand-assembling commands first:

```sh
./scripts/verify-short.sh
./scripts/verify-extended.sh
```

Use:
- `verify-short.sh` for the fast core regression baseline
- `verify-extended.sh` for broader active-backend validation

## 7. If you need a quick kernel invocation reminder

Use:
- [Kernel CLI Reference](kernels/cli-reference.md)

If you need to know what the current kernel set covers conceptually, use:
- [Kernel Classes and Coverage](kernels/classes-and-coverage.md)

## 8. If you need to know what is actually supported

Use:
- [Support Matrix](support-matrix.md)
- [Verification Coverage Map](testing/coverage-map.md)
- `VERIFICATION.md`

A good rule of thumb is:
- use the support matrix for the status label
- use the testing docs to understand what that label is based on
- use `VERIFICATION.md` when you need the exact executed commands or outcomes

## 9. If you are exploring the framework itself

These quick-reference pages are the fastest way to understand the current
abstraction surfaces:
- [Communication Surface Reference](communication/surface-reference.md)
- [Granularity Policy Reference](granularity/policy-reference.md)
- [Threading Execution Model](threading/execution-model.md)

## Recommended reading order

For most new work, the best order is:
1. [Getting Started](getting-started.md)
2. [Build and Running](build-and-running.md)
3. [Support Matrix](support-matrix.md)
4. [Kernels](kernels/index.md)
5. [Testing and Verification](testing/index.md)
6. [Research Directions](research-directions/index.md)

## See also

- [Documentation home](index.md)
- [Build and Running](build-and-running.md)
- [Support Matrix](support-matrix.md)
- [Testing and Verification](testing/index.md)
- [Research Directions](research-directions/index.md)
