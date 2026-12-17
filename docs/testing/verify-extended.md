# `verify-extended.sh`

`verify-extended.sh` is the broader active-backend validation lane for MiniMOD.

## What it is for

This script answers a different question from `verify-short.sh`:

> do the currently active non-default backend combinations still work in their
> practical short verification shapes?

It is therefore broader than the short lane, but still intentionally more focused
than a full benchmark campaign.

## Current structure

The script first runs the short verification subset:

```sh
./scripts/verify-short.sh
```

It then adds targeted backend-spanning checks for:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod collective_bench mpi_rma bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod granularity_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
mpirun -n 2 ./build/minimod granularity_bench mpi_rma bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
mpirun -n 2 ./build/minimod channel_bench mpi_pers bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
mpirun -n 2 ./build/minimod channel_bench mpi_rma bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
```

## Why these checks are here

The extended lane is currently centered on the places where backend variation is
especially informative:
- `collective_bench` checks the declared collective wrapper surface on non-default active MPI backends
- `granularity_bench` checks policy-oriented benchmark behavior on those same backends
- `channel_bench` checks the direct channel abstraction on those same backends

Together, these additions make `verify-extended.sh` a better representation of
active backend coverage than a single heavyweight benchmark would be.

## Current status

**Executed successfully in the current revival effort**

The script was run successfully in the current environment. In that environment,
`mpi_rma` runs emitted the same Open MPI OSC/UCX warnings already seen elsewhere,
but the runs still completed successfully.

## Relationship to the short lane

Use `verify-short.sh` when you want:
- the fastest practical regression barrier
- confidence in the current core active public surface

Use `verify-extended.sh` when you want:
- broader validation of active MPI backends
- continued coverage of `channel_bench` and `granularity_bench` outside one-off testing
- better confidence that non-default active backend paths still behave correctly

## What it does not replace

This script still does **not** replace:
- the full executed history in `VERIFICATION.md`
- targeted seam checks such as native-vs-fallback range-send behavior
- ad hoc bring-up verification for newly added kernels
- any future deliberate long-running performance-study workflow

## See also

- [Testing and Verification index](index.md)
- [`verify-short.sh`](verify-short.md)
- [Support Matrix](../support-matrix.md)
- `VERIFICATION.md`
