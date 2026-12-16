# MiniMOD Verification Notes

This file records commands that were actually run and findings that were
verified during the current revival effort. It is intentionally separate from
`README.md`, which is the user-facing project overview.

## Scope

This document is for:
- commands actually executed
- build and syntax-check outcomes
- confirmed dormant-path findings
- explicit notes on what has **not** yet been runtime-tested

This document is not a substitute for a future automated test matrix.

## Build verification performed

The following commands were run successfully:

```sh
cmake -S /projects/MiniMOD -B /projects/MiniMOD/build
cmake --build /projects/MiniMOD/build -j
```

Additional rebuilds were also run successfully after later cleanup passes:

```sh
cmake --build /projects/MiniMOD/build -j
```

Verified build outcome:
- configure succeeded
- build succeeded
- executable produced: `build/minimod`

## Important verified build history

An early Stage 3 build failed because `src/kernel/kernel_cmb.cpp` depended on
Boost random headers that were not available in the environment.

That path was cleaned up by replacing the Boost dependency with the C++
standard library random facilities. After that change, the project built
successfully.

## Standalone syntax checks run for dormant paths

### `kernel_config.cpp`

The following syntax check was run:

```sh
mpicxx -fsyntax-only -std=c++11 -fopenmp -DHAVE_MPI -DHAVE_OMP -I/projects/MiniMOD/src /projects/MiniMOD/src/kernel/kernel_config.cpp
```

Outcome:
- now passes syntax checking after the dormant-path cleanup pass

### `comm_mpi_pcl.cpp`

The following syntax check was run:

```sh
mpicxx -fsyntax-only -std=c++11 -DHAVE_MPI -I/projects/MiniMOD/src /projects/MiniMOD/src/communication/comm_mpi_pcl.cpp
```

Outcome:
- fails because `src/communication/comm_mpi_pcl.h` includes a missing
  `mpipcl.h` header

Interpretation:
- `comm_mpi_pcl` is not just inactive in the current build path; it is also not
  presently buildable in this tree as-is

## Confirmed current module-path status

### Active build/registration path

Confirmed from current source and build configuration:
- kernels: `heat_diffusion_2d`, `cmb`, `collective_bench`, `channel_bench`,
  `gran_bench`, `partsend`
- communication backends: `mpi_pt2pt`, `mpi_pers`, `mpi_rma`
- conditional communication backends: `mpi_part`, `openshmem`, `crayshmem`
- granularity modules: `bulk`, `fine`, `bins`, `bins_nminus`, `offload`,
  `offload_bins`, `offload_bins_nminus`
- threading backends: `pthreads`, `openmp` (conditional on OpenMP)

### Dormant, source-only, or partial paths

Confirmed during review:
- `kernel_config.cpp` defines `kernel_config_load(...)` but is not currently on
  the active kernel registration/build path
- `comm_mpi_pcl` is not on the active build path and currently depends on a
  missing header
- the older `sample` and `sample_thread` heat-diffusion development-step files
  have been removed from the source tree after the canonical rename to
  `heat_diffusion_2d`

## Smoke tests actually run

The following smoke-test commands were executed in the current environment.

### Successful smoke tests

#### Historical pre-rename heat-diffusion runs

These commands were run successfully before the public kernel surface was
collapsed to the canonical `heat_diffusion_2d` name.

They remain useful as verification history, but they are **not** the current
active public kernel names.

##### Historical serial development-step heat diffusion

```sh
mpirun -n 1 ./build/minimod sample mpi_pt2pt bulk pthreads
mpirun -n 2 ./build/minimod sample mpi_pers bulk pthreads
mpirun -n 2 ./build/minimod sample mpi_rma bulk pthreads
```

Outcome:
- all completed successfully
- the `mpi_rma` run emitted the same Open MPI OSC/UCX warnings seen in the
  earlier CMB run, but still completed successfully

##### Historical OpenMP development-step heat diffusion

```sh
mpirun -n 1 ./build/minimod sample_thread mpi_pt2pt fine openmp 8 8
```

Outcome:
- completed successfully
- printed the OpenMP-threaded sample timing summary

##### Historical threaded heat diffusion that was later renamed canonically

```sh
mpirun -n 1 ./build/minimod sample_threads mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod sample_threads mpi_pers bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod sample_threads mpi_rma bins pthreads -x 8 -y 8 -t 2 -p 2
```

Outcome:
- all completed successfully
- these runs exercised the threaded heat-diffusion path that now lives behind
  the canonical `heat_diffusion_2d` name
- the `mpi_rma` run again emitted Open MPI OSC/UCX warnings on stderr, but
  still completed successfully

#### Canonical `heat_diffusion_2d` verification after the rename

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

Outcome:
- both completed successfully
- confirmed that the active public heat-diffusion kernel name is now
  `heat_diffusion_2d`
- confirmed that the canonical kernel works with both `pthreads` and `openmp`
  threading backends, so a separate `_openmp` kernel name is not needed

#### Minimal CMB smoke test over `mpi_pt2pt`

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- completed successfully after fixing CMB option parsing
- produced the `#STARTRESULTS` / `#ENDRESULTS` result block

#### Minimal CMB smoke test over `mpi_pers`

```sh
mpirun -n 2 ./build/minimod cmb mpi_pers fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- completed successfully
- produced the `#STARTRESULTS` / `#ENDRESULTS` result block

#### Minimal CMB smoke test over `mpi_rma`

```sh
mpirun -n 2 ./build/minimod cmb mpi_rma fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- completed successfully
- produced the `#STARTRESULTS` / `#ENDRESULTS` result block
- emitted Open MPI OSC/UCX warnings on stderr in this environment, but the run
  still completed successfully

#### Historical pre-rename `bins_tmp` smoke tests

These commands were run successfully before the active public granularity loader
name was cleaned up from `bins_tmp` to `bins_nminus`.

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_tmp pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_rma bins_tmp pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- both completed successfully
- these runs exercised the same implementation that now loads under the
  canonical `bins_nminus` name

#### Canonical `bins_nminus` verification after the rename

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- completed successfully
- confirmed that `bins_nminus` is now the active public loader name for this
  granularity implementation

#### Additional minimal CMB smoke tests over other granularity modules

All of the following used the same minimal two-rank CMB shape over `mpi_pt2pt`:

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bulk pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt offload pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt offload_bins pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt offload_bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- all completed successfully
- all produced the `#STARTRESULTS` / `#ENDRESULTS` result block
- together with the earlier `fine`, historical `bins_tmp`, and canonical
  `bins_nminus` runs, this gives at least one successful minimal CMB smoke test
  for every granularity-module name currently on the active loader path

Interpretation:
- the historical `bins_tmp` runs and the canonical `bins_nminus` run exercise
  the same implementation path
- the `bins_nminus` and `offload_bins_nminus` cases on `mpi_pt2pt` exercise the
  generic `comm_channel_send_range(...)` fallback path, because `mpi_pt2pt` does
  not provide a native range-send hook

#### Targeted range-send seam smoke tests over `mpi_rma`

These runs were chosen specifically to exercise granularity modules that issue
range sends on a backend that implements a native `channel_send_range` hook:

```sh
mpirun -n 2 ./build/minimod cmb mpi_rma bins_tmp pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_rma offload_bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- both completed successfully
- both produced the `#STARTRESULTS` / `#ENDRESULTS` result block
- both emitted the same Open MPI OSC/UCX warnings already seen on other
  `mpi_rma` runs, but still completed successfully

Interpretation:
- these runs provide direct runtime coverage of the comm/gran interaction point
  where the historical `bins_tmp` / current `bins_nminus` implementation and
  `offload_bins_nminus` invoke range-send behavior on the active `mpi_rma`
  backend
- together with the earlier `mpi_pt2pt` runs, the current matrix now covers both
  the generic wrapper fallback path and a native backend `channel_send_range`
  path

#### Collective benchmark smoke test over `mpi_pt2pt`

```sh
mpirun -n 1 ./build/minimod collective_bench mpi_pt2pt bulk pthreads
```

Outcome:
- completed successfully
- exercised barrier, broadcast, and allreduce paths in the one-rank case

#### Additional collective benchmark smoke tests over non-default MPI backends

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pers bulk pthreads
mpirun -n 2 ./build/minimod collective_bench mpi_rma bulk pthreads
```

Outcome:
- both completed successfully
- both exercised barrier, broadcast, and allreduce paths over two ranks
- together with the earlier `mpi_pt2pt` run, the active MPI communication
  backends now each have at least one successful `collective_bench` smoke test

#### Targeted short collective coverage over non-default MPI backends

These commands reused the new short verified `collective_bench` argument profile
added for regression coverage:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod collective_bench mpi_rma bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

Outcome:
- both completed successfully
- both exercised barrier, broadcast, `allreduce`, `reduce`, and `allgather`
  over two ranks
- together with the earlier short `mpi_pt2pt` run, the full declared collective
  wrapper surface now has direct runtime coverage on all three currently active
  MPI communication backends: `mpi_pt2pt`, `mpi_pers`, and `mpi_rma`

## Scripted verification targets

Two verification scripts now exist in `scripts/`:

```sh
./scripts/verify-short.sh
./scripts/verify-extended.sh
```

### Short verification target

The short verification script was executed successfully in the current
environment:

```sh
./scripts/verify-short.sh
```

Executed coverage in that script:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

Interpretation:
- this is now the best current fast regression baseline for the revived active
  public interface
- the short baseline now includes a targeted collective check that exercises
  barrier, broadcast, `allreduce`, `reduce`, and `allgather` on the active
  `mpi_pt2pt` path
- the OpenMP check is conditional in the script and runs only when the current
  build exposes the OpenMP path, unless explicitly overridden

Why this short target is useful:
- `heat_diffusion_2d` with `pthreads` covers the canonical active heat-diffusion
  kernel on the default threaded path
- `heat_diffusion_2d` with `openmp` keeps the conditional OpenMP threading path
  under regression coverage when available
- `cmb` with `fine` covers the timing-driven messaging path most relevant to the
  current research direction
- `cmb` with `bins_nminus` keeps the renamed range-send-style granularity path
  under direct regression coverage
- the targeted `collective_bench` run keeps the full declared collective wrapper
  surface under runtime regression coverage without dragging the short lane into
  the heavy benchmark sweep

### Extended verification target

The extended verification script was also exercised:

```sh
./scripts/verify-extended.sh
```

Outcome in this environment:
- it reran the short verification subset successfully first
- it then entered the heavier `collective_bench mpi_pers bulk pthreads` check
- that heavier phase did not complete within the 600-second command timeout in
  this environment and was stopped after confirming that it is not suitable as a
  default short regression check

Interpretation:
- `verify-extended.sh` should be treated as a broader validation path, not as a
  fast smoke-test target
- `collective_bench` remains useful coverage, but not part of the practical
  short default lane

What the short target does **not** replace:
- broader backend coverage across `mpi_rma`
- collective coverage from `collective_bench`
- per-granularity coverage across all active loader-path granularity names
- targeted seam checks such as native-vs-fallback range-send behavior
- heavier benchmark-style validation such as `channel_bench`
- historical evidence recorded under the older `sample*` and `bins_tmp` names

Interpretation:
- the short target is intended as a practical regression core for the current
  active public interface, not as a complete statement of project support or
  performance behavior
- the broader verification record in this file remains the source of truth for
  what has actually been exercised beyond that short scripted baseline

### Failed or non-ideal smoke-test attempts

#### Channel benchmark

```sh
mpirun -n 2 ./build/minimod channel_bench mpi_pt2pt bulk pthreads
```

Outcome:
- did not complete within the smoke-test timeout window
- progressed deep into the fine-grained size sweep before timeout

Interpretation:
- `channel_bench` currently has a heavier built-in workload than is convenient
  for a quick smoke test
- it remains a benchmark kernel, but it is not yet a good candidate for a short
  default verification command

#### `mpi_part` backend attempt

```sh
mpirun -n 2 ./build/minimod cmb mpi_part fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Outcome:
- failed in `comm_load` with `Module not found`

Interpretation:
- although `mpi_part` exists in the source tree and is conditionally supported by
  CMake, it was not available in the current built executable/environment

#### Initial CMB argument-handling failure

The first CMB smoke-test attempt used spaced arguments:

```sh
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
```

Before the parser fix, that attempt crashed with a segmentation fault during
argument handling.

Follow-up finding and fix:
- `src/kernel/kernel_cmb.cpp` had configured all `getopt_long_only(...)`
  options as optional arguments
- this did not match the printed usage or expected CLI shape
- the parser was updated so value-taking options use `required_argument` and
  flags use `no_argument`
- after rebuilding, the same spaced-argument command succeeded

### Additional test-driven fix found during smoke testing

Early smoke-test runs of otherwise successful kernels still exited with a driver
cleanup error because several granularity-module `clean()` functions returned
`-1` unconditionally.

Fix applied:
- `gran_bulk_clean()`
- `gran_fine_clean()`
- `gran_bins_clean()`
- `gran_bins_nminus_clean()`
- `gran_offload_clean()`
- `gran_offload_bins_clean()`
- `gran_offload_bins_nminus_clean()`

These cleanup functions now return `0`, and the successful smoke-test commands
above now exit cleanly.

## What has not yet been verified

The following have **not** yet been established by actual runtime testing in
this revival effort:
- broader smoke tests for additional active kernels beyond the currently
  exercised `heat_diffusion_2d`, `collective_bench`, and `cmb` set across the
  non-default communication backends
- runtime coverage for `mpi_part`, OpenSHMEM, and Cray SHMEM paths in an
  environment where they are available
- numerical/performance regression baselines
- CMB replay workflows driven by newly generated instrumentation traces
- user-facing status labels backed by a deliberately chosen long-term test matrix

## Suggested next verification step

A sensible next step is to expand the smoke-test matrix cautiously around:
- additional active kernels such as `gran_bench` and `partsend`, especially over
  `mpi_pers` and `mpi_rma`
- broader collective coverage over additional active communication backends now
  that the short `mpi_pt2pt` collective path covers the full declared wrapper
  surface
- backend-specific environment notes for warnings such as the Open MPI OSC/UCX
  messages seen with `mpi_rma`
