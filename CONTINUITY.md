# MiniMOD Continuity Notes

This is a living working document for the current MiniMOD revival effort.

For the growing topic-oriented documentation tree, see [docs/index.md](docs/index.md).

It is intended to preserve continuity across sessions by recording:
- verified repository findings,
- approved changes already made,
- build and test status,
- open cleanup items,
- next planned steps.

## Project intent for this revival

Based on the current discussion, the primary goal is to revive MiniMOD for
research-driven evaluation of new systems and technologies.

Current intent and constraints:
- primary user: project owner / researcher
- upstream is the primary line of development
- target environment: modern HPC clusters
- major changes are acceptable if they improve the framework
- important future directions include:
  - thread-variation measurement for applications,
  - built-in overhead evaluation of framework abstraction layers,
  - possible long-term GPU-oriented variants

## Stage status

- Stage 1: Repository discovery and technical evaluation — completed
- Stage 2: Prioritized improvement plan — completed
- Stage 3: Code cleanup — in progress
- Stage 4: Documentation — started
- Stage 5: Testing — started
- Stage 6: Proposed feature roadmap — started

## Verified repository findings

### Top-level structure

Verified top-level repository contents at the start of the review:
- `CMakeLists.txt`
- `README.md`
- `LICENSE`
- `src/`

### Framework structure

MiniMOD is structured as a modular runtime-selected framework with dispatch
layers for:
- kernels
- communication backends
- granularity policies
- threading backends

Relevant files:
- `src/driver.cpp`
- `src/kernel.cpp`
- `src/comm.cpp`
- `src/gran.cpp`
- `src/threads.cpp`

### README and docs state

`README.md` was initially very thin and primarily citation-oriented. It has now
been expanded and then slimmed toward a project-homepage role.

A topic-oriented wiki-style documentation tree now also exists under `docs/`,
with hub/leaf coverage for:
- support/status tracking
- build and running guidance
- kernels
- communication backends
- granularity modules
- threading backends
- testing/verification lanes
- research directions

`README.md` still needs later maintenance, but the detailed reference burden is
now shifting into the linked docs tree rather than staying concentrated at the
top level.

### Build-system observations from inspection

Verified earlier in the review:
- the original build logic used a custom `BUILD` variable instead of standard
  `CMAKE_BUILD_TYPE`
- compiler/linker flags were hard-coded globally
- MPI partitioned-communication probing occurred before MPI discovery
- the partitioned backend path in CMake used the wrong source extension
- OpenMP assumptions were effectively unconditional in the original build file

### Module-state observations from inspection

Potentially dormant or partially integrated areas identified during review:
- `src/kernel/kernel_config.cpp` defines `kernel_config_load`, but was not in the
  active kernel build/registration path at time of inspection
- `comm_mpi_pcl` has abstraction hooks but was not clearly wired into the active
  build path at time of inspection
- later dormant-path triage verified that `comm_mpi_pcl` also currently depends on
  a missing `mpipcl.h` header, so it is not presently buildable in this tree as-is

These observations should be revisited during later cleanup/documentation work.

## Stage 3 changes applied so far

The following cleanup work has already been applied to the working tree.

### Build-system cleanup

Updated `CMakeLists.txt` to:
- use `CMAKE_BUILD_TYPE` while preserving backward compatibility with legacy
  `BUILD`
- discover MPI before testing for MPI-4 partitioned communication support
- fix the partitioned backend source path to `comm_mpi_part.cpp`
- make OpenMP conditional on discovery
- stop forcing native tuning by default
- move toward target-based MPI/threads/OpenMP linkage and definitions
- add explicit options for MPI partitioned comm, OpenMP, and native tuning

### Driver cleanup

Updated `src/driver.cpp` to:
- fix the argument-count check before using `argv[4]`
- correct the executable name in help output
- slightly clean up usage wording
- make invalid command-line usage exit nonzero
- add explicit granularity and thread-module unload steps to shutdown
- change early-error handling so failures unwind through a shared cleanup path
- preserve preexisting error-code returns while still cleaning up partially initialized modules
- distinguish between loaded-only comm state and initialized comm state via `comm_unload()` vs `comm_clean()`

### Thread-loader and backend cleanup

Updated:
- `src/threads.cpp`
- `src/threading/threads_openmp.h`
- `src/threading/threads_openmp.cpp`
- `src/threading/threads_pthreads.cpp`

Changes made:
- removed unsafe `printf(name)` usage
- improved thread-module not-found messaging
- removed unnecessary/unconditional OpenMP header usage where possible
- changed thread-request cleanup so backend cleanup can destroy request-owned state
- added explicit thread-module unload support

### CMB cleanup

Updated `src/kernel/kernel_cmb.cpp` to:
- remove the Boost random dependency
- replace Boost RNG usage with standard-library `<random>`
- improve file-read safety for comptime input

### Lifecycle and loader cleanup

Updated:
- `src/kernel.cpp`
- `src/comm.cpp`
- `src/comm.h`
- `src/gran.cpp`
- `src/gran.h`
- `src/threads.h`
- `src/threads.cpp`
- `src/kernel/kernel_heat_diffusion_2d.cpp`
- `src/kernel/kernel_cmb.cpp`
- `src/kernel/kernel_partitioned_send_bench.cpp`

Changes made:
- added `gran_clean()` as a public granularity-module cleanup wrapper
- added `comm_unload()` for loaded-but-not-initialized communication modules
- changed thread cleanup to operate on `threads_request*` objects
- added a separate thread-module unload step
- implemented real cleanup for OpenMP and pthread thread requests
- cleaned up loader failure paths so kernel/comm/gran modules free/reset state on load failure
- added wrapper null-safety guards in `kernel.cpp`, `comm.cpp`, `gran.cpp`, and `threads.cpp`
- zero-initialized loader dispatch tables with `calloc(...)` so omitted hooks do not retain garbage function pointers
- added a generic `comm_channel_send_range(...)` fallback that iterates through `channel_send(...)` when a backend does not provide a native range-send hook
- added thread-request cleanup in the threaded kernels touched so far
- added resource teardown in the active heat-diffusion path for granularity requests, send buffers, and thread-bin allocations
- added local buffer cleanup in `kernel_collective_bench.cpp` and `kernel_channel_bench.cpp`
- changed several granularity-module `clean()` implementations from unconditional `-1` returns to success returns so successful runs no longer fail during driver cleanup
- hardened dormant `kernel_config.cpp` by fixing the binning-map target pointer, correcting obvious indexing/logic mistakes, adding thread-request cleanup and error propagation in the run path, and expanding cleanup to release granularity requests and heap-owned arrays
- fixed CMB option parsing so value-taking options are required arguments and flag options are no-argument flags, matching the documented CLI shape
- improved internal naming clarity in `kernel_partitioned_send_bench.cpp`
- collapsed the active public heat-diffusion kernel surface to the canonical `heat_diffusion_2d` name
- removed old `sample`, `sample_thread`, `sample_threads`, and compatibility alias names from the active loader/build path
- renamed the active threaded heat-diffusion source/header pair to `kernel_heat_diffusion_2d.cpp` and `kernel_heat_diffusion_2d.h`
- removed the legacy heat-diffusion development-step files from the source tree
- renamed the active public granularity loader name from `bins_tmp` to `bins_nminus`

### New application-kernel expansion

Updated:
- `CMakeLists.txt`
- `src/kernel.cpp`
- `src/kernel.h`
- `src/kernel/kernel_jacobi_residual_2d.cpp`
- `src/kernel/kernel_jacobi_residual_2d.h`
- `src/kernel/kernel_heat_diffusion_3d.cpp`
- `src/kernel/kernel_heat_diffusion_3d.h`

Changes made:
- added `jacobi_residual_2d` to the active build/registration path
- added `heat_diffusion_3d` to the active build/registration path
- implemented `jacobi_residual_2d` as a close sibling of `heat_diffusion_2d`, reusing the 2D decomposition / halo / threading pattern while adding a per-iteration residual `comm_allreduce(...)`
- implemented `heat_diffusion_3d` as a new flattened-storage 3D stencil kernel with 6-face halo exchange and granularity-request integration
- fixed an initial `heat_diffusion_3d` cleanup bug after smoke testing by removing extra frees of granularity-owned receive buffers

## Verified build status

Real builds were performed during Stage 3.

Commands run:
- `cmake -S /projects/MiniMOD -B /projects/MiniMOD/build`
- `cmake --build /projects/MiniMOD/build -j`
- additional `cmake --build /projects/MiniMOD/build -j` verification rebuilds after later cleanup passes
- standalone syntax checks for dormant paths, including:
  - `mpicxx -fsyntax-only -std=c++11 -fopenmp -DHAVE_MPI -DHAVE_OMP -I/projects/MiniMOD/src /projects/MiniMOD/src/kernel/kernel_config.cpp`
  - `mpicxx -fsyntax-only -std=c++11 -DHAVE_MPI -I/projects/MiniMOD/src /projects/MiniMOD/src/communication/comm_mpi_pcl.cpp`

Outcome:
- configure succeeded
- build succeeded
- later rebuilds after wrapper null-safety, driver error-path cleanup, dispatch-table initialization, send-range fallback cleanup, dormant-path triage, canonical heat-diffusion renaming, legacy file removal, and `bins_nminus` loader renaming also succeeded
- `kernel_config.cpp` now passes a standalone syntax check under MPI/OpenMP defines
- `comm_mpi_pcl.cpp` currently fails standalone syntax checking because `mpipcl.h` is missing
- built executable: `build/minimod`

Important intermediate finding:
- the first build attempt failed due to a Boost header dependency in
  `src/kernel/kernel_cmb.cpp`
- after replacing Boost usage with standard-library random facilities and
  tightening the comptime-file read path, the build succeeded

## Current working-tree state

At the time this continuity note was last updated, the repository contains local,
uncommitted changes associated with the active cleanup effort, and there is also
an untracked build directory:
- modified source/build/doc files from the active revival work
- untracked `build/`

This file should be updated if that state changes significantly.

## Stage 3 remaining cleanup candidates

Stage 3 is not fully complete yet. Remaining likely cleanup items include:

### Remaining likely cleanup areas

The earlier lifecycle and loader hygiene items have now been addressed in the
working tree. Remaining likely Stage 3 cleanup areas are narrower:

- review of kernels not yet touched for comparable request-lifecycle issues
- decide how to handle dormant paths in user-facing docs/build expectations:
  `kernel_config` now has some hygiene fixes but still is not in the active build/registration path, while `comm_mpi_pcl` remains blocked on the missing `mpipcl.h` dependency
- possible targeted hardening in currently unbuilt communication paths if the missing PCL dependency is restored
- consider whether the offload-family public names are already as clear as they need to be for the supported surface

## Stage 4 documentation priorities

Documentation work is now well underway.

Current documentation split:
- `README.md` now acts more as a project homepage and status snapshot
- `VERIFICATION.md` records commands actually run, build/syntax-check outcomes,
  dormant-path findings, and other executed verification notes
- `ROADMAP.md` captures forward-looking priorities rather than session-state
  details
- `docs/` now provides the topic-oriented wiki tree

Current wiki coverage now includes:
- `docs/index.md`
- `docs/support-matrix.md`
- `docs/build-and-running.md`
- `docs/kernels/*.md` for the active kernel surface
- `docs/communication/*.md` for active, conditional, and dormant backend pages
- `docs/granularity/*.md` for the active policy family
- `docs/threading/*.md` for the active threading backends
- `docs/testing/*.md` for verification lanes and coverage mapping
- `docs/research-directions/*.md` for the current research themes

The main remaining documentation priorities are now narrower:
- fuller kernel-by-kernel argument reference coverage
- more operational explanation of CMB timing-input and replay semantics
- optional-backend build/runtime guidance for environments that actually provide
  `mpi_part`, OpenSHMEM, or Cray SHMEM
- continuing to feed future smoke-test results into `VERIFICATION.md` and only
  promoting confirmed status summaries into `README.md` / `docs/`

## Stage 5 testing priorities

Testing work has started.

Smoke tests actually run so far include successful runs of:
- historical pre-rename heat-diffusion paths:
  - `sample` with:
    - `mpi_pt2pt` / `bulk` / `pthreads`
    - `mpi_pers` / `bulk` / `pthreads`
    - `mpi_rma` / `bulk` / `pthreads`
  - `sample_thread` with `mpi_pt2pt` / `fine` / `openmp`
  - `sample_threads` with:
    - `mpi_pt2pt` / `bins` / `pthreads`
    - `mpi_pers` / `bins` / `pthreads`
    - `mpi_rma` / `bins` / `pthreads`
- canonical active heat-diffusion path:
  - `heat_diffusion_2d` with `mpi_pt2pt` / `bins` / `pthreads`
  - `heat_diffusion_2d` with `mpi_pt2pt` / `bins` / `openmp`
- newly added application kernels:
  - `jacobi_residual_2d` with `mpi_pt2pt` / `bins` / `pthreads`
    using `-x 8 -y 8 -t 2 -p 2 -i 2`
  - `heat_diffusion_3d` with `mpi_pt2pt` / `bulk` / `pthreads`
    using `-x 4 -y 4 -z 4 -t 2 -p 4 -i 2`
- `collective_bench` with:
  - a one-rank `mpi_pt2pt` / `bulk` / `pthreads` configuration
  - a two-rank `mpi_pers` / `bulk` / `pthreads` configuration
  - a two-rank `mpi_rma` / `bulk` / `pthreads` configuration
- `partitioned_send_bench` with a minimal two-rank `bulk` / `pthreads` configuration over
  active communication backends:
  - `mpi_pt2pt`
  - `mpi_pers`
  - `mpi_rma`
- `granularity_bench` with a targeted two-rank `bulk` / `pthreads`
  configuration over active communication backends:
  - `mpi_pt2pt`
  - `mpi_pers`
  - `mpi_rma`
  using `--iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify`
- `cmb` with minimal two-rank configurations over communication backends:
  - `mpi_pt2pt` / `fine` / `pthreads`
  - `mpi_pers` / `fine` / `pthreads`
  - `mpi_rma` / `fine` / `pthreads`
- `cmb` with minimal two-rank configurations over all currently active
  granularity-module loader names on `mpi_pt2pt` / `pthreads`:
  - `bulk`
  - `fine`
  - `bins`
  - historical `bins_tmp`
  - canonical `bins_nminus`
  - `offload`
  - `offload_bins`
  - `offload_bins_nminus`
- targeted `cmb` / `mpi_rma` / `pthreads` range-send seam checks with:
  - historical `bins_tmp`
  - `offload_bins_nminus`

Important testing findings:
- the original default `channel_bench` command did not complete within the
  smoke-test timeout, which led to adding explicit short-run CLI controls and a
  smaller verification-shaped command
- smoke testing exposed bogus granularity cleanup failure returns, which were then fixed
- smoke testing exposed incorrect CMB option parsing for spaced arguments, which was then fixed
- a direct `mpi_part` CMB smoke-test attempt failed with `Module not found`, so that backend is not available in the current built executable/environment
- `mpi_rma` completed for `cmb`, `partitioned_send_bench`, collective, and historical heat-diffusion runs but emitted Open MPI OSC/UCX warnings in this environment
- the active loader-path granularity module names now each have at least one successful minimal CMB smoke test
- the active MPI communication backends now each have at least one successful `collective_bench` smoke test, at least one successful minimal CMB smoke test, and at least one successful minimal `partitioned_send_bench` smoke test
- `mpi_pers` and `mpi_rma` now also have successful two-rank historical heat-diffusion smoke tests from before the canonical rename
- the comm/gran range-send seam has now been exercised in both important active forms:
  - fallback range-send behavior via the historical `bins_tmp` / current `bins_nminus` implementation and `offload_bins_nminus` on `mpi_pt2pt`
  - native range-send behavior via the historical `bins_tmp` / current `bins_nminus` implementation and `offload_bins_nminus` on `mpi_rma`
- the canonical `heat_diffusion_2d` kernel has now been directly verified on both `pthreads` and `openmp`
- the renamed public granularity loader `bins_nminus` has now been directly verified with a successful post-rename CMB run
- `granularity_bench` now has a real CLI parsing hook and a successful short
  verified runtime shape across all three active MPI backends; the `mpi_rma`
  run completed with the same OSC/UCX warnings already seen on other successful
  `mpi_rma` commands in this environment
- `channel_bench` now also has a real CLI parsing hook and a successful short
  verified runtime shape across all three active MPI backends; the original
  default sweep remained too heavy for smoke-test use, and the `mpi_rma` run
  completed with the same OSC/UCX warnings already seen on other successful
  `mpi_rma` commands in this environment
- `jacobi_residual_2d` completed successfully on its first short smoke test and
  now gives the active kernel set a structured 2D stencil path with a per-
  iteration global residual reduction
- `heat_diffusion_3d` initially reached timing output but aborted during cleanup
  with a double free; smoke-test-driven cleanup fixes removed extra frees of
  granularity-owned receive buffers, and the same short command then completed
  successfully

A scripted practical verification baseline now exists in:
- `scripts/verify-short.sh`
- `scripts/verify-extended.sh`

The executed short scripted baseline is now:
- `heat_diffusion_2d` with `mpi_pt2pt` / `bins` / `pthreads`
- `cmb` with `mpi_pt2pt` / `fine` / `pthreads`
- `cmb` with `mpi_pt2pt` / `bins_nminus` / `pthreads`
- targeted `collective_bench` with `mpi_pt2pt` / `bulk` / `pthreads`
  (`--iters 2 --min-exp 0 --max-exp 3 --verify`) covering barrier,
  broadcast, `allreduce`, `reduce`, and `allgather`
- conditional `heat_diffusion_2d` with `mpi_pt2pt` / `bins` / `openmp` when the
  build exposes OpenMP support

The extended script now reruns the short baseline and then adds broader active-
backend checks using the same short verified command shapes for:
- `collective_bench` on `mpi_pers`
- `collective_bench` on `mpi_rma`
- `granularity_bench` on `mpi_pers`
- `granularity_bench` on `mpi_rma`
- `channel_bench` on `mpi_pers`
- `channel_bench` on `mpi_rma`

That extended lane was executed successfully in this environment. The `mpi_rma`
forms again emitted the same OSC/UCX warnings already seen on other successful
`mpi_rma` runs.

After the short collective controls were added, the same targeted verified
collective shape was also run successfully over `mpi_pers` and `mpi_rma`, so the
full declared collective wrapper surface now has direct runtime evidence across
all three active MPI backends even though only the `mpi_pt2pt` form is currently
in the scripted short baseline.

Likely next testing priorities are:
- keep the new targeted `collective_bench` short-run coverage for `reduce` and `allgather` in the regression baseline
- decide whether `partitioned_send_bench` should gain a more explicit lightweight verification mode instead of its current benchmark-shaped extra 56-thread pass
- decide whether the extended verification lane should eventually absorb any
  additional backend-spanning checks beyond `collective_bench`,
  `granularity_bench`, and `channel_bench`
- continue recording only actually executed commands and outcomes in `VERIFICATION.md`

## Stage 6 roadmap priorities

A dedicated roadmap document now exists at `ROADMAP.md`.

Feature directions discussed so far:
- a thread-variation instrumentation tool or proxy workflow that generates input
  traces consumable by CMB
- first-class framework-overhead evaluation
- newly added application-style kernels:
  - `jacobi_residual_2d`
  - `heat_diffusion_3d`
- next candidate kernel classes now called out for roadmap tracking:
  - `csr_spmv`
  - `summa_lite`
  - `particle_exchange`
  - `transpose_fft` / `alltoallv_redistribute`
- possible long-term GPU-capable extensions

## Working guidance for future sessions

When continuing from this file:
1. check repository status before editing
2. preserve existing local changes
3. distinguish verified facts from inferences
4. avoid claiming a build/test/run occurred unless it actually did
5. continue in small, reviewable change sets

## Suggested next action

The most natural next technical step is now:
- extend runtime coverage for `jacobi_residual_2d` and `heat_diffusion_3d`
  beyond their initial `mpi_pt2pt` smoke shapes, starting with the active
  `mpi_pers` / `mpi_rma` backends where practical
- decide whether either new kernel earns a place in the broader extended
  verification lane after that backend coverage exists
- continue tightening the user-facing support/status matrix so the new kernels
  are clearly distinguished from the long-standing scripted regression core
