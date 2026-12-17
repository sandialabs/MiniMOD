# MiniMOD Roadmap

This document captures a proposed roadmap for the current MiniMOD revival
based on the repository state, the current verification record, and the stated
research goals for the project.

It is intentionally separate from:
- `README.md`, which is the user-facing project overview
- `VERIFICATION.md`, which records commands actually run and their outcomes
- `CONTINUITY.md`, which is the session-to-session handoff document
- `docs/`, which is becoming the topic-oriented wiki-style documentation tree

For a topic-oriented entry into the project docs, start at [docs/index.md](docs/index.md).

## Planning basis

The roadmap below is grounded in the following current project realities:
- the build is working in the current environment
- the active communication backends currently verified are `mpi_pt2pt`,
  `mpi_pers`, and `mpi_rma`
- the active loader-path granularity modules have runtime smoke coverage
- `cmb` is already a strong basis for the research-driven timing and replay work
- a practical short verification subset has now emerged
- several conditional or dormant paths remain present but are not all currently
  available or buildable in the default tree

## Roadmap structure

The roadmap is organized into three horizons:
1. stabilize and define the supported core
2. make MiniMOD more useful for the intended research workflow
3. expand the experimental surface selectively

## Horizon 1 — Stabilize and define the supported core

### 1. Publish and maintain a support matrix

Define a durable support matrix for:
- kernels
- communication backends
- granularity modules
- threading backends

Recommended status labels:
- supported / actively verified
- experimental / lightly verified
- conditional
- dormant

Why this matters:
- it separates source-tree presence from actual supported behavior
- it gives later cleanup and feature work a stable target
- it improves reproducibility for future research use

### 2. Keep the scripted regression targets healthy

Scripted verification targets now exist:

```sh
./scripts/verify-short.sh
./scripts/verify-extended.sh
```

Current short scripted baseline:

```sh
mpirun -n 2 ./build/minimod heat_diffusion_2d mpi_pt2pt bins pthreads -x 8 -y 8 -t 2 -p 2
mpirun -n 2 ./build/minimod cmb mpi_pt2pt fine pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod cmb mpi_pt2pt bins_nminus pthreads -p 1 -i 1 -m 1 -s 8 -t 1 -ct 0 -n 1
mpirun -n 2 ./build/minimod collective_bench mpi_pt2pt bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
```

Current extended scripted additions:

```sh
mpirun -n 2 ./build/minimod collective_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod collective_bench mpi_rma bulk pthreads --iters 2 --min-exp 0 --max-exp 3 --verify
mpirun -n 2 ./build/minimod granularity_bench mpi_pers bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
mpirun -n 2 ./build/minimod granularity_bench mpi_rma bulk pthreads --iters 2 --min-exp 0 --max-exp 2 --min-chunks 1 --max-chunks 4 --verify
mpirun -n 2 ./build/minimod channel_bench mpi_pers bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
mpirun -n 2 ./build/minimod channel_bench mpi_rma bulk pthreads --iters 1 --min-exp 0 --max-exp 2 --verify
```

Conditional short-baseline extension when OpenMP is available:

```sh
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

Roadmap move:
- keep `verify-short.sh` fast enough to remain the default regression barrier
- keep `verify-extended.sh` as the broader active-backend validation lane,
  currently carrying targeted `collective_bench`, `granularity_bench`, and
  `channel_bench` coverage on `mpi_pers` and `mpi_rma`
- revise the script contents only when runtime evidence shows a command is either
  too heavy for the short lane, too narrow for the extended lane, or too weak to
  justify its place there

Why this matters:
- it creates a practical regression core for ongoing development
- it reduces the chance of silently breaking working active paths
- it keeps fast regression and broader validation from getting conflated

### 3. Keep the collective communication surface under regression coverage

The active communication wrapper surface now has targeted runtime coverage for
`reduce` and `allgather` through a short `collective_bench` verification run.

Roadmap move:
- keep the targeted collective check in the short verification lane so the
  declared collective API surface stays exercised continuously
- keep the heavier `collective_bench` sweep in extended validation for broader
  backend/runtime behavior
- extend collective coverage to additional active backends when practical without
  turning the short lane into a heavyweight benchmark

Why this matters:
- it keeps the declared communication abstraction aligned with real runtime
  evidence
- it preserves the distinction between regression coverage and heavier benchmark
  validation

### 4. Keep the canonical heat-diffusion surface clean

The dormant legacy heat-diffusion development-step files have now been removed,
leaving `heat_diffusion_2d` as the canonical public heat-diffusion kernel.

Roadmap move:
- keep future documentation, examples, and verification subsets aligned with
  `heat_diffusion_2d`
- avoid reintroducing parallel legacy names for the same active kernel path
- treat any future heat-diffusion variants as deliberate new kernels rather than
  implicit revivals of the old `sample*` naming

Why this matters:
- it finishes the naming cleanup at the repository level
- it reduces confusion between source-tree history and supported runtime names

### 5. Keep the active granularity surface understandable

The public granularity loader formerly exposed as `bins_tmp` has now been
renamed to `bins_nminus`, matching the implementation’s actual semantics.

Roadmap move:
- keep future examples, verification subsets, and support documentation aligned
  with `bins_nminus`
- avoid leaving temporary or placeholder-style public granularity names on the
  supported path
- continue using historical `bins_tmp` references only as archival verification
  evidence

Why this matters:
- it makes the CLI-facing granularity surface more self-explanatory
- it reduces drift between implementation names and public loader names

## Horizon 2 — Make MiniMOD more useful for the research workflow

### 6. Build a trace-to-CMB replay workflow

The central research need identified so far is a way to capture or proxy thread
variation behavior and feed it into CMB.

Roadmap move:
- define a stable interchange format for replayable timing input
- make file-driven CMB replay a first-class documented workflow
- add input validation and example replay inputs
- add a simple producer path that emits CMB-consumable timing traces

Why this matters:
- it directly supports the stated research goal of recovering application-driven
  timing studies
- it leverages CMB instead of requiring a separate benchmark path

### 7. Add first-class thread-variation measurement modes

Roadmap move:
- strengthen replay modes for per-thread timing behavior
- support richer timing models beyond fixed values plus simple noise
- support clearer laggard and variability semantics in user-facing docs and
  outputs

Why this matters:
- it turns CMB into a more controllable research instrument for thread
  variation studies
- it addresses the stated need to replace older timing workflows that are no
  longer reproducible

### 8. Add framework-overhead evaluation as a first-class capability

Roadmap move:
- measure wrapper-layer and abstraction overhead explicitly
- compare kernel behavior across granularity, threading, and communication
  choices under comparable shapes
- report framework overhead separately from total runtime when possible

Why this matters:
- the framework’s abstraction layers are themselves part of the research
  question
- it aligns with the explicit goal of measuring the overhead introduced by
  indirection and runtime modularity

## Horizon 3 — Expand the experimental surface selectively

### 9. Expand the kernel mix with application-oriented workloads

Two new application-style kernels now exist on the active build/loader path:
- `jacobi_residual_2d` — a structured 2D stencil with a per-iteration global
  residual reduction
- `heat_diffusion_3d` — a structured 3D stencil with 6-face halo exchange

Roadmap move:
- keep both kernels out of the scripted regression lanes until they have broader
  backend coverage than the initial `mpi_pt2pt` smoke shapes
- document their CLI surfaces and intended research role alongside the canonical
  `heat_diffusion_2d` kernel
- use them as the baseline for deciding which additional application classes are
  worth implementing next

Why this matters:
- it expands MiniMOD beyond communication microbenchmarks and one canonical 2D
  stencil path
- it introduces two application classes that stress different communication
  patterns: local stencil-plus-reduction and 3D surface/volume halo exchange

Notes for follow-on kernel classes:
- `csr_spmv` — **coverage:** sparse iterative solver behavior, irregular memory
  access, and reduction-heavy Krylov-style outer loops; **communication fit:**
  halo/import exchanges plus global dot-product-style reductions depending on the
  formulation; **implementation effort:** medium with synthetic/generated sparse
  structure, higher if file-driven sparse input becomes a requirement
- `summa_lite` — **coverage:** dense linear algebra and collective-heavy panel
  movement; **communication fit:** broadcast / allgather of matrix panels over a
  2D process grid with substantial local compute between collectives;
  **implementation effort:** medium-high because block scheduling and process-grid
  logic matter for usefulness
- `particle_exchange` — **coverage:** dynamic migration, changing ownership, and
  irregular neighbor traffic; **communication fit:** variable-sized point-to-
  point exchange with more churn than the current structured halo kernels;
  **implementation effort:** medium for bounded-neighbor motion, high for more
  general migration and rebalance behavior
- `transpose_fft` / `alltoallv_redistribute` — **coverage:** global
  redistribution and packing/unpacking dominated workloads; **communication fit:**
  all-to-all(v) reshapes rather than nearest-neighbor exchange; **implementation
  effort:** high, but uniquely valuable because the current active kernel set is
  still dominated by local-neighbor patterns

### 10. Expand the granularity-module family deliberately

The current active public granularity surface is still heavily structured-stencil
or message-splitting oriented:
- `bulk`
- `fine`
- `bins`
- `bins_nminus`
- `offload`
- `offload_bins`
- `offload_bins_nminus`

That is already useful, but it leaves several important policy classes either
missing entirely or only partially represented.

Candidate granularity additions:
- **wavefront / directional readiness** — **coverage:** ordered release of halo
  regions where some directions lead others; **difficulty:** medium;
  **changes needed:** likely a new granularity module under the current structured
  `gran_stencil_*` interface, plus kernels that release bins in a more explicitly
  directional pattern
- **tile / block-step granularity** — **coverage:** coarser interior-vs-boundary
  or block-at-a-time progression rather than per-edge bins; **difficulty:** low-
  medium; **changes needed:** likely implementable as a new granularity module
  and/or new kernel release schedule without changing the public wrapper
- **adaptive granularity** — **coverage:** runtime choice of chunk/bin size from
  observed latency or load imbalance; **difficulty:** high; **changes needed:**
  new granularity module state plus likely benchmarking/telemetry hooks so the
  policy has something real to adapt to
- **unstructured neighborhood granularity** — **coverage:** sparse or irregular
  communication where messages are not naturally expressed as 4- or 6-face
  stencil directions; **difficulty:** high; **changes needed:** expose wrapper
  support for the latent unstructured hooks already present in `src/gran.h:24`
  through `src/gran.h:27`, then add kernels and granularity modules that use them
- **device-aware / staged granularity** — **coverage:** future CPU↔GPU overlap or
  host/device staging studies; **difficulty:** high; **changes needed:** likely
  a new abstraction layer or extended granularity metadata rather than only a new
  module name

Current granularity gaps worth calling out explicitly:
- the public wrapper in `src/gran.cpp:93` through `src/gran.cpp:115` only exposes
  the structured `gran_stencil_*` family even though `src/gran.h:24` through
  `src/gran.h:27` already declare unstructured hook slots in the dispatch table
- the active interface is strongly biased toward nearest-neighbor stencil release
  rather than irregular graph communication
- there is no explicit instrumentation or policy-feedback surface yet for
  adaptive granularity studies

Roadmap move:
- keep the current structured granularity family stable while adding one or two
  clearly differentiated policy classes rather than many near-duplicates
- decide whether unstructured granularity should become a first-class public
  interface before building irregular kernels that would depend on it
- use `granularity_bench` and the newer application kernels to decide which
  policies actually expose useful overhead differences

Why this matters:
- it makes the granularity layer answer more than one research question
- it distinguishes “more module names” from genuinely broader policy coverage

### 11. Expand the communication-module family where the current wrapper allows it

The active public communication surface is currently:
- channels: init / start / send / send_range / end / finalize
- collectives: barrier, broadcast, reduce, allreduce, allgather

That supports the current kernels well, but it leaves major HPC communication
classes outside the public wrapper.

Candidate communication additions under the current interface:
- **MPI partitioned communication (`mpi_part`)** — **coverage:** standardized
  partitioned sends/receives; **difficulty:** low-medium if the environment
  supports MPI-4 well; **changes needed:** mostly build/environment enablement
  plus broader runtime verification
- **OpenSHMEM / Cray SHMEM revival** — **coverage:** PGAS-style transport under
  the current wrapper shape; **difficulty:** medium; **changes needed:** restore
  build/runtime availability and then verify wrapper semantics on real systems
- **UCX/libfabric-style experimental transport** — **coverage:** lower-level
  network transport comparisons against MPI-family backends; **difficulty:** high;
  **changes needed:** a new backend plus significant portability/build work

Communication capabilities that would require wrapper expansion:
- **alltoall / alltoallv** — **coverage:** transpose, redistribution, and FFT-like
  reshapes; **difficulty:** medium-high; **changes needed:** extend `src/comm.h`
  with new collective hooks and wrapper functions, then implement them across the
  active backends before promotion
- **scatter / gather / gatherv / scatterv** — **coverage:** panel distribution,
  root-driven assembly, and some dense linear algebra workflows; **difficulty:**
  medium; **changes needed:** same kind of wrapper expansion across all backends
- **neighborhood collectives** — **coverage:** graph/cartesian neighbor exchange
  without manually driving per-edge channels; **difficulty:** high;
  **changes needed:** either new collective hooks or a second communication API
  family in `src/comm.h`
- **one-sided accumulate / atomic / fetch-op semantics** — **coverage:** richer
  RMA studies than the current wrapper can expose; **difficulty:** high;
  **changes needed:** a much wider comm abstraction than today’s channel +
  simple-collective split

Current communication gaps worth calling out explicitly:
- `src/comm.h:40` through `src/comm.h:44` expose only barrier, broadcast,
  reduce, allreduce, and allgather as public collectives
- there is no public all-to-all redistribution surface for the roadmap’s
  `transpose_fft` / `alltoallv_redistribute` kernel class
- there is no neighborhood-collective or irregular exchange abstraction beyond
  point-to-point channel composition

Roadmap move:
- separate “backend revival” work (`mpi_part`, SHMEM family) from “new comm
  capability” work (alltoallv, neighborhood collectives, richer RMA)
- avoid adding new kernel classes that fundamentally require collectives the
  wrapper still cannot express
- treat alltoall(v) support as the key communication-surface expansion if global
  redistribution kernels become a priority

Why this matters:
- it prevents the communication roadmap from being limited to transport branding
- it aligns new kernels with communication capabilities the framework can really expose

### 12. Expand the threading-module family where the execution model supports it

The active threading abstraction is still a fairly simple SPMD-style local model:
`threads_init(...)`, `threads_run(...)`, barrier/critical helpers, and cleanup.
That makes some expansions straightforward and others structurally expensive.

Candidate threading additions under the current interface:
- **std::thread backend** — **coverage:** a simpler C++-standard local-thread
  implementation comparable to pthreads; **difficulty:** low-medium;
  **changes needed:** largely a new backend module plus normal verification
- **serial backend** — **coverage:** single-thread execution without requiring a
  threaded runtime module; **difficulty:** low; **changes needed:** new backend
  plus light driver/kernel verification of `num_threads=1` behavior
- **affinity-aware pthread/OpenMP variants** — **coverage:** controlled pinning /
  placement studies on-node; **difficulty:** medium; **changes needed:** likely
  backend-local option plumbing and possibly driver/kernel argument conventions,
  but not necessarily wrapper changes

Threading capabilities that would require abstraction growth:
- **task runtime backend** — **coverage:** task graphs, work stealing, and more
  asynchronous local scheduling; **difficulty:** high; **changes needed:** the
  current `threads_run(func,args)` interface in `src/threads.h:23` through
  `src/threads.h:29` is too SPMD-oriented, so task support would need a wider
  threading API rather than only a new module
- **persistent worker / executor model** — **coverage:** lower thread-launch
  overhead and more realistic long-running worker pools; **difficulty:** medium-
  high; **changes needed:** possibly API growth if kernels must submit multiple
  phases without fully re-entering `threads_run(...)`
- **device execution backend** — **coverage:** GPU or accelerator resident work;
  **difficulty:** very high; **changes needed:** likely a separate execution
  abstraction, not just another thread backend name

Current threading gaps worth calling out explicitly:
- there is no always-available serial backend for isolating local threading
  overhead from communication/granularity effects
- there is no affinity or placement control surface in the public interface
- the threading abstraction is still oriented around bulk parallel loop entry,
  not tasks or executors

Roadmap move:
- add a serial backend early if low-noise baseline comparisons become important
- keep new threading modules within the current SPMD execution model unless there
  is a clear research need to widen the abstraction
- treat affinity control as a likely high-value addition before task-runtime work

Why this matters:
- it broadens on-node experimentation without overcommitting to a new execution model
- it keeps threading-roadmap cost proportional to the research value of each step

### 13. Promote `granularity_bench` into a better-supported evaluation tool

`granularity_bench` now has a practical CLI-controlled verification shape and
successful short runtime checks across `mpi_pt2pt`, `mpi_pers`, and `mpi_rma`,
and the `mpi_pers` / `mpi_rma` forms are now part of the extended scripted lane.

Roadmap move:
- keep the current backend-spanning short shape in the extended validation lane
  while the short regression lane stays focused on the fastest core coverage
- keep the backend-spanning short shape available as a practical ad hoc
  verification tool outside the scripts as well
- clarify what aspect of granularity behavior it is intended to measure

Why this matters:
- it may become one of the clearest built-in tools for studying granularity
  policy overhead directly

### 14. Keep the documentation explorable as a wiki-style system

The initial wiki-style documentation tree now exists and is already covering the
main active surfaces.

Current wiki shape:
- `docs/index.md` — project map / start here
- `docs/support-matrix.md` — supported vs experimental vs conditional vs dormant
- `docs/build-and-running.md` — operational build/run model
- `docs/kernels/*.md`
- `docs/communication/*.md`
- `docs/granularity/*.md`
- `docs/threading/*.md`
- `docs/testing/*.md`
- `docs/research-directions/*.md`

Roadmap move:
- keep `README.md` functioning as a project homepage and concise status snapshot
  rather than re-accumulating all detailed reference content
- keep `VERIFICATION.md` as the executed-evidence log, but continue linking to it
  from the topic pages so the evidence is navigable
- keep one explicit support/status matrix page that links outward to detailed
  module pages
- continue documenting every public loader name with: what it models, CLI shape,
  current status, verification evidence, and known caveats
- fill the remaining narrow gaps, especially fuller per-kernel argument coverage,
  clearer CMB replay/timing-input guidance, and optional-backend operational notes
- decide later whether the top-level files should remain as entry points or be
  reduced further once the wiki tree is mature

Difficulty and likely change scope:
- **difficulty:** medium
- **changes needed:** primarily documentation maintenance and refinement now;
  no code or API changes required unless the project later wants generated docs
  or a static-site toolchain

Why this matters:
- it makes the revived framework explorable instead of merely described
- it scales much better as new kernels/modules are added
- it reduces duplication pressure on `README.md`
- it makes support status, caveats, and verification evidence easier to keep aligned

### 15. Revisit dormant and conditional paths based on research value

Potential candidates include:
- `mpi_part`
- OpenSHMEM and Cray SHMEM backends
- `kernel_config`
- `mpi_pcl` if its dependency becomes available again

Roadmap move:
- prioritize these only when they answer a real research need
- avoid reviving dormant paths solely for completeness

Why this matters:
- it keeps engineering effort aligned with research value rather than code-tree
  symmetry

### 12. Explore a GPU-oriented experimental branch later

Roadmap move:
- define a narrow first GPU experiment rather than rewriting the framework
- decide early whether the target is GPU compute, GPU-resident buffers,
  overlap studies, or some smaller stepping stone
- start with one kernel path rather than broad framework-wide support

Why this matters:
- it preserves the now-working CPU baseline
- it leaves room for future hardware-oriented research without destabilizing the
  revived core

## Expansion candidate matrix

The narrative sections above explain why each expansion direction matters. The
matrix below is the compact planning view: what gap each candidate fills, how
hard it is, whether it fits the current abstractions, and what parts of the tree
it would likely force us to touch.

### Kernel candidates

| Candidate | Gap filled | Difficulty | Wrapper/API change? | Likely files touched |
|---|---|---:|---|---|
| `csr_spmv` | Sparse iterative / irregular memory-access application class | Medium | No, if started with synthetic/generated sparse structure | `src/kernel/*`, `src/kernel.cpp`, `src/kernel.h`, `CMakeLists.txt`, docs/testing |
| `summa_lite` | Dense collective-heavy kernel class | Medium-high | Possibly, depending on how much panel movement leans on additional collectives | `src/kernel/*`, likely `src/comm.h` / `src/comm.cpp` if collectives widen, docs/testing |
| `particle_exchange` | Dynamic migration / irregular ownership changes | Medium-high | Likely for the most useful version | `src/kernel/*`, possibly `src/gran.h` / `src/gran.cpp` and/or `src/comm.h` / `src/comm.cpp`, docs/testing |
| `transpose_fft` / `alltoallv_redistribute` | Global redistribution / pack-unpack dominated workloads | High | Yes — current comm wrapper lacks all-to-all redistribution | `src/comm.h`, `src/comm.cpp`, comm backend implementations, `src/kernel/*`, docs/testing |

### Granularity candidates

| Candidate | Gap filled | Difficulty | Wrapper/API change? | Likely files touched |
|---|---|---:|---|---|
| wavefront / directional readiness | Ordered, direction-sensitive release rather than symmetric edge release | Medium | No, likely fits current structured stencil wrapper | `src/granularity/*`, maybe `src/kernel/*` to exercise release order, docs |
| tile / block-step | Region-at-a-time progression between bulk and fine extremes | Low-medium | No | `src/granularity/*`, maybe `granularity_bench`, docs |
| adaptive granularity | Runtime policy selection based on measured behavior | High | Maybe, depending on telemetry/control needs | `src/granularity/*`, `granularity_bench`, possibly kernel timing/reporting paths, docs |
| unstructured neighborhood granularity | Irregular graph/sparse-neighbor communication | High | Yes — latent unstructured hooks need public wrapper support | `src/gran.h`, `src/gran.cpp`, `src/granularity/*`, irregular kernels, docs/testing |
| device-aware / staged granularity | Host/device overlap and staging studies | High | Likely yes, or even a new abstraction layer | `src/gran.h`, `src/gran.cpp`, future device-capable kernels/modules, docs |

### Communication candidates

| Candidate | Gap filled | Difficulty | Wrapper/API change? | Likely files touched |
|---|---|---:|---|---|
| `mpi_part` revival | Standards-based partitioned communication backend | Low-medium | No | build/CMake, `src/communication/comm_mpi_part.cpp`, verification/docs |
| OpenSHMEM / Cray SHMEM revival | PGAS-style transport comparisons | Medium | No | build/CMake, `src/communication/*`, verification/docs |
| UCX/libfabric-style experimental backend | Lower-level transport comparison beyond MPI-family backends | High | No for initial channel/collective parity, but substantial portability work | new backend sources, build/CMake, verification/docs |
| `alltoall` / `alltoallv` collectives | Redistribution / transpose / FFT-style communication | Medium-high | Yes | `src/comm.h`, `src/comm.cpp`, all active comm backends, new kernels, tests/docs |
| `scatter` / `gather` / vector variants | Rooted distribution/assembly workflows | Medium | Yes | `src/comm.h`, `src/comm.cpp`, active comm backends, kernels/tests/docs |
| neighborhood collectives | Graph/cartesian neighbor exchange as a first-class comm surface | High | Yes | `src/comm.h`, `src/comm.cpp`, backend implementations, irregular kernels/docs |
| richer RMA atomics/accumulate ops | One-sided synchronization/atomic behavior studies | High | Yes | `src/comm.h`, `src/comm.cpp`, `comm_mpi_rma.cpp`, maybe backend-specific constraints/docs |

### Threading candidates

| Candidate | Gap filled | Difficulty | Wrapper/API change? | Likely files touched |
|---|---|---:|---|---|
| serial backend | No-thread baseline / cleaner overhead isolation | Low | No | `src/threading/*`, `src/threads.cpp`, docs/testing |
| `std::thread` backend | C++-standard local threading option | Low-medium | No | `src/threading/*`, `src/threads.cpp`, docs/testing |
| affinity-aware variants | Placement/pinning studies on-node | Medium | Maybe, depending on option plumbing | `src/threading/*`, maybe driver/kernel CLI plumbing, docs/testing |
| persistent worker / executor model | Lower thread-launch overhead and longer-lived worker pools | Medium-high | Likely | `src/threads.h`, `src/threads.cpp`, backend impls, some kernels, docs |
| task runtime backend | Task graphs / work stealing / async local scheduling | High | Yes | `src/threads.h`, `src/threads.cpp`, backend impls, kernels using task-style execution, docs |
| device execution backend | GPU/accelerator execution surface | Very high | Yes — probably separate from the current threading abstraction | likely new abstraction layers, kernels, build system, docs |

### Gap summary from the current active abstractions

| Current gap | Why it matters | Difficulty to address | Primary files likely affected |
|---|---|---:|---|
| No public all-to-all redistribution surface | Blocks or distorts FFT/transpose/global-redistribution kernel classes | Medium-high | `src/comm.h`, `src/comm.cpp`, comm backends |
| Unstructured granularity hooks are latent, not public | Irregular kernels cannot use them as a first-class supported interface yet | High | `src/gran.h`, `src/gran.cpp`, new granularity modules/kernels |
| Threading API is bulk-SPMD oriented | Makes task-runtime or executor-style backends a real abstraction change, not a module addition | High | `src/threads.h`, `src/threads.cpp`, backend impls, some kernels |
| No serial backend | Weakens clean local-overhead baselining and simple debugging | Low | `src/threading/*`, docs/testing |
| Granularity family is still mostly structured-neighbor variants | Leaves policy coverage narrower than the module count suggests | Low-high depending on policy | `src/granularity/*`, selected kernels, docs/testing |

## Recommended milestone plan

### Milestone A — Research-ready baseline
- finalize and maintain the support matrix
- script the short verification subset
- maintain the new `reduce` / `allgather` runtime coverage in the short collective check
- keep `README.md`, `VERIFICATION.md`, and `CONTINUITY.md` aligned
- keep canonical public names stable once promoted

### Milestone B — CMB replay workflow
- define the timing-trace interchange format
- harden file-driven replay mode in CMB
- add example replay inputs and usage guidance

### Milestone C — Instrumentation path
- add a simple producer for CMB-consumable timing traces
- demonstrate an application/proxy → trace → CMB workflow

### Milestone D — Overhead science
- add first-class overhead measurement and reporting
- strengthen `granularity_bench` and related evaluation tooling

### Milestone E — Extension experiments
- revisit conditional and dormant paths selectively
- prototype a GPU-oriented branch if it becomes research-relevant

## Recommended near-term priorities

If work needs to be prioritized aggressively, the highest-value next items are:
1. scripted short verification subset
2. support matrix / support contract maintenance
3. CMB replay-mode hardening
4. trace producer / instrumentation workflow
5. framework-overhead evaluation

## Verified vs inferred vs open questions

### Verified basis
- the modular runtime-selected framework is working again in the current tree
- the build succeeds in the current environment
- `cmb` is the strongest current foundation for the timing-driven research path
- active communication and granularity paths now have meaningful smoke coverage
- a short verification core has emerged from actual executed runs
- the canonical public heat-diffusion kernel is now `heat_diffusion_2d`
- two additional application-oriented kernels now exist on the active path with
  initial smoke coverage: `jacobi_residual_2d` and `heat_diffusion_3d`
- the canonical public granularity name is now `bins_nminus`

### Inferred near-term leverage points
- a scripted regression subset will likely pay back quickly as cleanup continues
- a trace-driven CMB workflow is likely the shortest path toward the stated
  research goals
- `granularity_bench` may become a strong native tool for abstraction-overhead studies

### Open questions for later stages
- what is the minimum useful timing-trace format for application/proxy → CMB replay?
- which dormant or conditional paths are worth reviving for actual research use?
- what is the narrowest meaningful first GPU experiment?
- are any remaining active public names still meaningfully less clear than their
  implementation semantics?
