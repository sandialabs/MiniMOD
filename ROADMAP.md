# MiniMOD Roadmap

This document captures a proposed roadmap for the current MiniMOD revival
based on the repository state, the current verification record, and the stated
research goals for the project.

It is intentionally separate from:
- `README.md`, which is the user-facing project overview
- `VERIFICATION.md`, which records commands actually run and their outcomes
- `CONTINUITY.md`, which is the session-to-session handoff document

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
```

Conditional short-baseline extension when OpenMP is available:

```sh
mpirun -n 1 ./build/minimod heat_diffusion_2d mpi_pt2pt bins openmp -x 8 -y 8 -t 2 -p 2
```

Roadmap move:
- keep `verify-short.sh` fast enough to remain the default regression barrier
- keep `verify-extended.sh` for broader validation lanes such as
  `collective_bench`
- revise the script contents only when runtime evidence shows a command is either
  too heavy for the short lane or too weak to justify its place there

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

### 9. Promote `gran_bench` into a better-supported evaluation tool

`gran_bench` already exists on the active path but is only lightly verified.

Roadmap move:
- bring it into the extended validation set
- identify a practical invocation that completes reliably
- clarify what aspect of granularity behavior it is intended to measure

Why this matters:
- it may become one of the clearest built-in tools for studying granularity
  policy overhead directly

### 10. Revisit dormant and conditional paths based on research value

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

### 11. Explore a GPU-oriented experimental branch later

Roadmap move:
- define a narrow first GPU experiment rather than rewriting the framework
- decide early whether the target is GPU compute, GPU-resident buffers,
  overlap studies, or some smaller stepping stone
- start with one kernel path rather than broad framework-wide support

Why this matters:
- it preserves the now-working CPU baseline
- it leaves room for future hardware-oriented research without destabilizing the
  revived core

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
- strengthen `gran_bench` and related evaluation tooling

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
- the canonical public granularity name is now `bins_nminus`

### Inferred near-term leverage points
- a scripted regression subset will likely pay back quickly as cleanup continues
- a trace-driven CMB workflow is likely the shortest path toward the stated
  research goals
- `gran_bench` may become a strong native tool for abstraction-overhead studies

### Open questions for later stages
- what is the minimum useful timing-trace format for application/proxy → CMB replay?
- which dormant or conditional paths are worth reviving for actual research use?
- what is the narrowest meaningful first GPU experiment?
- are any remaining active public names still meaningfully less clear than their
  implementation semantics?
