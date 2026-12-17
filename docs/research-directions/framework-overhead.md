# Framework Overhead Evaluation

Another central MiniMOD research direction is to measure the cost introduced by
the framework’s own abstraction layers, not only the cost of the underlying
communication substrate or kernel work.

## Why this direction matters

The revived project is explicitly interested in the overhead of:
- runtime-selected modules
- abstraction layers
- function-pointer indirection
- helper-thread/offload behavior
- granularity-policy realization choices

That makes framework overhead part of the research question itself, not just an
implementation detail.

## Current foundation in the tree

MiniMOD is already well structured for this kind of study because the runtime
surface is split across four selectable layers:
- kernels
- communication backends
- granularity modules
- threading backends

This modular structure makes controlled comparisons possible in principle, even
when the actual overhead-reporting workflow is still immature.

The current tree also already includes good building blocks for such work:
- `granularity_bench` for policy-oriented comparison
- `channel_bench` for direct channel-surface behavior
- `collective_bench` for wrapper-level collective behavior
- multiple active granularity policies including `bulk`, `fine`, `bins`, and the
  `offload*` family

## What the current docs imply

The current docs and roadmap point toward a more deliberate overhead-evaluation
workflow where MiniMOD can compare similar experimental shapes across different
module choices.

Examples include:
- comparing `bulk` vs `fine` vs `bins` under the same kernel/backend shape
- comparing `mpi_pt2pt`, `mpi_pers`, and `mpi_rma` under the same benchmark shape
- comparing helper-thread/offload granularity policies against direct-send policies
- separating total runtime from synchronization/communication time where kernels already report it

## What is still missing

The roadmap still identifies several missing capabilities before this becomes a
first-class evaluation mode:
- more explicit reporting of framework overhead versus total runtime
- clearer methodology for comparable cross-module experiments
- stronger documentation connecting benchmark outputs to overhead questions
- potentially more instrumentation or telemetry support for adaptive-policy work

## Relationship to verification

The current verification work does not yet establish overhead science by itself,
but it has built the necessary baseline for it.

What the current revival *does* establish:
- the active public module combinations run again
- `granularity_bench` has backend-spanning short verification shapes
- `channel_bench` has backend-spanning short verification shapes
- the active granularity surface has at least one successful runtime path per
  loader name in the current record

That is important because overhead studies only become meaningful once the active
module surface is stable enough to compare deliberately.

## Practical next moves

The clearest next steps are:
1. document comparison-friendly benchmark shapes for overhead studies
2. define which outputs are meant to represent framework-induced cost
3. keep `granularity_bench` and `channel_bench` usable in short, repeatable forms
4. decide whether a dedicated overhead-reporting mode belongs in existing kernels
   or in a new evaluation-oriented path

## See also

- [Research Directions index](index.md)
- [Thread Variation and Replay](thread-variation-and-replay.md)
- [Surface Expansion and Gaps](surface-expansion-and-gaps.md)
- [Granularity Modules](../granularity/index.md)
- [Communication Backends](../communication/index.md)
- `ROADMAP.md`
