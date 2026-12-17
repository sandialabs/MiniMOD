# Thread Variation and Replay

One of the main research directions for the revived MiniMOD project is to study
thread variation using replayable timing inputs rather than relying only on fixed
synthetic timing parameters.

## Why this direction matters

A central current project need is to recover or replace timing-driven workflows
that are no longer directly reproducible from the earlier CMB-based research.

That makes this direction important for:
- replayable timing studies
- application- or proxy-driven timing traces
- controlled experiments on laggards and variability
- more faithful use of MiniMOD as a research instrument rather than only a raw
  microbenchmark suite

## Current foundation in the tree

The current revival work has already established that `cmb` is the strongest
existing kernel foundation for this direction.

From the current source/docs state, `cmb` already supports:
- fixed computation time
- injected noise
- laggard-style behavior
- computation-time input from file

That means MiniMOD already has the beginnings of a replay-oriented workflow even
before a fuller trace pipeline is added.

## What is still missing

The roadmap identifies several missing pieces before this becomes a clean
first-class workflow:
- a stable interchange format for replayable timing input
- clearer file-driven replay documentation
- example replay inputs
- a simple producer path that emits CMB-consumable timing traces
- stronger user-facing explanation of variability semantics

## Why CMB is the right current anchor

Using `cmb` as the anchor for this work is attractive because it avoids creating a
separate special-purpose benchmark path just for replay experiments.

Instead, the research workflow can build on an already active, verified kernel and
extend it into a better-controlled timing study tool.

## Relationship to verification

This direction is only partially reflected in the current scripted verification
lanes.

What is currently verified:
- `cmb` is part of the short verification baseline
- active communication backends have direct runtime `cmb` coverage
- active granularity loader-path names have at least one successful minimal CMB
  smoke test in the current verification record

What is not yet verified as a first-class workflow:
- application/proxy trace generation feeding directly into CMB
- a documented end-to-end replay workflow with stable input format expectations
- numerical or performance regression baselines for replay scenarios

## Practical next moves

The clearest next steps are:
1. document the current file-input semantics in the CMB-facing docs
2. define a small, stable timing-trace interchange format
3. add example replay inputs to the repository
4. add a simple producer or adapter path for external timing data

## See also

- [Research Directions index](index.md)
- [Framework Overhead Evaluation](framework-overhead.md)
- [Surface Expansion and Gaps](surface-expansion-and-gaps.md)
- [Kernels](../kernels/index.md)
- `README.md`
- `ROADMAP.md`
- `VERIFICATION.md`
