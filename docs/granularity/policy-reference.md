# Granularity Policy Reference

This page summarizes the active public granularity family in MiniMOD and the
main policy differences between the currently exposed loader names.

## Current public granularity family

The active public granularity family is currently centered on structured
stencil-style progression via the `gran_stencil_*` wrapper surface.

Active loader names:
- [`bulk`](bulk.md)
- [`fine`](fine.md)
- [`bins`](bins.md)
- [`bins_nminus`](bins_nminus.md)
- [`offload`](offload.md)
- [`offload_bins`](offload_bins.md)
- [`offload_bins_nminus`](offload_bins_nminus.md)

## The simplest way to think about the family

These policies mainly vary along two axes:
1. **when** data is released
2. **who** issues the send

### Axis 1: when data is released

- `bulk` — release at the end of the phase
- `fine` — release each ready entry immediately
- `bins` — release completed bins normally
- `bins_nminus` — release all but one bin first, then hold one trailing bin back

### Axis 2: who issues the send

- direct-send family: `bulk`, `fine`, `bins`, `bins_nminus`
- helper-thread/offload family: `offload`, `offload_bins`, `offload_bins_nminus`

That makes the offload-family modules especially relevant to framework-overhead
questions, because they add an extra progression layer rather than only changing
release timing.

## Policy-by-policy quick view

### `bulk`

- latest release point in the family
- simplest baseline policy
- useful as the “do communication at the end” comparison point

### `fine`

- earliest release point in the family
- issues sends as soon as entries become ready
- useful as the opposite comparison point from `bulk`

### `bins`

- midpoint policy between `fine` and `bulk`
- sends a bin when all entries in that bin are ready
- bin count is controlled by `MINIMOD_BINS_ENV`

### `bins_nminus`

- structured binned-release policy with one trailing bin held back
- especially relevant to `send_range` behavior
- canonical public replacement for the old `bins_tmp` name

### `offload`

- helper-thread progression without binning
- readiness events are pushed through an internal ring queue
- useful for studying the cost/behavior of helper-thread send progression

### `offload_bins`

- combines helper-thread progression with normal binned release
- useful for comparing “same release idea, different execution mechanism”

### `offload_bins_nminus`

- combines helper-thread progression with the `bins_nminus` release pattern
- one of the richest current policy combinations in the active family
- especially interesting on backends where `send_range` is native

## What is verified today

The current verification record establishes that every active granularity loader
name has at least one successful runtime path in the revival effort.

The verification story is strongest through:
- `cmb` over the active granularity family
- targeted range-send seam checks involving the `*_nminus` paths
- broader backend-spanning checks through `granularity_bench`

## Current abstraction boundary

The public granularity wrapper is still strongly structured and stencil-oriented.

Although the dispatch table contains latent unstructured hook slots, they are not
currently exposed as supported public wrapper functions. That means the active
family is still best understood as a structured-neighbor policy family rather
than a general irregular-communication scheduling layer.

## Why this page is useful

Use this page when you need a compact answer to:
- how the active granularity policies differ conceptually
- which names are direct-send versus helper-thread/offload variants
- which policies are most relevant to range-send-sensitive behavior
- where today’s granularity family stops and the roadmap’s broader policy work begins

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Framework Overhead Evaluation](../research-directions/framework-overhead.md)
- [Surface Expansion and Gaps](../research-directions/surface-expansion-and-gaps.md)
