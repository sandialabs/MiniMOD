# `offload`

`offload` is an active granularity module in MiniMOD that moves send progression
onto a helper-thread path rather than issuing each send directly in the caller’s
execution path.

## What it models

- send progression via an offload/helper-thread mechanism
- asynchronous handoff of readiness events through an internal ring queue
- structured stencil-style communication with helper-thread driven sends

## Why it matters

This module is important because it is one of the clearest active examples of
MiniMOD exploring the overhead and behavior of an extra abstraction layer rather
than only changing binning or release thresholds.

It therefore speaks directly to the project’s interest in studying framework-
induced overhead.

## Implementation notes

From the current implementation:
- a ring queue is created during module initialization
- a helper pthread is launched to process queued readiness events
- `stencil_ready(...)` packages readiness information and pushes it into the ring
- the helper thread performs the eventual `comm_channel_send(...)` calls
- completion waits until the helper thread has processed all expected parts

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival effort.

## Verification evidence

See:
- `VERIFICATION.md` for the executed commands using `offload`
- `README.md` for the current support snapshot
- `ROADMAP.md` for the broader abstraction-overhead direction

## Known caveats

- the module currently spins waiting for helper-thread completion in
  `stencil_end(...)`
- it is still tied to the current structured stencil wrapper rather than a more
  general unstructured event model

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`offload_bins`](offload_bins.md)
- [`offload_bins_nminus`](offload_bins_nminus.md)
