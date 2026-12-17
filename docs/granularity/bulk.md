# `bulk`

`bulk` is the baseline bulk-progression granularity module in MiniMOD.

## What it models

`bulk` represents the coarsest structured progression style in the active
surface: communication is effectively held until the end of the local stencil
phase rather than being released incrementally as entries become ready.

## Why it matters

This module is the clearest baseline for comparing finer-grained policies
against an intentionally coarse communication schedule.

It is especially useful when:
- verifying communication surfaces with minimal granularity-policy complication
- comparing the overhead of finer release policies against a simple baseline
- driving short verification-shaped commands where the granularity policy itself
  is not the target of the test

## Implementation notes

From the current implementation:
- `stencil_ready(...)` is effectively a no-op
- communication requests are started at phase begin
- a single send is issued for each direction during `stencil_end(...)`
- the module does not request per-thread granularity support

## Current status

**Actively verified**

This module is on the active path and is used frequently in the practical
verification commands for communication-surface kernels.

## Verification evidence

See:
- `VERIFICATION.md` for executed commands using `bulk`
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- `bulk` is intentionally simple and therefore does not represent overlap- or
  early-release-oriented policies
- it is best understood as the baseline comparison point for finer or more
  structured progression modes

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`bins_nminus`](bins_nminus.md)
- [`fine`](fine.md)
