# `fine`

`fine` is the baseline fine-grained structured granularity module in MiniMOD.

## What it models

`fine` represents the opposite end of the active structured granularity spectrum
from `bulk`: communication is released as soon as individual entries are marked
ready.

## Why it matters

This module is useful for studying the cost and behavior of highly incremental
communication/computation progression.

It is especially relevant to MiniMOD because:
- it is a natural contrast against `bulk`
- it is already exercised in the active CMB verification work
- it helps expose overhead differences in fine-grained release patterns

## Implementation notes

From the current implementation:
- each direction gets a channel request sized to the full number of entries
- `stencil_ready(...)` immediately issues `comm_channel_send(...)` for that entry
- `stencil_end(...)` waits for completion of the outstanding requests
- the module does request thread-aware usage (`thread_req() == 1`)

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival effort.

## Verification evidence

See:
- `VERIFICATION.md` for executed commands using `fine`
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the policy remains tied to structured stencil-style communication rather than
  irregular/unstructured neighborhoods
- while it gives a fine-grained progression baseline, it does not by itself solve
  the roadmap’s broader granularity-coverage gaps

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`bulk`](bulk.md)
- [`bins_nminus`](bins_nminus.md)
