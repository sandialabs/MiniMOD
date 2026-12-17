# `bins`

`bins` is an active structured binned-release granularity module in MiniMOD.

## What it models

`bins` divides each direction’s structured communication into a fixed number of
bins and sends a bin when all entries in that bin are ready.

This places it between:
- `fine`, which sends each ready entry immediately
- `bulk`, which delays communication until the end of the phase

## Why it matters

`bins` is one of the clearest active midpoint policies in the granularity space.
It allows MiniMOD to study how coarser-than-fine but earlier-than-bulk release
changes communication behavior.

## Implementation notes

From the current implementation:
- the number of bins is controlled by `MINIMOD_BINS_ENV` when set, otherwise it
  falls back to the built-in default
- the number of entries must divide evenly into the number of bins unless the
  direction has a single entry
- once all entries in a bin are ready, that bin is sent normally with
  `comm_channel_send(...)`
- the module requests thread-aware usage (`thread_req() == 1`)

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival effort.

## Verification evidence

See:
- `VERIFICATION.md` for the executed commands using `bins`
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the implementation is currently limited to evenly divisible bin counts unless a
  direction degenerates to a single entry
- it remains a structured stencil-style policy rather than an irregular or
  unstructured communication policy

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`bulk`](bulk.md)
- [`fine`](fine.md)
- [`bins_nminus`](bins_nminus.md)
