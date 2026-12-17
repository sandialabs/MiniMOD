# `bins_nminus`

`bins_nminus` is the canonical public granularity-module name for the path that
was previously exposed as `bins_tmp`.

## What it models

`bins_nminus` is a structured binned-release policy for stencil-style
communication where the implementation attempts to send all bins except one
trailing bin early, then emits the final remaining bin separately.

It is therefore not just “bins with a new name”; it captures a specific release
pattern in the communication schedule.

## Why it matters

This module is one of the clearest active examples of MiniMOD’s granularity
abstraction affecting communication progression in a way that is more structured
than `fine` and more aggressive than simple bulk release.

It is also important because:
- it is the canonical replacement for the temporary/unclear public name
  `bins_tmp`
- it participates in range-send-style behavior that is useful for exercising the
  comm/gran interaction seam

## Implementation notes

From the current implementation:
- the number of bins is controlled by `MINIMOD_BINS_ENV` when set, otherwise it
  falls back to the built-in default
- if a direction has only one entry, it falls back to a single-entry send path
- once all but one bins are ready, it uses `comm_channel_send_range(...)` to send
  the earlier/later contiguous regions around the missing final bin
- the remaining final bin is then sent separately

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival work, including post-rename verification under the canonical
`bins_nminus` public name.

## Verification evidence

See:
- `VERIFICATION.md` for the historical `bins_tmp` evidence and the post-rename
  `bins_nminus` verification run
- `README.md` for the current status snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the implementation currently requires `num_entries % num_bins == 0` unless the
  number of entries is exactly 1
- the public behavior is still tied to structured stencil-style communication;
  it is not a general irregular-graph granularity module

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
