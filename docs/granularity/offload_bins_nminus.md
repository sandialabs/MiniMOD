# `offload_bins_nminus`

`offload_bins_nminus` is an active granularity module that combines helper-
thread/offload progression with the `bins_nminus` release policy.

## What it models

- helper-thread/offloaded send progression
- binned structured release with one trailing bin held back from the early send set
- range-send behavior through the communication layer where supported

## Why it matters

This module is one of the richest active policy combinations in MiniMOD’s current
granularity surface.

It is especially useful because it combines:
- helper-thread/offload behavior
- binning behavior
- the `nminus` release pattern
- range-send-sensitive communication behavior

That makes it valuable for studying the interaction between granularity policy
and backend realization, especially on backends with native `send_range` support.

## Implementation notes

From the current implementation:
- a helper thread consumes readiness events from a ring queue
- bins are tracked until all but one are complete
- once the “all but one” state is reached, the helper thread issues one or two
  `comm_channel_send_range(...)` calls around the held-back final bin
- the last remaining bin is then sent separately
- the number of bins is controlled by `MINIMOD_BINS_ENV` when set, otherwise it
  falls back to the built-in default

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival effort, including targeted range-send seam checks.

## Verification evidence

See:
- `VERIFICATION.md` for the executed commands using `offload_bins_nminus`
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- the implementation currently requires `num_entries % num_bins == 0` unless the
  direction has only one entry
- it remains part of the structured stencil granularity family even though it is
  one of the most sophisticated members of that family

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`bins_nminus`](bins_nminus.md)
- [`offload`](offload.md)
- [`offload_bins`](offload_bins.md)
