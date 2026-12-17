# `offload_bins`

`offload_bins` is an active granularity module that combines binned structured
release with helper-thread/offload send progression.

## What it models

- structured binned release like `bins`
- helper-thread driven send issuance like `offload`
- asynchronous handling of readiness events through an internal ring queue

## Why it matters

This module is useful because it combines two distinct policy ideas already
present in MiniMOD:
- release by completed bins
- send execution offloaded to a helper thread

That makes it a better fit than either `bins` or `offload` alone for studying the
combined cost of binning policy and helper-thread-mediated progression.

## Implementation notes

From the current implementation:
- the number of bins is controlled by `MINIMOD_BINS_ENV` when set, otherwise it
  falls back to the built-in default
- a helper thread consumes queued readiness events from a ring queue
- once all entries in a bin are ready, the helper thread sends that bin via
  `comm_channel_send(...)`
- the module currently requires `num_entries % num_bins == 0` unless the
  direction has only one entry

## Current status

**Actively verified**

This module is on the active path and has direct runtime evidence in the current
revival effort.

## Verification evidence

See:
- `VERIFICATION.md` for the executed commands using `offload_bins`
- `README.md` for the current support snapshot
- `docs/testing/index.md` for the testing entry point

## Known caveats

- like the other offload-family modules, completion currently relies on waiting
  for helper-thread progress to catch up
- it remains a structured policy and does not yet broaden the framework into
  unstructured communication neighborhoods

## See also

- [Granularity index](index.md)
- [Support Matrix](../support-matrix.md)
- [`offload`](offload.md)
- [`offload_bins_nminus`](offload_bins_nminus.md)
