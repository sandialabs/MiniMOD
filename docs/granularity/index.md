# Granularity Modules

MiniMOD granularity modules control how communication/computation progression is
released relative to application structure.

## Current active modules
- [`bulk`](bulk.md)
- [`fine`](fine.md)
- [`bins`](bins.md)
- [`bins_nminus`](bins_nminus.md)
- [`offload`](offload.md)
- [`offload_bins`](offload_bins.md)
- [`offload_bins_nminus`](offload_bins_nminus.md)

## Quick reference

- [Granularity Policy Reference](policy-reference.md)

## Current shape of the abstraction

The active public wrapper is currently centered on structured stencil-style
progression via the `gran_stencil_*` family.

The dispatch table also contains latent unstructured hook slots, but those are
not yet exposed as public wrapper functions and therefore are not yet part of
the supported public surface.

See also:
- [Documentation home](../index.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- [Testing and Verification](../testing/index.md)
- [Research Directions](../research-directions/index.md)

## Current source of truth

See:
- [Granularity Policy Reference](policy-reference.md) for the active family overview
- `VERIFICATION.md` for runtime evidence
- `ROADMAP.md` for candidate new policy classes and abstraction gaps
