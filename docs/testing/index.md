# Testing and Verification

MiniMOD now has both a practical scripted verification baseline and a broader
executed verification record.

## Current verification entry points
- [`verify-short.sh`](verify-short.md)
- [`verify-extended.sh`](verify-extended.md)

## What each entry point means

- [`verify-short.sh`](verify-short.md) is the current fast regression baseline for
  the active public core
- [`verify-extended.sh`](verify-extended.md) reruns the short subset and then adds
  broader active-backend checks for `collective_bench`, `granularity_bench`, and
  `channel_bench`
- [Verification Coverage Map](coverage-map.md) explains how the short lane,
  extended lane, `VERIFICATION.md`, and the support matrix fit together

## Documentation split

- `VERIFICATION.md` records commands actually run and their outcomes
- `README.md` summarizes the current active support story
- this section is the navigable map for verification lanes, ad hoc smoke shapes,
  and evidence links by module/kernel

See also:
- [Documentation home](../index.md)
- [Build and Running](../build-and-running.md)
- [Support Matrix](../support-matrix.md)
- [Verification Coverage Map](coverage-map.md)
- [Kernels](../kernels/index.md)
- [Communication Backends](../communication/index.md)
- [Granularity Modules](../granularity/index.md)
- [Threading Backends](../threading/index.md)

## Current source of truth

Use `VERIFICATION.md` as the authoritative executed-evidence log.
