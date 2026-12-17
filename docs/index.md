# MiniMOD Documentation

This directory is the wiki-style documentation tree for the MiniMOD revival.

It is meant to make the project easier to explore by topic while preserving the
existing evidence-oriented top-level documents.

## Start here

- [Getting Started](getting-started.md)
- [Support Matrix](support-matrix.md)
- [Build and Running](build-and-running.md)
- [Architecture Overview](architecture-overview.md)
- [Kernels](kernels/index.md)
- [Communication Backends](communication/index.md)
- [Granularity Modules](granularity/index.md)
- [Threading Backends](threading/index.md)
- [Testing and Verification](testing/index.md)
- [Research Directions](research-directions/index.md)

## Common quick paths

- [Kernel CLI Reference](kernels/cli-reference.md)
- [Communication Surface Reference](communication/surface-reference.md)
- [Granularity Policy Reference](granularity/policy-reference.md)
- [Threading Execution Model](threading/execution-model.md)
- [Architecture Overview](architecture-overview.md)
- [Verification Coverage Map](testing/coverage-map.md)
- [verify-short.sh](testing/verify-short.md)
- [verify-extended.sh](testing/verify-extended.md)

## Relationship to the top-level documents

These topic pages are intentionally cross-linked with the existing top-level
files so the project can transition toward a wiki-style layout without losing the
current review/history workflow.

The top-level files remain the current primary references during the transition:

- `README.md` — user-facing overview and current status snapshot
- `VERIFICATION.md` — commands actually run and their outcomes
- `ROADMAP.md` — forward-looking priorities and expansion plans
- `CONTINUITY.md` — session-to-session working handoff

This `docs/` tree reorganizes that information by topic so the framework is more
explorable as the active surface grows.
