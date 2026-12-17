# Verification Coverage Map

MiniMOD’s current verification story is intentionally layered rather than trying
to force every meaningful check into one script.

## Why a coverage map is needed

MiniMOD is a runtime-composed framework:
- kernel
- communication backend
- granularity module
- threading backend

That means the full possible surface is combinatorial. The project therefore uses
three distinct confidence layers:
1. a fast scripted regression baseline
2. a broader scripted active-backend lane
3. a fuller executed-evidence record for ad hoc, seam, and bring-up checks

## Layer 1: fast regression baseline

The first layer is [`verify-short.sh`](verify-short.md).

Its role is to answer:

> does the current active public core still work in a practical, quick-to-run form?

This lane currently covers:
- canonical `heat_diffusion_2d` on the default active path
- `cmb` on the timing-oriented active path
- canonical `bins_nminus` coverage through `cmb`
- targeted collective wrapper coverage through `collective_bench`
- conditional OpenMP coverage when that path exists in the build

This lane is intentionally *not* the whole support claim.

## Layer 2: broader active-backend lane

The second layer is [`verify-extended.sh`](verify-extended.md).

Its role is to answer:

> do important non-default active backend combinations still work in their short,
> verification-friendly shapes?

This lane currently adds:
- `collective_bench` on `mpi_pers` and `mpi_rma`
- `granularity_bench` on `mpi_pers` and `mpi_rma`
- `channel_bench` on `mpi_pers` and `mpi_rma`

This keeps backend variation visible without turning the default regression lane
into a heavyweight benchmark campaign.

## Layer 3: executed evidence beyond the scripts

The third layer is the full executed record in `VERIFICATION.md`.

This is where MiniMOD currently records:
- build commands actually run
- successful ad hoc smoke tests outside the scripts
- targeted seam checks, such as native-vs-fallback `send_range` behavior
- historical verification under earlier public names when that history still
  matters for understanding the current surface
- failed or non-ideal bring-up attempts that produced real fixes
- lightly verified but active kernels that are not yet part of the scripted lanes

Examples that currently live mainly in this layer include:
- initial smoke coverage for `jacobi_residual_2d`
- initial smoke coverage for `heat_diffusion_3d`
- range-send seam checks involving `bins_nminus`-style behavior and `mpi_rma`
- the documented first failure and cleanup fix for `heat_diffusion_3d`

## How this relates to the support matrix

The [Support Matrix](../support-matrix.md) is the condensed status view.

It draws from all three layers:
- short-lane evidence
- extended-lane evidence
- broader executed evidence in `VERIFICATION.md`

That is why a module can be:
- **Actively verified** without necessarily appearing in the short script
- **Active but lightly verified** when it has real runtime evidence but not yet a
  broader or scripted matrix
- **Conditional** when availability depends on build/runtime features
- **Dormant** when it is present in the tree but not currently on the active or
  buildable path

## What this map does not mean

This coverage map does **not** claim:
- exhaustive kernel × comm × granularity × threading coverage
- performance regression baselines
- numerical equivalence baselines across the full module surface
- validation of conditional backends that were not available in the current environment

It is a map of current confidence, not a claim of full test completeness.

## Practical reading order

For most work, the best order is:
1. [Support Matrix](../support-matrix.md) — what is active, light, conditional, or dormant
2. [`verify-short.sh`](verify-short.md) — what the fast regression core checks
3. [`verify-extended.sh`](verify-extended.md) — what the broader active-backend lane adds
4. `VERIFICATION.md` — what was actually run beyond the scripts

## See also

- [Testing and Verification index](index.md)
- [`verify-short.sh`](verify-short.md)
- [`verify-extended.sh`](verify-extended.md)
- [Support Matrix](../support-matrix.md)
- `VERIFICATION.md`
