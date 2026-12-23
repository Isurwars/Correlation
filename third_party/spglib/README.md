# Vendored Spglib (v2.8.0)

- **Upstream:** https://github.com/spglib/spglib
- **Version:** `v2.8.0` (2026-10-14)
- **License:** BSD-3-Clause (see [COPYING](COPYING))
- **Purpose:** Space-group detection, Wyckoff positions, Niggli/primitive/standard cell determination, and irreducible k-point mesh reduction for `correlation::core::SymmetryService`.

Only the C core (`include/spglib.h` and `src/*.c`, `src/*.h`) is vendored here, built locally as a static library (`correlation_spglib`) with isolated warning flags and no network dependency.
