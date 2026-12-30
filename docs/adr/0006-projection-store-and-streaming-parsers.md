# ADR-0006: Compact Float32 `ProjectionStore` and Streaming Memory-Mapped Text Parsers

- **Status:** Accepted (v5.2.0)
- **Date:** 2026-12-29

## Context

VASP `PROCAR` and `OUTCAR` files from large supercells or dense k-meshes routinely exceed 1–4 GiB. Loading `PROCAR` into nested `double` vectors or retaining unused ions/orbitals exhausts workstation RAM and stalls the Calculation Hub UI.

## Decision

1. **Zero-copy `LineScanner` over `MappedFile`:** All v5.2 text parsers (`VaspOutcarParser`, `VaspOutcarReader`, `VaspOszicarParser`, `VaspDoscarParser`, `VaspProcarParser`, `CastepGeomReader`, `CastepGeomParser`, `CastepMagresParser`, `CubeVolumetricReader`) stream line-by-line via `std::string_view` over `core::MappedFile` using locale-independent `utils::parseDouble` / `std::from_chars`.
2. **Dense `float32` SoA `ProjectionStore`:** Orbital projections are stored in a single contiguous `std::vector<float>` laid out as `[spin][kpoint][band][ion][orbital]`, halving memory footprint vs `double` and enabling zero-copy NumPy views (`ProjectionStore.data_view`). Sum-rule checks (`stateSum`) and `FatBandAnalyzer` reductions accumulate in `double`.
3. **Parse-time `ProjectionFilter`:** An additive `ParseOptions` overload on `IResultParser::parseInto` lets callers filter ions, orbitals, and optional `m`-shell summation (`sum_m`) *during* the single streaming pass so dropped weights are never allocated.
4. **Non-blocking Hub UI:** `HubController` dispatches calculation parsing, EOS fitting, and work-function calculation onto worker threads and marshals results back via `slint::invoke_from_event_loop` with an `alive_` guard.

## Consequences

- Existing `IResultParser` subclasses remain source-compatible (default `ParseOptions` overload forwards to 2-arg `parseInto`).
- `ProjectionStore` provides zero-copy Python/NumPy interop (`np.shares_memory(a, b) == True`).
- Single-precision storage keeps per-state projection errors below `1e-5` while double-precision accumulation preserves sum rules.
