# ADR-0001: Cache-Line Alignment (`alignas(64)`) and Data-Oriented Hot Loops

- **Status:** Accepted
- **Date:** 2026-12-31

## Context

`Correlation` computes spatial and dynamical statistics over large particle ensembles using TBB and OpenMP. Per-thread accumulators (`DynamicProperties`, `HyperuniformityDiagnostics`, `Cell`) written concurrently without cache-line alignment suffer false sharing, while virtual dispatch inside per-atom/per-pair loops blocks inlining and SIMD auto-vectorization.

## Decision

- Declare per-thread accumulator types (`DynamicProperties`, `HyperuniformityDiagnostics`, `Cell`) `alignas(64)` so concurrent writes occupy distinct cache lines.
- Pass contiguous `std::span<const T>` views into hot compute kernels and constrain generic algorithms with C++20/23 `concepts` instead of virtual calls.
- Confine pure abstract interfaces (`BaseCalculator`, `BaseReader`, `IModifier`, `MLIPInterface`) and dependency injection to subsystem boundaries outside tight loops.

## Consequences

- **Positive:** Eliminates false sharing during parallel reductions, enables auto-vectorization, and catches contract mismatches at compile time.
- **Tradeoffs / Invariants:** Increases per-accumulator memory footprint to 64-byte multiples; AoS buffers must be projected to contiguous spans before hot loops.
