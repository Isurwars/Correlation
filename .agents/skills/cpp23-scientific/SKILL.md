---
name: cpp23-scientific
description: C++23 standards, RAII, SOLID zero-cost abstractions, cache-aligned OpenMP/TBB. Use when writing or refactoring C++ compute code.
---

# C++23 Scientific Computing & SOLID Architecture

Unified guide for modern C++23 idioms, SOLID design, and multi-threaded parallelism in `Correlation`.

## 1. Modern C++23 Standards & RAII
- **Language:** Strictly C++23 (`std::span`, `std::ranges`, `std::expected`, `constexpr`, `std::jthread`, designated initializers).
- **Ownership:** Zero raw `new`/`delete`. Prefer value semantics, `std::unique_ptr`, and `std::shared_ptr<const T>` for immutable snapshots shared across threads.
- **Immutability & Safety:** Mark non-mutating queries `[[nodiscard]]` and `const noexcept` where applicable. Prefer `const auto` on `static_cast<T>(...)` (`modernize-use-auto`) and `.at()` for `std::array` indexing.
- **Precision Discipline:** Respect `real_t` (`USE_SINGLE_PRECISION=ON` → `float`). Perform sensitive accumulations (OLS regressions, variance sums, entropy integrals) in `double` internally, then cast to `real_t`.
- See [core-guidelines.md](references/core-guidelines.md) for detailed C++23 examples.

## 2. SOLID, DoD & CQS for High-Performance Compute
- **Canonical Rules:** Follow [solid-principles.md](file:///home/isurwars/Projects/Correlation/.agents/rules/solid-principles.md) and [code-style-guide.md](file:///home/isurwars/Projects/Correlation/.agents/rules/code-style-guide.md) (DRY with Rule of Three, Parse-Don't-Validate, complexity ≤ 25, zero `NOLINT`).
- **DoD vs. OOP Boundary:** Keep hot compute & render kernels Data-Oriented (contiguous SoA, `std::span`, C++23 concepts/templates—never virtual calls inside per-atom/per-pair loops). Use pure abstract interfaces + DI at subsystem boundaries (`src/app/`, `src/readers/`, `src/mlip/`, `src/render3d/`).
- **Command–Query Separation (CQS):** Keep `const` queries (`compute*`, getters) free of hidden state mutation; make state transitions (`set*`, `apply*`) explicit.
- **Single Responsibility (SRP):** Keep pure math stateless, separate from UI formatting (`PlotController`) and persistence (`FileWriter`).

## 3. Thread Safety & Cache Locality (TBB / OpenMP)
- **False Sharing Prevention:** Align shared/per-thread accumulator structs with `alignas(64)` (`DynamicProperties`, `HyperuniformityDiagnostics`).
- **Locking:** Always use `std::scoped_lock` / `std::unique_lock`; never hold a mutex across heavy computation or Slint UI event-loop dispatches.
- **TBB Parallelism:** Prefer `tbb::parallel_for` / `tbb::parallel_reduce` with `tbb::enumerable_thread_specific` for thread-local histograms, reducing deterministically after the parallel region.
- **Thresholding:** Gate parallel dispatch on workload size (e.g., `atoms.size() >= 2048`) to avoid task-scheduling overhead on tiny cells.
