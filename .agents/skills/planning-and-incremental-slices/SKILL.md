---
name: planning-and-incremental-slices
description: Break specs into thin, rollback-friendly vertical slices with per-slice build, test, and clang-tidy gates. Use when planning or executing multi-file features or refactors.
---

# Planning & Incremental Vertical Slices

Prevents big-bang, hard-to-debug PRs by decomposing approved specs into small, independently verifiable slices.

## 1. Slice Sizing Rules
- **One concern per slice:** Each slice should touch ≤ 5–8 files or one cohesive subsystem (e.g., utility header → callers → tests).
- **Always green at slice boundaries:** Every slice must compile cleanly (`cmake --build build`), pass relevant `ctest`/`pytest` suites, and pass `clang-tidy --warnings-as-errors='*'` before starting the next slice.
- **Rollback discipline:** If a slice fails compilation, tests, or `clang-tidy` and cannot be fixed cleanly, revert that slice's hunk immediately rather than piling workarounds on top.

## 2. Slice Planning Template
For each slice in an implementation plan, state:
1. **Goal:** One-sentence observable outcome.
2. **Files:** Exact paths (identified via `graphify-out/GRAPH_REPORT.md` first).
3. **Verification Gate:** Exact `cmake --build`, `ctest -R`, `pytest`, `clang-tidy`, or `slint-lsp` command.

## 3. Refactoring Sequence for God TUs (SOLID Decomposition)
When splitting a large TU (e.g., `DistributionFunctions.cpp`, `PipelineSerializer.cpp`, `PipelineController.cpp`):
1. **Characterization tests first:** Ensure existing behavior is covered by `ctest` before moving code.
2. **Extract pure helpers/value types first** (zero UI/IO dependencies, easiest to unit test).
3. **Introduce interface / registry boundary** and migrate callers incrementally.
4. **Delete dead adapters & unused `#include`s** last, then run `graphify update .`.
