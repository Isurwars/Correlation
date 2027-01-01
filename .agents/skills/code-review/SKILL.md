---
name: code-review
description: Pre-commit/pre-merge review checklist. Use when asked to review code or check changes, or before committing critical features.
---

# Code Review

Rigorous technical audit before staging, committing, or merging changes in `Correlation`. Ensures zero regressions in C++23 standards, thread safety, cognitive complexity, and build integrity.

## Phase 1: Context & Diff Inspection

1. **Inspect Working Tree & Diff:**
   ```bash
   git diff --stat
   git diff -U3
   ```
2. **Classify Affected Subsystems:**
   - **Calculators / Math:** (`src/calculators/`, `include/calculators/`)
   - **Core & Domain:** (`include/core/`, `src/core/`)
   - **UI & ViewModels:** (`ui/`, `src/app/`, `include/app/`)
   - **Build & Bindings:** (`CMakeLists.txt`, `cmake/`, `src/bindings/`)

## Phase 2: Quality Gates Audit

| Gate | Check | Command / Verification | Pass Criteria |
| :--- | :--- | :--- | :--- |
| **1. Compilation** | Strict compiler & conversion flags | `cmake --build build -j$(nproc)` | 0 warnings/errors with `-Wall -Wextra -Wpedantic -Werror=float-conversion -Werror=implicit-float-conversion -Werror=shorten-64-to-32` (`/we4244 /we4267 /we4305` on MSVC). |
| **2. Clang-Tidy & Includes** | Static analysis, narrowing & unused includes | `clang-tidy -p build --warnings-as-errors='*' <files>` (and `-p build-release` for GUI TUs) + `clang-tidy -p build --checks='-*,misc-include-cleaner'` | **0 warnings/errors** (exit code 0 with `--warnings-as-errors='*'`), 0 unused `#include`s, and **0** `NOLINT` comments. |
| **3. Complexity** | Cognitive complexity threshold | `clang-tidy -checks="readability-function-cognitive-complexity"` | Cognitive complexity $\le 25$ per function. |
| **4. SOLID / DRY / YAGNI** | SRP, OCP, LSP, ISP, DIP, DRY, YAGNI | Architectural inspection | Clean separation of concerns, no virtual calls in hot loops, no `dynamic_cast` dispatch ladders, reuse `utils/NumberParse.hpp` & `utils/TextParse.hpp` instead of duplicated `strtod`/`trimCopy`/`splitWhitespace`. |
| **5. Numeric & Exception Safety** | UB, NaN/Inf, `catch (...)`, tensor bounds | Code inspection | `std::isfinite` + float-domain `std::clamp` before float→int cast; no bare `catch (...)` in parsing/compute/pybind11; LibTorch `numel()` checked before `data_ptr<T>()`. |
| **6. Concurrency** | Thread safety & alignment | Code inspection | No shared mutable state without lock/reduction; `alignas(64)` on thread-local accumulators. |
| **7. RAII & Ownership** | Memory safety | Code inspection | No raw `new`/`delete`; proper use of `std::span`, `std::unique_ptr`, `std::shared_ptr`. |
| **8. Documentation** | Doxygen completeness | Check public headers | `@param`, `@return`, `@throws` present on all public API methods. |
| **9. Testing** | Unit & Functional tests | `ctest --test-dir build --output-on-failure` | 100% passing tests across all test suites. |

## Phase 3: Diagnostic Output

Present review findings using the strict diagnostic format:
```
[File:Line] -> [Error Category] -> [Root Cause] -> [Fix Action]
```

### Anti-Rationalization Gate
| Excuse | Reality |
| :--- | :--- |
| "`clang-tidy` exited 0 so it's clean." | `clang-tidy` exits 0 on warnings unless `--warnings-as-errors='*'` is set or warning count is explicitly checked (`grep -c ': warning:'`). |
| "Those warnings were pre-existing in the file." | Any file touched in the diff must leave `clang-tidy` and `UnusedIncludes` clean. |
| "GUI files weren't in `build/` so I skipped them." | Verify `src/app/` files against `build-release/` (`BUILD_GUI=ON`). |

### Review Decision Verdict
Conclude the review with one of three explicit states:
- **LGTM (Ready to Commit):** All gates pass, zero issues.
- **NEEDS WORK:** Minor warnings or styling/doc issues that must be remediated.
- **BLOCKED:** Critical defects (compilation error, thread race, memory leak, complexity $> 25$).
