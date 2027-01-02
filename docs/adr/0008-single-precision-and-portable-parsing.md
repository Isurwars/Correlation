# ADR-0002: Configurable `real_t` Single-Precision Default and Portable Numeric/Text Parsing

- **Status:** Accepted
- **Date:** 2026-12-31

## Context

Bandwidth-heavy atomic fields benefit from 32-bit storage, while mixed `float`/`double` literals caused silent narrowing and MSVC `/W4` failures. Separately, per-reader `std::strtod`/`std::stod` wrappers accepted `NaN`/`Inf` silently, depended on process locale, and behaved inconsistently across glibc and MSVC `errno`.

## Decision

1. Default `USE_SINGLE_PRECISION=ON` (`real_t = float`; `OFF` selects `double`) and compile with `-Werror=float-conversion` (`/we4244` on MSVC), requiring explicit `static_cast<real_t>(...)`.
2. Accumulate numerically sensitive reductions (variance, OLS regressions, entropy integrals) in `double` internally before casting to `real_t`.
3. Centralize numeric and text parsing in `include/utils/NumberParse.hpp` (`parseDouble`, `parseDoubleOr`, `parseInt<T>` via `std::from_chars` + `std::isfinite`, with `strtod_l` fallback on Apple targets) and `include/utils/TextParse.hpp` (`trimView`, `trimCopy`, `splitWhitespace`, `toLowerCopy`, `lowerExtension`).

## Consequences

- **Positive:** Halves default memory footprint, eliminates silent precision narrowing, rejects `NaN`/`Inf` uniformly across platforms, and removes duplicated parser boilerplate.
- **Tradeoffs / Invariants:** The Apple `strtod_l` branch must stay tested in macOS CI; raw `std::strtod` is flagged by `.agents/scripts/hook_runner.py`.
