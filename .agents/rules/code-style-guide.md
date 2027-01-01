---
trigger: glob
globs: "**/*.hpp, **/*.cpp, **/*.cxx, **/*.h, **/*.cc, **/*.c, **/*.cu, **/*.cuh"
---

# Rule: C++ Code Style, Memory Safety, and Modern Standards

*Activation Mode: Glob (`**/*.{hpp,cpp,cxx,h,cc,c}`)*

## 1. Static Analysis & Formatting (Clang Tooling)
- **Tooling Compliance:** All C++ code must strictly align with workspace `.clang-format` and `.clang-tidy` rules.
- **Verification Gate:** Run `clang-tidy` against `compile_commands.json` on all modified files prior to task completion. Resolve all warnings and linter findings before presenting code.
- **Strict Compilation:** Code must compile cleanly with `-Wall -Wextra -Wpedantic -Werror` and strict conversion-as-error gates:
  - **Clang:** `-Wfloat-conversion -Wimplicit-float-conversion -Wshorten-64-to-32 -Werror=float-conversion -Werror=implicit-float-conversion -Werror=shorten-64-to-32`
  - **GCC:** `-Wfloat-conversion -Werror=float-conversion`
  - **MSVC:** `/W4 /we4244 /we4267 /we4305`
- **Zero Narrowing & Precision Portability (`C4244`, `C4267`, `C4305`):**
  - Implicit narrowing conversions (`double` to `real_t`/`float`, `size_t` to `AtomID`/`uint32_t` or `int`, `int` to `char`) are hard compilation and `clang-tidy` errors.
  - Always cast floating-point literals assigned or passed to `real_t` with `static_cast<real_t>(...)` (and use `std::numbers::*_v<real_t>` for mathematical constants).
  - Always cast `size_t` indices to `correlation::core::AtomID` (`static_cast<AtomID>(...)`) when calling graph/atom index APIs.
  - Never pass raw `::tolower` or `std::tolower` to `std::ranges::transform`; always use `[](unsigned char chr) { return static_cast<char>(std::tolower(chr)); }`.
  - In `.cu` / GPU files, qualify `<cmath>` functions (`std::sqrt`, `std::cos`, `std::sin`, `std::atan2`) so `float` overloads are selected instead of C `double` functions.
- **Prohibit NOLINT Suppressions:** Never insert `NOLINT`, `NOLINTNEXTLINE`, `NOLINTBEGIN`, `NOLINTEND`, or any inline suppression comments. Fix the root cause in code design or types.
- **Numeric & Exception Safety:**
  - Use `correlation::utils::parseDouble` / `parseInt<T>` (`include/utils/NumberParse.hpp`) instead of raw `std::strtod`/`std::stod`/`std::stoul`/`std::stoll` — rejects `NaN`/`Inf`, avoids MSVC `errno` divergence, and eliminates exception boilerplate.
  - Always check `std::isfinite(val)` and clamp in the floating-point domain *before* casting `float`/`double` to integer types (`uint8_t`, `int`, `size_t`) to prevent undefined behavior.
  - Never use bare `catch (...)` in parsing, numerical, or pybind11 code (it swallows `std::bad_alloc` and breaks Python exception translation). Restrict `catch (...)` to top-level `main()` or thread/FFI boundaries.
- **No Unused Includes (`clangd` `UnusedIncludes: Strict`):** Remove stale `#include` lines whenever editing or refactoring C++ files (keep implicit `pybind11/{stl,functional,complex}.h` type-caster headers).

## 2. Doxygen Documentation Standard
- **Scope:** Every `class`, `struct`, `enum`, `concept`, and public/protected function in header files (`.hpp`) must include Doxygen blocks.
- **Formatting:** Use block style `/** ... */`.
- **Tag Directives:** Explicitly annotate `@param[in]`, `@param[out]`, `@param[in,out]`, `@return`, and `@throws`.

### Example
```cpp
/**
 * @brief Computes the pair distribution function g(r) from simulation coordinates.
 * @param[in] coordinates Atomistic positions in Cartesian space.
 * @param[in] cutoff Radius limit for the correlation calculation.
 * @return Distribution profile containing radius bins and g(r) amplitudes.
 * @throws std::invalid_argument If cutoff is non-positive.
 */
[[nodiscard]] DistributionProfile computeCorrelation(
    std::span<const Vector3D> coordinates, 
    double cutoff
);
```

## 3. Cross-Platform Portability (MSVC / libstdc++ / libc++)

CI builds on Windows (MSVC `/W4`, `/std:c++latest`); a GCC-only build is not proof of portability.

- **No `auto *` on iterators:** Never declare results of `std::find*`, `std::ranges::find*`, `begin()`, or `end()` as `auto *`/`const auto *const`. Iterators are raw pointers only on some standard libraries (e.g. `std::array` on libstdc++), and class types on MSVC.
- **Restructure, don't annotate:** Treat `readability-qualified-auto` hits on iterators as false positives. Resolve them by replacing the held iterator with a range-for loop, index, or `std::optional` return — never by adding `*`.
- **Format strings:** Keep `std::format` argument counts and types explicit and verifiable; a compile-time-check failure on MSVC often cascades from an earlier type error.

## 4. Cognitive Complexity Gate (≤ 25)
- Every function must satisfy `readability-function-cognitive-complexity` ≤ 25; verify with `clang-tidy -p build <file>` and require zero warnings.
- Resolve by decomposition, never suppression: parameter structs, single-responsibility helpers (anonymous namespace / `private:`), guard clauses and early returns, `std::ranges` algorithms instead of nested loops.
- Step-by-step workflow: [refactor-complexity](file:///home/isurwars/Projects/Correlation/.agents/skills/refactor-complexity/SKILL.md).

## Reference

- **See rule:** [solid-principles](file:///home/isurwars/Projects/Correlation/.agents/rules/solid-principles.md) for C++23 SOLID architectural standards (concepts vs interfaces, Single Responsibility, Dependency Inversion).
- **See skill:** [cpp23-scientific](file:///home/isurwars/Projects/Correlation/.agents/skills/cpp23-scientific/SKILL.md) for comprehensive C++ coding standards and guidelines (RAII, smart pointers, modern C++20/23 architecture, const correctness, move semantics, concurrency patterns).