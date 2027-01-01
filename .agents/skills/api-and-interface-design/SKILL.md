---
name: api-and-interface-design
description: Contract-first C++23 header, .corr schema, and pybind11/NumPy boundary design. Use when designing or modifying public APIs, interfaces, options structs, or serialization formats.
---

# API & Interface Design

Contract-first boundary design for `Correlation`'s C++23 public headers, `.corr` session schemas, and Python bindings. Complements [solid-principles.md](file:///home/isurwars/Projects/Correlation/.agents/rules/solid-principles.md).

## 1. Parse, Don't Validate (Make Illegal States Unrepresentable)
- **Validate at the boundary:** Clamp/check untrusted inputs (cutoffs, bin widths, `shininess >= 1.0`, tensor `numel()`, JSON numbers) at construction or parse time so inner compute kernels never see `NaN`, `Inf`, negative counts, or `stride == 0`.
- **Strong error semantics:** Return `std::expected<T, std::string>` (or domain error enum) for recoverable I/O and parse failures; reserve exceptions for programmer contract violations; never swallow errors with bare `catch (...)`.
- **Option structs over positional lists:** When a function takes 3+ parameters of the same type (`double`, `size_t`, `bool`), bundle them into a named `struct` with sensible defaults to prevent `bugprone-easily-swappable-parameters` and enable designated initializers.

## 2. Module & ABI Boundaries (Hyrum's Law)
- **Span & View parameters:** Accept `std::span<const T>` and `std::string_view` at public boundaries instead of concrete `std::vector` or `const std::string &` unless ownership transfer is required.
- **No `dynamic_cast` leakage:** If callers need to serialize, inspect, or edit parameters of polymorphic types (`IModifier`, `BaseCalculator`), expose a virtual descriptor/serializer method or a `typeId()`-keyed registry—never a multi-branch `dynamic_cast` ladder.
- **Explicit ownership:** Never offer dual raw-pointer + `std::unique_ptr` setters for the same dependency; decide ownership once at construction.

## 3. Schema & Python Contract Compatibility
- **`.corr` JSON sessions:** Bump `schema_version` on breaking layout changes; keep unknown keys forward-compatible; default missing optional fields safely with finite bounds checks.
- **pybind11 / `.pyi` parity:** Every C++ public API exposed in `src/bindings/` must update its `.pyi` stub and document zero-copy NumPy view lifetimes (`keep_alive` / read-only `write=False` flags).

## 4. Anti-Rationalization Check
| Excuse | Reality |
| :--- | :--- |
| "Callers will only pass valid positive numbers." | Fuzzers, hand-edited JSON, and UI text fields will pass `NaN`, `0`, and `1e300`. Clamp/reject at the boundary. |
| "One more `dynamic_cast` branch is faster than adding a virtual method." | Every new modifier/calculator then requires editing 3–4 files (OCP violation). Push behavior onto the interface or registry. |
