---
name: security-and-fuzz-auditing
description: Security and robustness audit for untrusted scientific file parsers, .corr session deserializers, embedded scripts, LibTorch tensors, and libFuzzer targets. Use when editing readers, parsers, serializers, or MLIP loaders.
---

# Security & Fuzz Auditing (C++23 Scientific I/O)

Threat-focused audit workflow for code that ingests untrusted files, user-edited configs, or MLIP model artifacts in `Correlation`.

## 1. Threat Surfaces
1. **Scientific File Readers & Parsers** (`src/readers/`, `src/results/parsers/`): Malformed CIF, XYZ, LAMMPS, VASP, CASTEP, or binary `.pdos_bin`/`.ome_bin` files.
2. **Session Deserialization & Embedded Scripts** (`src/pipeline/PipelineSerializer.cpp`, `src/app/core/SettingsManager.cpp`): Hand-edited JSON, huge array indices, and `.corr` embedded Python scripts.
3. **MLIP & Volumetric Buffers** (`src/mlip/`, `src/calculators/volumetric/`): TorchScript outputs with mismatched shapes/dtypes or huge 3D grid allocations.

## 2. Mandatory Audit Checklist
- [ ] **Finite & Bounded Numeric Parsing:** Use [NumberParse.hpp](file:///home/isurwars/Projects/Correlation/include/utils/NumberParse.hpp) (`parseDouble`, `parseInt<T>`); reject `NaN`/`Inf` and check `std::isfinite` + range before casting `double`/`float` to `int`/`uint8_t`/`size_t`.
- [ ] **Allocation Caps & Integer Overflow:** Guard `nx * ny * nz` grid allocations and `atom_count * stride` multiplications against overflow and absurd header counts before `resize()`/`assign()`.
- [ ] **Bounds & Index Validation:** Verify `stride > 0`, `row < rowCount()`, `node_idx < nodes.size()`, and LibTorch `tensor.numel() >= required_elems` before raw pointer or flat-index access.
- [ ] **Script Trust Boundary:** Embedded Python scripts loaded from `.corr` files MUST default to `trusted = false` and require explicit user confirmation before execution.
- [ ] **No Bare `catch (...)`:** Never mask `std::bad_alloc` or corrupt partial state silently; return `std::unexpected(...)` cleanly.

## 3. Fuzz & Regression Verification
- Add or extend malformed-input tests in `tests/unit/readers/` (empty file, truncated header, huge/negative atom count, `NaN`/`Inf` coordinates, degenerate zero lattice).
- When modifying a reader/parser with a fuzz target in `tests/fuzz/`, ensure its CMake target uses an isolated `OUT_DIR` (`corpus_out_${TARGET_NAME}`) and run:
  ```bash
  ctest --test-dir build -R "MalformedInput|Fuzz|Parser" --output-on-failure
  ```
