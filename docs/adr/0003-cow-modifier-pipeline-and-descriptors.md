# ADR-0003: Copy-on-Write Modifier Pipeline and Schema-Driven `IModifier` Descriptors

- **Status:** Accepted
- **Date:** 2026-12-31

## Context

`PipelineController` mutates modifier parameters continuously (UI scrubbing, undo/redo, presets) while background workers evaluate frames. Earlier parameter projection and serialization relied on `dynamic_cast` ladders over concrete modifier types, requiring edits across multiple files whenever a modifier was added.

## Decision

1. **Copy-on-Write `PipelineState`:** Modifiers operate on CoW snapshots cached by a deterministic 64-bit FNV-1a `paramHash()` prefix key in `PipelineEngine`.
2. **Schema-Driven `IModifier` Descriptors:** Modifiers expose `describeParams()` and `setParam(key, value)` via `ModifierParamDescriptor`. `PipelineController` maps descriptors generically (`fillDescriptorItemParams` / `applyDescriptorParamUpdate`) without `dynamic_cast`.
3. **Trust Boundary for `.corr` Sessions:** Deserialized JSON values are validated for finiteness and bounds, and embedded Python scripts always load with `trusted = false`.

## Consequences

- **Positive:** New modifiers integrate with the UI and undo/redo automatically without adding `dynamic_cast` branches; unchanged upstream prefixes reuse cached states.
- **Tradeoffs / Invariants:** `paramHash()` encoding must remain deterministic across runs; legacy modifiers should migrate incrementally to `describeParams()`/`setParam()`.
