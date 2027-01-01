---
name: documentation-and-adrs
description: Architecture Decision Records (ADRs) and documentation synchronization for Correlation. Use after major architectural decisions, breaking refactors, or feature milestones.
---

# Documentation & Architecture Decision Records (ADRs)

Preserves *why* architectural decisions were made so future sessions and contributors do not re-litigate settled tradeoffs or break hidden invariants.

## 1. When to Write an ADR
Create `docs/adr/NNNN-<short-kebab-title>.md` whenever a change:
- Introduces or changes a core abstraction (e.g., `IModifier` CoW snapshots, `real_t` single-precision default, `NumberParse.hpp` Apple fallback).
- Adds or replaces a major dependency or build constraint (e.g., Slint, Vulkan, FFTW3, LibTorch, Polystrata MCP).
- Changes a persisted file format or schema (`.corr` session JSON, HDF5/Arrow export layout).

## 2. Compact ADR Template (Keep ≤ 40 lines)
```markdown
# ADR-NNNN: <Title>
- **Status:** Accepted | Superseded by ADR-XXXX
- **Date:** YYYY-MM-DD

## Context
1–3 sentences describing the technical constraint or problem.

## Decision
Concrete choice made and exact files/interfaces affected.

## Consequences
- **Positive:** ...
- **Tradeoffs / Invariants to preserve:** ...
```

## 3. Post-Feature Documentation Sync Checklist
1. **Public Headers (`include/**/*.hpp`):** Doxygen `/** ... */` with `@brief`, `@param`, `@return`, `@throws` on all new public types and functions.
2. **User & Developer Docs:** Update `CHANGELOG.md` (`[Unreleased]`) and relevant `docs/` pages only for user-visible or API-visible changes.
3. **Knowledge Graph:** Run `graphify update .` whenever files are added, moved, or deleted ([graphify](file:///home/isurwars/Projects/Correlation/.agents/skills/graphify/SKILL.md)).
