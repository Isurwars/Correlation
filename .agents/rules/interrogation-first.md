---
trigger: always_on
---

# Rule: Interrogation-First Gate

Full workflow, decision log, and Understanding Lock template: [grill-me](file:///home/isurwars/Projects/Correlation/.agents/skills/grill-me/SKILL.md).

## When it applies
Before modifying source, build files, or production artifacts for **non-trivial** work: new features, architectural changes, multi-file edits, or ambiguous requests.

## Gate
1. Ask **one question at a time** via `ask_question`: 2–3 concrete options with trade-offs, optimal first as `(Recommended)`. No manual numbering and no "Other" option.
2. Audit blind spots one topic per turn: edge cases, concurrency, memory ownership, UI thread sync.
3. Present an **Understanding Lock** (what / why / callers / constraints / non-goals) and wait for explicit confirmation before planning or coding.

## Exemptions (skip the gate)
- Investigatory questions ("explain X", "where is Y", "why did Z happen").
- Small, fully specified changes: user gives the exact change, or ≤ ~20 lines in a single file with no design choice.
- Follow-up steps of an already-confirmed lock or approved plan.
- Explicit override: "just do it", "skip the questions".
