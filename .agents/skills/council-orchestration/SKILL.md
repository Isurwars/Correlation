---
name: council-orchestration
description: 4-phase Multi-Agent Council protocol (Fan-Out, Cross-Examination, Deterministic Validation, Chairman Synthesis) and sign-off recording for Correlation. Use when a hook triggers a council, before approving a multi-module plan, or before committing code changes.
---

# Skill: Council Orchestration Protocol

Single source of truth for council rosters and path routing: [councils.json](file:///home/isurwars/Projects/Correlation/.agents/councils.json).

## 1. Execution Mode
- **Default:** Launch every member of the triggered council **in parallel** using `invoke_subagent` (read-only audit prompts, isolated context, zero anchoring bias).
- **Explicit `/swarm`:** Only use the `swarm` message board if the user explicitly invoked `/swarm`.

## 2. The 4-Phase Deliberation Protocol

### Phase 1 — Independent Fan-Out (Parallel)
1. Identify required council(s) from the `[COUNCIL TRIGGER]` hook alert or `councils.json`.
2. Spawn all members of the council in a single parallel turn via `invoke_subagent`.
3. Give each member:
   - Exact file list / diff / plan artifact path to audit.
   - Explicit read-only mandate ("Do not edit files; return prioritized P0/P1/P2 findings in `[File:Line] -> [Category] -> [Root Cause] -> [Fix]` format").
   - For the council's designated `"antagonist"` seat in `councils.json`: add an explicit **Red-Team Mandate** ("Actively try to reject or falsify this proposal with concrete counterexamples, failure modes, and simpler alternatives — do not rubber-stamp").

### Phase 2 — Cross-Examination (Only on Conflict)
- If two or more members propose conflicting trade-offs (e.g., M3 visual density vs. layout clipping, or SIMD unrolling vs. cognitive complexity), message the disagreeing subagents via `send_message` with the opposing position and ask for a 3-line resolution.
- Skip Phase 2 if all members agree or raise orthogonal issues.

### Phase 3 — Deterministic Validation
- Verify factual/build/lint claims programmatically before acting (`slint-compiler`, `clang-tidy`, `ctest`, `pytest`). Drop any hallucinated claim that fails deterministic verification.

### Phase 4 — Chairman Synthesis & Sign-Off
1. Synthesize a compact decision table:
   - **Consensus Blockers (P0/P1)** to fix immediately.
   - **Resolved Trade-offs** (from Phase 2).
   - **Open User Decisions** (only if a genuine product preference remains).
2. For major plan reviews or multi-council audits (> 30 lines), write the full report to an artifact (`brain/<conversation-id>/<council>_report.md`) and present only the summary table + link in chat.
3. Once P0/P1 blockers are resolved (or incorporated into the plan), record the ephemeral sign-off for the current diff fingerprint so the `git commit` gate passes:
   ```bash
   python3 .agents/scripts/hook_runner.py record_council_signoff <council-id> [<council-id> ...]
   ```
   Use `all` to sign off every currently triggered council after all have completed:
   ```bash
   python3 .agents/scripts/hook_runner.py record_council_signoff all
   ```
