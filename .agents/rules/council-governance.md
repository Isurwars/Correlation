# Rule: Council Governance & Auto-Trigger Gates

*Activation Mode: Always On*

Single source of truth for rosters & path triggers: [councils.json](file:///home/isurwars/Projects/Correlation/.agents/councils.json).
Execution runbook: [council-orchestration](file:///home/isurwars/Projects/Correlation/.agents/skills/council-orchestration/SKILL.md).

## 1. Mandatory Council Gates
1. **Plan & Spec Integration Gate:** Before finalizing any multi-module implementation plan (`≥ 3` modules, public header/schema changes, or new feature specs), convene the **Architecture & Integration Council** (`architecture-integration`) plus the matching domain council (`scientific-dft`, `ui-ux-3d`, or `parser-security`).
2. **Pre-Commit Gate:** Before running `git commit` on code/UI/build changes, convene every council listed in the `[COUNCIL TRIGGER]` hook alert (via parallel `invoke_subagent`), resolve P0/P1 findings, and record sign-off via:
   ```bash
   python3 .agents/scripts/hook_runner.py record_council_signoff all
   ```
3. **Advisory Edit Flow:** During active editing, `[COUNCIL TRIGGER]` alerts from `PreInvocation` are advisory — do not interrupt mid-slice edits; run the council once the slice compiles cleanly or before committing.

## 2. Exemptions
- Pure documentation/comment-only commits (`*.md`, `LICENSE`, `CHANGELOG.md`) do not require a council gate.
- Explicit user override ("skip council", "just commit") may bypass with `git commit --no-verify` or explicit sign-off note.
- Never auto-start `/swarm` for a council unless the user explicitly invoked `/swarm`; use parallel `invoke_subagent`.
