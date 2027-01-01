---
trigger: model_decision
description: Use when considering delegating an isolated, atomic coding or analysis subtask (≤150 lines) to the local Polystrata MCP server (`llama-cpp-mcp` alias).
---

# Rule: MCP Orchestration (Pointer)

Agent plans, clarifies, reviews; local **Polystrata** MCP only executes atomic tasks (≤ 150 lines) and **never** edits `.agents/` or prompts the user.

| Server (Backend) | Tools | Circuit Breaker | Use for |
| :--- | :--- | :---: | :--- |
| `llama-cpp-mcp` (**Polystrata**, started via `polystrata`) | `ask_model`, `analyse_project` | 15 s (`ask_model`) / 30 s (`analyse_project`) / 180 s (nightly) | Pure math kernels, isolated routines, focused AST/project inspection |

Before nightly or unattended delegation, verify the server is alive and start `polystrata` if not running (`python3 .agents/scripts/mcp_worker.py --check-only --auto-start`, or `run_command` with `IsDaemon=true`).

Envelope, circuit breaker, audit checklist, and telemetry format: [mcp-delegation](file:///home/isurwars/Projects/Correlation/.agents/skills/mcp-delegation/SKILL.md) (telemetry line also in [communication-density](file:///home/isurwars/Projects/Correlation/.agents/rules/communication-density.md)).
