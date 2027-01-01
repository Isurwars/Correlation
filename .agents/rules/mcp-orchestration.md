---
trigger: model_decision
description: Use when considering delegating an isolated, atomic coding or analysis subtask (≤150 lines) to the local Polystrata MCP server (`llama-cpp-mcp` alias).
---

# Rule: MCP Orchestration (Pointer)

Agent plans, clarifies, reviews; local **Polystrata** MCP only executes atomic tasks (≤ 150 lines) and **never** edits `.agents/` or prompts the user.

| Server (Backend) | Tools | Circuit Breaker | Use for |
| :--- | :--- | :---: | :--- |
| `llama-cpp-mcp` (**Polystrata**) | `ask_model`, `analyse_project` | 15 s (`ask_model`) / 30 s (`analyse_project`) | Pure math kernels, isolated routines, focused AST/project inspection |

Envelope, circuit breaker, audit checklist, and telemetry format: [mcp-delegation](file:///home/isurwars/Projects/Correlation/.agents/skills/mcp-delegation/SKILL.md) (telemetry line also in [communication-density](file:///home/isurwars/Projects/Correlation/.agents/rules/communication-density.md)).
