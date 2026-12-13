---
trigger: model_decision
description: Use when considering delegating an isolated, atomic coding or analysis subtask (≤150 lines) to the local llama-cpp-mcp server.
---

# Rule: MCP Orchestration (Pointer)

Agent plans, clarifies, reviews; MCP only executes atomic tasks (≤ 150 lines) and **never** edits `.agents/` or prompts the user.

| Server | Tools | Use for |
| :--- | :--- | :--- |
| `llama-cpp-mcp` | `ask_model`, `analyse_project` | Pure math kernels, isolated routines, AST inspection |

Envelope, 15 s circuit breaker, audit checklist, and telemetry format: [mcp-delegation](file:///home/isurwars/Projects/Correlation/.agents/skills/mcp-delegation/SKILL.md) (telemetry line also in [communication-density](file:///home/isurwars/Projects/Correlation/.agents/rules/communication-density.md)).
