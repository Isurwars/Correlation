---
name: mcp-delegation
description: Prompt envelope, constraints, and circuit breaker for delegating atomic tasks to the local Polystrata MCP server (registered as `llama-cpp-mcp`). Use when delegating a kernel or focused analysis to the local MCP model.
---

# MCP Delegation Protocol

This skill governs the delegation of atomic code generation, algorithmic optimization, and focused code inspection tasks to the local **Polystrata** Model Context Protocol (MCP) server (currently registered under server name `llama-cpp-mcp`).

---

## 1. Architectural Boundaries

- **Primary Agent (Orchestrator & Tech Lead):** Retains total ownership of system architecture, requirement clarification, file system modifications, and quality gate enforcement.
- **MCP Server (Execution Worker):** Operates strictly as a stateless, atomic execution worker. MCP never edits workspace rules, author plans, or prompts the user directly.

---

## 2. Delegation Eligibility Criteria

Delegate to MCP **only** when the task matches all of the following criteria:
1. **Isolated Scope:** Self-contained mathematical routine, SIMD/parallel loop kernel, unit test fixture, or isolated pure function.
2. **Context Budget:** Input code context is $\le 150$ lines.
3. **Deterministic Contract:** Input parameters, invariants, and expected outputs are mathematically or logically crisp.

**Prohibited from Delegation:**
- Architectural refactorings crossing multiple headers.
- Build system modifications (`CMakeLists.txt`).
- Direct editing of `.agents/` rules, skills, or directives.
- Open-ended discovery or exploratory workspace queries.

---

## 3. Delegation Envelope Template

When calling `call_mcp_tool` with `ask_model`, format the prompt payload strictly with the following contract wrapper:

```markdown
[ROLE: Specialized C++23 Execution Worker]
[TASK]: <Specific function or kernel to implement/refactor>
[INVARIANTS]:
- Modern C++23, RAII wrappers, zero raw pointers (new/delete).
- Cognitive complexity strictly <= 25 (readability-function-cognitive-complexity).
- Cache-line alignment (alignas(64)) for parallel shared structures; avoid false sharing.
- Zero suppression comments (no NOLINT, no NOLINTNEXTLINE).
- Pure code output only. No pleasantries, no conversational preamble.

[INPUT CONTEXT]:
```cpp
<Tight context anchor <= 150 lines>
```

[EXPECTED SIGNATURE / OUTPUT]:
```cpp
<Exact return type and function signature>
```
```

---

## 4. Backend Routing & Dispatch

| Server Name | Backend | Available Tools | Primary Use Case |
| :--- | :--- | :--- | :--- |
| **`llama-cpp-mcp`** | **Polystrata** (`polystrata` daemon; `POLYSTRATA_URL` / `MCP_SERVER_URL`) | `ask_model`, `analyse_project` | Fast local model inference for localized C++23 routines, SIMD micro-kernels, and focused project analysis. |

### Liveness Check & Auto-Start (Nightly / Unattended Runs)
Before delegating in nightly or unattended runs, verify that `polystrata` is alive (`http://127.0.0.1:8080/v1/chat/completions`) and start it if not running:
```bash
python3 .agents/scripts/mcp_worker.py --check-only --auto-start
```
(Or launch `polystrata` via `run_command` with `IsDaemon=true` if the MCP health check fails.)

### Output Budget & Chunking
- The local Polystrata server enforces a per-completion token cap (~1024 tokens by default even when higher `--max-tokens` is requested). Keep each prompt scoped to a single focused output (e.g., ≤ 8 table rows or one function ≤ 150 lines) rather than requesting multi-section reports in a single call.
- On timeout or empty response, retry **once** with a smaller chunk before falling back to Primary Agent execution.

---

## 5. Circuit Breaker & Fallback Protocol

```mermaid
graph TD
    A[Start Delegation] --> B[Dispatch MCP Tool Call]
    B --> C{Response within 15s?}
    C -- Yes --> D{Syntax & Invariants Pass?}
    C -- No (Timeout/Error) --> F[Trigger Circuit Breaker]
    D -- Pass --> E[Accept & Apply Changes]
    D -- Fail (Hallucination/Bad C++) --> F
    F --> G[Direct Primary Agent Execution]
```

1. **Timeout Allocation:** If `ask_model` exceeds **15 seconds** (or `analyse_project` exceeds **30 seconds**) or returns a connection error, trigger the circuit breaker immediately.
2. **Deterministic Fallback:** Primary Agent assumes direct control and generates the required routine internally. Never retry failing MCP calls in an unbounded loop.
3. **Telemetry Logging:** Log fallback occurrences using the strict telemetry format below.

---

## 6. Doubt-Driven Audit & Verification Checklist

Never accept MCP findings or code blindly—verify every line number, symbol name, and API signature against the actual workspace source file first (excerpt-only prompts can produce plausible false positives). Before applying any MCP output, confirm:
- [ ] **Real-Source Grounding:** Cited file, line, and surrounding lifetime/control flow verified in full source.
- [ ] **Standards & Invariants:** Conforms to [code-style-guide.md](file:///home/isurwars/Projects/Correlation/.agents/rules/code-style-guide.md) and [solid-principles.md](file:///home/isurwars/Projects/Correlation/.agents/rules/solid-principles.md) (C++23, RAII, complexity ≤ 25, zero `NOLINT`, `alignas(64)`).
- [ ] **Build & Static Gate:** Verified with `cmake --build build`, `ctest`, and `clang-tidy -p build --warnings-as-errors='*'`.

---

## 7. Telemetry Reporting Format

Whenever MCP is engaged, emit a concise checkpoint log:

```
[MCP: <ServerName>] -> [Task: <Action>] -> [Status: OK | FALLBACK] -> [Audit: PASS | REJECTED]
```

*Example:* `[MCP: llama-cpp-mcp] -> [Task: Pair correlation kernel] -> [Status: OK] -> [Audit: PASS]`
