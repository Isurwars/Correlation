---
trigger: always_on
---

# Rule: Caveman Navigation (Graph-First Discovery)

1. **Map first:** Before reading any source (`.cpp`, `.hpp`, `.h`, `CMakeLists.txt`), consult `graphify-out/GRAPH_REPORT.md` or `graphify-out/graph.json` to find modules and exact paths.
2. **No blind reads:** No speculative file opening, no wide `grep`, no grepping `#include` to trace dependencies.
3. **Missing/stale graph:** run `graphify update .` first; fall back to `ls`/`find` only if unavailable.
4. **Context diet:** Open only the minimal set of files the graph identifies. Pull headers or upstream deps only when a compile/type error demands it.
5. **Sync:** After a completed, verified plan run `graphify update .` (see [graphify](file:///home/isurwars/Projects/Correlation/.agents/skills/graphify/SKILL.md)).
