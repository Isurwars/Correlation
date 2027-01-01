/**
 * @file WorkflowDag.cpp
 * @brief Implementation of WorkflowDag topological sort, JSON serialization, and templates.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "workflows/WorkflowDag.hpp"
#include "utils/NumberParse.hpp"

#include <format>
#include <functional>
#include <queue>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace correlation::workflows {

namespace {

[[nodiscard]] std::expected<std::vector<std::string>, std::string>
topologicalSortDag(const std::vector<std::string> &node_ids,
                   const std::vector<std::pair<std::string, std::string>> &edges) {
  const std::size_t node_count = node_ids.size();
  std::unordered_map<std::string, std::size_t> index_of;
  index_of.reserve(node_count * 2U);
  for (std::size_t idx = 0U; idx < node_count; ++idx) {
    index_of.emplace(node_ids[idx], idx);
  }
  std::vector<std::vector<std::size_t>> adjacency(node_count);
  std::vector<std::size_t> in_degree(node_count, 0U);
  for (const auto &[src, dst] : edges) {
    const auto src_it = index_of.find(src);
    const auto dst_it = index_of.find(dst);
    if (src_it == index_of.end() || dst_it == index_of.end()) {
      return std::unexpected("WorkflowDag: unknown node in edge");
    }
    adjacency[src_it->second].push_back(dst_it->second);
    ++in_degree[dst_it->second];
  }
  std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<>> frontier;
  for (std::size_t idx = 0U; idx < node_count; ++idx) {
    if (in_degree[idx] == 0U) {
      frontier.push(idx);
    }
  }
  std::vector<std::string> sorted_nodes;
  sorted_nodes.reserve(node_count);
  while (!frontier.empty()) {
    const std::size_t cur = frontier.top();
    frontier.pop();
    sorted_nodes.push_back(node_ids[cur]);
    for (const std::size_t nxt : adjacency[cur]) {
      if (--in_degree[nxt] == 0U) {
        frontier.push(nxt);
      }
    }
  }
  if (sorted_nodes.size() != node_count) {
    return std::unexpected("WorkflowDag: cycle detected");
  }
  return sorted_nodes;
}

[[nodiscard]] std::optional<std::string> extractQuoted(std::string_view obj, std::string_view key) {
  const std::string needle = std::format(R"("{}")", key);
  const std::size_t pos = obj.find(needle);
  if (pos == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t colon = obj.find(':', pos + needle.size());
  if (colon == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t open_q = obj.find('"', colon + 1U);
  if (open_q == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t close_q = obj.find('"', open_q + 1U);
  if (close_q == std::string_view::npos) {
    return std::nullopt;
  }
  return std::string(obj.substr(open_q + 1U, close_q - open_q - 1U));
}

[[nodiscard]] std::optional<double> extractNumber(std::string_view obj, std::string_view key) {
  const std::string needle = std::format(R"("{}")", key);
  const std::size_t pos = obj.find(needle);
  if (pos == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t colon = obj.find(':', pos + needle.size());
  if (colon == std::string_view::npos) {
    return std::nullopt;
  }
  std::size_t start = colon + 1U;
  while (start < obj.size() && (obj[start] == ' ' || obj[start] == '\t')) {
    ++start;
  }
  std::size_t stop = start;
  while (stop < obj.size() && obj[stop] != ',' && obj[stop] != '}' && obj[stop] != '\n') {
    ++stop;
  }
  return utils::parseDouble(obj.substr(start, stop - start));
}

[[nodiscard]] std::vector<std::string_view> splitTopLevelObjects(std::string_view array_body) {
  std::vector<std::string_view> objs;
  int depth = 0;
  std::size_t start = 0U;
  for (std::size_t idx = 0U; idx < array_body.size(); ++idx) {
    if (array_body[idx] == '{') {
      if (depth == 0) {
        start = idx;
      }
      ++depth;
    } else if (array_body[idx] == '}') {
      --depth;
      if (depth == 0) {
        objs.push_back(array_body.substr(start, idx - start + 1U));
      }
    }
  }
  return objs;
}

[[nodiscard]] std::string_view extractArrayBody(std::string_view json, std::string_view key) {
  const std::string needle = std::format(R"("{}")", key);
  const std::size_t pos = json.find(needle);
  if (pos == std::string_view::npos) {
    return {};
  }
  const std::size_t open_b = json.find('[', pos + needle.size());
  if (open_b == std::string_view::npos) {
    return {};
  }
  int depth = 0;
  for (std::size_t idx = open_b; idx < json.size(); ++idx) {
    if (json[idx] == '[') {
      ++depth;
    } else if (json[idx] == ']') {
      --depth;
      if (depth == 0) {
        return json.substr(open_b + 1U, idx - open_b - 1U);
      }
    }
  }
  return {};
}

[[nodiscard]] std::optional<WorkflowNode> parseNodeObject(std::string_view obj) {
  WorkflowNode node{};
  if (const auto node_id = extractQuoted(obj, "id")) {
    node.id = *node_id;
    node.spec.seed_name = *node_id;
  }
  if (node.id.empty()) {
    return std::nullopt;
  }
  if (const auto lbl = extractQuoted(obj, "label")) {
    node.label = *lbl;
  }
  if (const auto code_str = extractQuoted(obj, "code")) {
    if (const auto parsed_code = decks::parseDftCode(*code_str)) {
      node.spec.code = *parsed_code;
    }
  }
  if (const auto task_str = extractQuoted(obj, "task")) {
    if (const auto parsed_task = decks::parseDftTaskType(*task_str)) {
      node.spec.task = *parsed_task;
    }
  }
  if (const auto cut = extractNumber(obj, "cutoff_ev")) {
    node.spec.cutoff_energy_ev = *cut;
  }
  if (const auto ksp = extractNumber(obj, "kspacing")) {
    node.spec.kpoint_spacing_inv_a = *ksp;
  }
  if (const auto pos_x = extractNumber(obj, "x")) {
    node.canvas_x = static_cast<float>(*pos_x);
  }
  if (const auto pos_y = extractNumber(obj, "y")) {
    node.canvas_y = static_cast<float>(*pos_y);
  }
  return node;
}

} // namespace

std::expected<std::vector<std::string>, std::string> WorkflowDag::topologicalOrder() const {
  std::vector<std::string> node_ids;
  node_ids.reserve(nodes.size());
  for (const auto &node : nodes) {
    node_ids.push_back(node.id);
  }
  std::vector<std::pair<std::string, std::string>> edge_pairs;
  edge_pairs.reserve(edges.size());
  for (const auto &edge : edges) {
    edge_pairs.emplace_back(edge.from_id, edge.to_id);
  }
  return topologicalSortDag(node_ids, edge_pairs);
}

std::vector<std::string> WorkflowDag::upstreamIds(std::string_view node_id) const {
  std::vector<std::string> deps;
  for (const auto &edge : edges) {
    if (edge.to_id == node_id) {
      deps.push_back(edge.from_id);
    }
  }
  return deps;
}

const WorkflowNode *WorkflowDag::findNode(std::string_view node_id) const noexcept {
  for (const auto &node : nodes) {
    if (node.id == node_id) {
      return &node;
    }
  }
  return nullptr;
}

std::string WorkflowDag::toJson() const {
  std::ostringstream out;
  out << "{\n"
      << std::format(R"(  "name": "{}",)", name) << "\n"
      << "  \"nodes\": [\n";
  for (std::size_t idx = 0U; idx < nodes.size(); ++idx) {
    const auto &node = nodes[idx];
    out << std::format(
        R"(    {{"id": "{}", "label": "{}", "code": "{}", "task": "{}", "cutoff_ev": {:.1f}, "kspacing": {:.4f}, "x": {:.1f}, "y": {:.1f}}})",
        node.id, node.label, decks::toString(node.spec.code), decks::toString(node.spec.task),
        node.spec.cutoff_energy_ev, node.spec.kpoint_spacing_inv_a,
        static_cast<double>(node.canvas_x), static_cast<double>(node.canvas_y));
    out << (idx + 1U < nodes.size() ? ",\n" : "\n");
  }
  out << "  ],\n  \"edges\": [\n";
  for (std::size_t idx = 0U; idx < edges.size(); ++idx) {
    const auto &edge = edges[idx];
    out << std::format(R"(    {{"from": "{}", "to": "{}", "port": "{}"}})", edge.from_id,
                       edge.to_id, edge.port);
    out << (idx + 1U < edges.size() ? ",\n" : "\n");
  }
  out << "  ]\n}\n";
  return out.str();
}

std::expected<WorkflowDag, std::string> WorkflowDag::fromJson(std::string_view json_text) {
  if (!json_text.contains("\"nodes\"")) {
    return std::unexpected("WorkflowDag::fromJson: missing nodes array.");
  }
  WorkflowDag dag;
  if (const auto parsed_name = extractQuoted(json_text, "name")) {
    dag.name = *parsed_name;
  }
  for (const auto obj : splitTopLevelObjects(extractArrayBody(json_text, "nodes"))) {
    if (auto node = parseNodeObject(obj)) {
      dag.nodes.push_back(std::move(*node));
    }
  }
  for (const auto obj : splitTopLevelObjects(extractArrayBody(json_text, "edges"))) {
    const auto from_id = extractQuoted(obj, "from");
    const auto to_id = extractQuoted(obj, "to");
    if (from_id && to_id) {
      WorkflowEdge edge{};
      edge.from_id = *from_id;
      edge.to_id = *to_id;
      if (const auto port = extractQuoted(obj, "port")) {
        edge.port = *port;
      }
      dag.edges.push_back(std::move(edge));
    }
  }
  return dag;
}

WorkflowDag WorkflowDag::makeRelaxBandsDosTemplate(decks::DftCode code) {
  WorkflowDag dag;
  dag.name = "relax_bands_dos";

  const auto make_node = [code](std::string node_id, std::string label, WorkflowNodeKind kind,
                                decks::DftTaskType task, float pos_x, float pos_y) {
    WorkflowNode node{};
    node.id = std::move(node_id);
    node.label = std::move(label);
    node.kind = kind;
    node.spec.code = code;
    node.spec.task = task;
    node.spec.seed_name = node.id;
    node.canvas_x = pos_x;
    node.canvas_y = pos_y;
    return node;
  };

  dag.nodes.push_back(make_node("relax", "Geometry Relax", WorkflowNodeKind::Relax,
                                decks::DftTaskType::Relax, 40.0F, 120.0F));
  dag.nodes.push_back(make_node("scf", "Static SCF", WorkflowNodeKind::SinglePoint,
                                decks::DftTaskType::SinglePoint, 260.0F, 120.0F));
  dag.nodes.push_back(make_node("bands", "Band Structure", WorkflowNodeKind::Bands,
                                decks::DftTaskType::BandStructure, 480.0F, 50.0F));
  dag.nodes.push_back(make_node("dos", "Density of States", WorkflowNodeKind::Dos,
                                decks::DftTaskType::Dos, 480.0F, 190.0F));

  dag.edges.push_back(WorkflowEdge{.from_id = "relax", .to_id = "scf", .port = "structure"});
  dag.edges.push_back(WorkflowEdge{.from_id = "scf", .to_id = "bands", .port = "density"});
  dag.edges.push_back(WorkflowEdge{.from_id = "scf", .to_id = "dos", .port = "density"});
  return dag;
}

} // namespace correlation::workflows
