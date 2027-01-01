/**
 * @file WorkflowDag.hpp
 * @brief Declarative multi-stage DFT workflow DAG (workflow.json) shared by CLI, Python,
 *        and the interactive Slint Flowchart Editor.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "decks/DftTaskSpec.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::workflows {

/**
 * @brief Semantic category of a node in a multi-stage DFT workflow DAG.
 */
enum class WorkflowNodeKind : std::uint8_t {
  Structure,
  Relax,
  CellRelax,
  SinglePoint,
  Bands,
  Dos,
  Phonon,
  Elastic,
  Eos,
  Neb,
  Volumetric,
};

/**
 * @brief Single computational stage inside a WorkflowDag.
 */
struct WorkflowNode {
  std::string id;
  std::string label;
  WorkflowNodeKind kind{WorkflowNodeKind::SinglePoint};
  decks::DftTaskSpec spec{};
  float canvas_x{0.0F};
  float canvas_y{0.0F};
};

/**
 * @brief Directed dependency edge between two workflow stages (`from_id -> to_id`).
 */
struct WorkflowEdge {
  std::string from_id;
  std::string to_id;
  std::string port{"structure"};
};

/**
 * @brief Directed acyclic graph representing a chained multi-stage DFT workflow.
 */
class WorkflowDag {
public:
  std::string name{"workflow"};
  std::vector<WorkflowNode> nodes;
  std::vector<WorkflowEdge> edges;

  /**
   * @brief Computes a deterministic topological execution order using Kahn's algorithm.
   * @return Ordered list of node IDs, or error if a cycle or unknown edge endpoint exists.
   */
  [[nodiscard]] std::expected<std::vector<std::string>, std::string> topologicalOrder() const;

  /**
   * @brief Returns all direct upstream dependency node IDs for `node_id`.
   */
  [[nodiscard]] std::vector<std::string> upstreamIds(std::string_view node_id) const;

  /**
   * @brief Finds a node by ID, returning nullptr if not found.
   */
  [[nodiscard]] const WorkflowNode *findNode(std::string_view node_id) const noexcept;

  /**
   * @brief Serializes the workflow DAG to deterministic `workflow.json` text.
   */
  [[nodiscard]] std::string toJson() const;

  /**
   * @brief Parses a WorkflowDag from `workflow.json` text.
   */
  [[nodiscard]] static std::expected<WorkflowDag, std::string> fromJson(std::string_view json_text);

  /**
   * @brief Builds a standard `Relax -> SCF -> (Bands, DOS)` workflow template for `code`.
   */
  [[nodiscard]] static WorkflowDag makeRelaxBandsDosTemplate(decks::DftCode code);
};

} // namespace correlation::workflows
