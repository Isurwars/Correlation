/**
 * @file WorkflowGenerator.hpp
 * @brief Offline multi-stage DFT workflow tree generator (with afterok HPC chaining)
 *        and completed-run aggregator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "decks/HpcJobBatcher.hpp"
#include "workflows/WorkflowDag.hpp"

#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace correlation::workflows {

/**
 * @brief Output summary from generating a multi-stage workflow directory tree.
 */
struct WorkflowGenerationResult {
  std::filesystem::path root_dir;
  std::vector<std::string> stage_dirs;
  std::filesystem::path submit_script;
};

/**
 * @brief Aggregated status of a single stage scanned from disk.
 */
struct StageSummary {
  std::string node_id;
  std::string stage_dir;
  bool completed{false};
  bool converged{false};
  std::optional<double> total_energy_ev;
};

/**
 * @brief Generates runnable offline multi-stage DFT trees and aggregates completed outputs.
 */
class WorkflowGenerator {
public:
  /**
   * @brief Writes `workflow.json`, per-stage 4-code input decks, and a chained `submit_all.sh`
   *        (using Slurm/PBS/SGE `afterok` dependencies) into `root_dir`.
   */
  [[nodiscard]] static std::expected<WorkflowGenerationResult, std::string>
  generateToDirectory(const core::Cell &cell, const WorkflowDag &dag,
                      const std::filesystem::path &root_dir,
                      const decks::HpcJobSpec &hpc_spec = {});

  /**
   * @brief Scans a generated workflow directory and summarizes completed stages via ResultParserFactory.
   */
  [[nodiscard]] static std::expected<std::vector<StageSummary>, std::string>
  aggregateDirectory(const std::filesystem::path &root_dir);
};

} // namespace correlation::workflows
