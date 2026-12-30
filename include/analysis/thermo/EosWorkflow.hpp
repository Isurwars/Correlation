/**
 * @file EosWorkflow.hpp
 * @brief End-to-end equation-of-state workflow gluing directory parsing to EquationOfStateFitter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/thermo/EquationOfStateFitter.hpp"

#include <expected>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Output of an EOS directory workflow: extracted points + fitted EOS parameters.
 */
struct EosWorkflowResult {
  std::vector<VolumeEnergyPoint> points;
  std::vector<std::string> source_directories;
  EosFitResult fit;
};

/**
 * @brief Scans strain-series calculation subdirectories, extracts (V, E), and fits an EOS.
 */
class EosWorkflow {
public:
  /**
   * @brief Scans immediate subdirectories of `root_dir`, parses each via `ResultParserFactory`,
   *        and fits the resulting E(V) curve.
   */
  [[nodiscard]] static std::expected<EosWorkflowResult, std::string>
  fitDirectory(const std::filesystem::path &root_dir, EosModel model = EosModel::BirchMurnaghan3,
               std::string_view seed = {});
};

} // namespace correlation::analysis::thermo
