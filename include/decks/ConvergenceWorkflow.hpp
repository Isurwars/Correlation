/**
 * @file ConvergenceWorkflow.hpp
 * @brief Automated ENCUT and k-point spacing convergence sweep generator and analyzer for VASP
 *        and CASTEP.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "decks/InputDeckGenerators.hpp"

#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::decks {

/**
 * @brief DFT code targeted by ConvergenceWorkflow.
 */
enum class ConvergenceCode : std::uint8_t {
  VASP,
  CASTEP,
};

/**
 * @brief Parameter swept in a convergence study.
 */
enum class ConvergenceSweepKind : std::uint8_t {
  CutoffEnergy,  ///< Plane-wave cutoff energy (eV); higher is tighter.
  KpointSpacing, ///< Reciprocal k-mesh spacing (1/A); smaller is tighter.
};

/**
 * @brief Specification for generating a convergence sweep directory tree.
 */
struct ConvergenceSweepSpec {
  ConvergenceCode code{ConvergenceCode::VASP};
  ConvergenceSweepKind kind{ConvergenceSweepKind::CutoffEnergy};
  std::vector<double> values{300.0, 400.0, 500.0, 600.0};
  VaspDeckSpec vasp_base{};
  CastepDeckSpec castep_base{};
};

/**
 * @brief Single evaluated point from a completed convergence sweep directory.
 */
struct ConvergencePoint {
  double parameter_value{0.0};
  double total_energy_ev{0.0};
  double energy_per_atom_ev{0.0};
  double delta_energy_mev_per_atom{0.0};
  double max_force_ev_a{0.0};
  std::string source_dir;
};

/**
 * @brief Result of analyzing a completed convergence sweep directory.
 */
struct ConvergenceAnalysisResult {
  ConvergenceSweepKind kind{ConvergenceSweepKind::CutoffEnergy};
  std::vector<ConvergencePoint> points;
  double reference_value{0.0};
  double energy_tolerance_mev_per_atom{1.0};
  std::optional<double> converged_value;
};

/**
 * @class ConvergenceWorkflow
 * @brief Generates VASP/CASTEP convergence sweep trees and analyzes completed runs.
 */
class ConvergenceWorkflow {
public:
  /**
   * @brief Generates a multi-directory InputDeck (`encut_<val>/` or `kspacing_<val>/`).
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  generateSweep(const core::Cell &cell, const ConvergenceSweepSpec &spec);

  /**
   * @brief Scans completed sweep subdirectories under `root_dir` and identifies convergence.
   */
  [[nodiscard]] static std::expected<ConvergenceAnalysisResult, std::string>
  analyzeDirectory(const std::filesystem::path &root_dir,
                   ConvergenceSweepKind kind = ConvergenceSweepKind::CutoffEnergy,
                   double energy_tolerance_mev_per_atom = 1.0, std::string_view seed = {});
};

} // namespace correlation::decks
