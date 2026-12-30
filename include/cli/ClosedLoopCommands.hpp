/**
 * @file ClosedLoopCommands.hpp
 * @brief CLI subcommands for v6.0 Closed Loop workflows: `converge`, `hull`, and `active-learn`.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <string>

namespace correlation::cli {

/**
 * @brief Options for `correlation-cli converge`.
 */
struct ConvergeCommandOptions {
  std::string root_dir;
  std::string kind{"encut"}; ///< "encut" or "kspacing".
  double tolerance_mev{1.0};
  std::string seed;
};

/**
 * @brief Options for `correlation-cli hull`.
 */
struct HullCommandOptions {
  std::string csv_file; ///< CSV with columns: name,formula,total_energy_ev.
  double stability_tol_ev{1e-6};
};

/**
 * @brief Options for `correlation-cli active-learn`.
 */
struct ActiveLearnCommandOptions {
  std::string trajectory_file;
  std::string output_dir{"al_decks"};
  std::size_t num_select{5U};
  std::string deck_code{"vasp"};  ///< "vasp" or "castep".
  std::string scheduler{"slurm"}; ///< "slurm", "pbs", or "none".
};

/// @brief Executes `correlation-cli converge`. Returns 0 on success, 1 on error.
int executeConverge(const ConvergeCommandOptions &opts);

/// @brief Executes `correlation-cli hull`. Returns 0 on success, 1 on error.
int executeHull(const HullCommandOptions &opts);

/// @brief Executes `correlation-cli active-learn`. Returns 0 on success, 1 on error.
int executeActiveLearn(const ActiveLearnCommandOptions &opts);

} // namespace correlation::cli
