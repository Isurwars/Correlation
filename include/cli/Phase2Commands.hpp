/**
 * @file Phase2Commands.hpp
 * @brief CLI subcommands for volumetric charge-density difference (`volumetric-diff`),
 *        Bader charge partitioning (`bader`), and headless `.corr` pipeline execution (`pipeline`).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace correlation::cli {

/**
 * @brief Options for `correlation-cli volumetric-diff`.
 */
struct VolumetricDiffOptions {
  std::string total_file;              ///< Combined system grid (CHGCAR, .den_fmt, .cube).
  std::vector<std::string> sub_files;  ///< One or more subsystem grid files to subtract.
  std::string output_cube{"diff.cube"}; ///< Output Gaussian .cube path.
};

/**
 * @brief Options for `correlation-cli bader`.
 */
struct BaderCommandOptions {
  std::string input_file;          ///< Charge density volumetric file (CHGCAR, .den_fmt, .cube).
  double vacuum_tolerance{1e-6};   ///< Vacuum cutoff density threshold.
  std::string output_csv;          ///< Optional CSV export path for per-atom Bader table.
};

/**
 * @brief Options for `correlation-cli pipeline`.
 */
struct PipelineCommandOptions {
  std::string session_file;        ///< Input `.corr` JSON pipeline session file.
  std::string input_override;      ///< Optional override for session source structure/trajectory.
  std::size_t frame_index{0U};     ///< Frame index to evaluate (default: 0).
  std::string output_dir;          ///< Optional directory to export DataTable CSVs.
};

int executeVolumetricDiff(const VolumetricDiffOptions &opts);
int executeBader(const BaderCommandOptions &opts);
int executePipeline(const PipelineCommandOptions &opts);

} // namespace correlation::cli
