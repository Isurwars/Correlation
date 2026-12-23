/**
 * @file SymmetryCommand.hpp
 * @brief Options and entry point for the `correlation-cli symmetry` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <string>

namespace correlation::cli {

/**
 * @brief Command-line options for the `symmetry` subcommand.
 */
struct SymmetryOptions {
  std::string input_file;
  double symprec{1e-5};
  double angle_tolerance{-1.0};
  bool show_kpath{false};
  int kpath_points{20};
  bool show_wyckoffs{false};
};

/**
 * @brief Executes symmetry analysis (and optional k-path generation) on a structure file.
 * @param[in] opts Parsed symmetry subcommand options.
 * @return 0 on success, 1 on error.
 */
int executeSymmetry(const SymmetryOptions &opts);

} // namespace correlation::cli
