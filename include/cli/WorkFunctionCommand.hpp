/**
 * @file WorkFunctionCommand.hpp
 * @brief Options and entry point for the `correlation-cli workfunction` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <string>

namespace correlation::cli {

/**
 * @brief Command-line options for the `workfunction` subcommand.
 */
struct WorkFunctionCommandOptions {
  std::string input_file;
  std::string axis{"c"};
  std::string efermi{"auto"};
  double macro_window_a{0.0};
  std::string output_csv;
};

/**
 * @brief Computes slab work function from a LOCPOT / CASTEP potential / cube grid.
 * @return 0 on success, 1 on error.
 */
int executeWorkFunction(const WorkFunctionCommandOptions &opts);

} // namespace correlation::cli
