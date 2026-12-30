/**
 * @file EosCommand.hpp
 * @brief Options and entry point for the `correlation-cli eos` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <string>

namespace correlation::cli {

/**
 * @brief Command-line options for the `eos` subcommand.
 */
struct EosCommandOptions {
  std::string root_dir;
  std::string model{"bm3"};
  std::string seed;
  std::string output_csv;
};

/**
 * @brief Scans strain-series subdirectories, fits an EOS model, and prints/exports results.
 * @return 0 on success, 1 on error.
 */
int executeEos(const EosCommandOptions &opts);

} // namespace correlation::cli
