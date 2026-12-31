/**
 * @file PhonopyExporter.hpp
 * @brief Exports Phonopy-compatible FORCE_CONSTANTS and band.yaml files from Correlation phonon
 *        and force-constant data.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "results/CalculationResult.hpp"

#include <cstddef>
#include <expected>
#include <filesystem>
#include <span>
#include <string>

namespace correlation::writers {

/**
 * @class PhonopyExporter
 * @brief Writes standard Phonopy `FORCE_CONSTANTS` and `band.yaml` files.
 */
class PhonopyExporter {
public:
  /**
   * @brief Writes a Phonopy `FORCE_CONSTANTS` file from a flattened (3*N x 3*N) row-major
   *        force-constant matrix (eV / A^2).
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeForceConstants(const std::filesystem::path &path, std::span<const double> force_constants,
                      std::size_t num_atoms);

  /**
   * @brief Writes a Phonopy-compatible `band.yaml` from `PhononData` and optional `Cell`.
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeBandYaml(const std::filesystem::path &path, const results::PhononData &phonons,
                const core::Cell *cell = nullptr);
};

} // namespace correlation::writers
