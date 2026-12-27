/**
 * @file VaspVolumetricReader.hpp
 * @brief Parser for VASP volumetric grid files (CHGCAR, LOCPOT, ELFCAR, AECCAR, PARCHG).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses VASP volumetric grid files into core::VolumetricGrid.
 *
 * Converts VASP Fortran column-major (x fastest) storage to C row-major (z fastest)
 * storage and automatically normalizes CHGCAR/AECCAR/PARCHG values by dividing by
 * cell volume so `grid.integrate()` equals the exact total electron count.
 */
class VaspVolumetricReader final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VaspVolumetricReader"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".chgcar", ".locpot", ".elfcar"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
