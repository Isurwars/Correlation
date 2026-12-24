/**
 * @file CastepDensityReader.hpp
 * @brief Parser for CASTEP formatted volumetric grid files (.den_fmt, .pot_fmt, .elf_fmt).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.den_fmt`, `.pot_fmt`, and `.elf_fmt` formatted volumetric files
 *        into `CalculationResult::grids` (including spin density when a 5th column is present).
 */
class CastepDensityReader final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepDensityReader"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".den_fmt", ".pot_fmt", ".elf_fmt"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
