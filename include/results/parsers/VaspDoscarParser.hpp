/**
 * @file VaspDoscarParser.hpp
 * @brief Parser for VASP DOSCAR total, integrated, and site/orbital-projected DOS files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses VASP DOSCAR files into `CalculationResult::dos`.
 *
 * Supports non-spin-polarized (`ISPIN=1`), collinear spin-polarized (`ISPIN=2`), and
 * non-collinear (4-component) site-projected blocks for `LORBIT` 10, 11, and 12.
 */
class VaspDoscarParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VaspDoscarParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".doscar"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
