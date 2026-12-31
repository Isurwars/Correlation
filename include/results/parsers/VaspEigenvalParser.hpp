/**
 * @file VaspEigenvalParser.hpp
 * @brief Parser for standalone VASP `EIGENVAL` electronic band eigenvalue files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @class VaspEigenvalParser
 * @brief Parses VASP `EIGENVAL` files (ISPIN=1 and ISPIN=2) into ElectronicBands.
 */
class VaspEigenvalParser final : public IResultParser {
public:
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::string_view name() const noexcept override { return "VASP EIGENVAL"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {"EIGENVAL", ".eigenval"};
  }
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
