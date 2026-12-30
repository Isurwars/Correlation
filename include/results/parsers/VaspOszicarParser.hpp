/**
 * @file VaspOszicarParser.hpp
 * @brief Parser for VASP OSZICAR electronic SCF and ionic/MD convergence logs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses VASP OSZICAR files into `CalculationResult::ionic_history` and final energies.
 */
class VaspOszicarParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VaspOszicarParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".oszicar"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
