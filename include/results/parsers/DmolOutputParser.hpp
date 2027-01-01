/**
 * @file DmolOutputParser.hpp
 * @brief Result parser for Materials Studio DMol3 .outmol files (SCF/opt history,
 *        energies, Mulliken/Hirshfeld charges, vibrational frequencies/IR, COSMO).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses DMol3 .outmol calculation output files into CalculationResult.
 */
class DmolOutputParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "DMol3 Output"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::DMol3; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".outmol"};
  }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
