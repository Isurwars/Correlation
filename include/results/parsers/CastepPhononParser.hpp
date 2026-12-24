/**
 * @file CastepPhononParser.hpp
 * @brief Parser for CASTEP harmonic phonon (.phonon) and phonon DOS (.phonon_dos) files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.phonon` (q-points, frequencies, IR/Raman, complex eigenvectors)
 *        and `.phonon_dos` files into `CalculationResult::phonons`.
 */
class CastepPhononParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepPhononParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".phonon", ".phonon_dos"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
