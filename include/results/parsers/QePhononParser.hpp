/**
 * @file QePhononParser.hpp
 * @brief Result parser for Quantum ESPRESSO matdyn.x (.freq, .phdos) phonon outputs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses Quantum ESPRESSO phonon dispersion (.freq) and phonon DOS (.phdos) files.
 */
class QePhononParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "QE Phonon"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::QuantumEspresso; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".freq", ".phdos"};
  }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
