/**
 * @file CastepOutputParser.hpp
 * @brief Parser for CASTEP main output (.castep) files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.castep` files into CalculationResult.
 *
 * Extracts code version, lattice & atomic coordinates, SCF convergence history,
 * total/free/corrected energies, Fermi energy, Cartesian forces (eV/A),
 * stress tensor (GPa), Mulliken charges and spins, and spin-orbit metadata.
 */
class CastepOutputParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepOutputParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".castep"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
