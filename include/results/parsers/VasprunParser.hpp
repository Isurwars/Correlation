/**
 * @file VasprunParser.hpp
 * @brief Streaming zero-dependency parser for VASP `vasprun.xml` outputs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Streaming parser for VASP `vasprun.xml` files.
 *
 * Extracts Fermi energy, ionic-step energies/forces/stress (converted from kBar to GPa),
 * k-point list/weights, and spin-resolved electronic band eigenvalues & occupations
 * without building an in-memory XML DOM tree.
 */
class VasprunParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VasprunParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".xml"}; }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
