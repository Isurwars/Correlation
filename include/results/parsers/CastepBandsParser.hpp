/**
 * @file CastepBandsParser.hpp
 * @brief Parser for CASTEP electronic eigenvalue (.bands) files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.bands` files into `CalculationResult::bands`.
 *
 * Converts eigenvalues and Fermi energy from Hartree (atomic units) to eV,
 * reorders out-of-order MPI-dumped k-points by their 1-based k-point index,
 * and supports both collinear spin-polarized and spin-orbit spinor runs.
 */
class CastepBandsParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepBandsParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".bands"}; }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
