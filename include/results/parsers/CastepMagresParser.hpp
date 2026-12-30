/**
 * @file CastepMagresParser.hpp
 * @brief Parser for CASTEP `.magres` solid-state NMR shielding and EFG tensor files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses `.magres` files (`[atoms]` and `[magres]` blocks) into `CalculationResult::nmr`.
 *
 * Computes Haeberlen principal shielding parameters (`iso`, `aniso`, `asym`) and EFG
 * principal component `Vzz` and asymmetry `eta_Q` from the symmetrized 3x3 tensors.
 */
class CastepMagresParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepMagresParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".magres"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
