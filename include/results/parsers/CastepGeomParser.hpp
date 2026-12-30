/**
 * @file CastepGeomParser.hpp
 * @brief Result parser for CASTEP `.geom` optimization trajectories.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.geom` files into `ionic_history`, final energy/forces/stress, and
 * trajectory.
 */
class CastepGeomParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepGeomParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".geom"}; }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
