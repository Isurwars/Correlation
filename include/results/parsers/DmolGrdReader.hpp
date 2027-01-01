/**
 * @file DmolGrdReader.hpp
 * @brief Result parser for Materials Studio / DMol3 InsightII 3D volumetric .grd files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses DMol3 InsightII .grd 3D volumetric density/orbital/ESP files into VolumetricGrid.
 */
class DmolGrdReader final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "DMol3 GRD Volumetric"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::DMol3; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".grd"}; }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
