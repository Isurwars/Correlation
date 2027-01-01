/**
 * @file XsfVolumetricReader.hpp
 * @brief Result parser for XCrySDen / Quantum ESPRESSO pp.x 3D volumetric .xsf files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses XCrySDen .xsf files containing BEGIN_DATAGRID_3D volumetric fields.
 */
class XsfVolumetricReader final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "XSF Volumetric"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::QuantumEspresso; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".xsf"}; }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
