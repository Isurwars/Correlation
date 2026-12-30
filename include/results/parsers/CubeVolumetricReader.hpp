/**
 * @file CubeVolumetricReader.hpp
 * @brief Parser for Gaussian `.cube` volumetric scalar-field and structure files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses Gaussian `.cube` files into `core::VolumetricGrid` (with unit conversion Bohr->A).
 *
 * Supports positive (Bohr) and negative (Angstrom) voxel counts, negative `NATOMS`
 * molecular-orbital header lines, and non-orthogonal voxel basis vectors.
 */
class CubeVolumetricReader final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CubeVolumetricReader"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::Unknown; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".cube", ".cub"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
