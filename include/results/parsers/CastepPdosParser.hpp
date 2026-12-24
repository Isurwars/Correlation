/**
 * @file CastepPdosParser.hpp
 * @brief Parser for CASTEP Fortran-unformatted binary PDOS files (.pdos_weights and .pdos_bin).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses CASTEP `.pdos_weights` (SinglePoint) and `.pdos_bin` (Spectral) binary files.
 *
 * Automatically detects big-endian vs. little-endian Fortran record markers and the optional
 * two-record `.pdos_bin` preamble (`fversion` + `fheader`), populating `CalculationResult::pdos`.
 */
class CastepPdosParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CastepPdosParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".pdos_weights", ".pdos_bin"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
