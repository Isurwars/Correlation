/**
 * @file VaspProcarParser.hpp
 * @brief Streaming single-pass parser for VASP PROCAR files with parse-time projection filtering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses VASP PROCAR files into `CalculationResult::bands` and `ProjectionStore`.
 *
 * Streams via `MappedFile` into compact float32 SoA storage, applying
 * `ParseOptions::projection_filter` (ion subset, orbital subset, optional m-summation) during
 * parsing to bound memory on multi-GB files. Supports ISPIN=1, ISPIN=2, and non-collinear (SOC)
 * PROCAR files.
 */
class VaspProcarParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VaspProcarParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".procar"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target,
            const ParseOptions &options) const override;
};

} // namespace correlation::results::parsers
