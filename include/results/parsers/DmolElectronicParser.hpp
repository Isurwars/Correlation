/**
 * @file DmolElectronicParser.hpp
 * @brief Result parsers for DMol3 .dos and .band electronic files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses DMol3 .dos density-of-states files into DosData.
 */
class DmolDosParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "DMol3 DOS"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::DMol3; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".dos"}; }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

/**
 * @brief Parses DMol3 .band band-structure files into ElectronicBands.
 */
class DmolBandParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "DMol3 Bands"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::DMol3; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override { return {".band"}; }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
