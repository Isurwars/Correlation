/**
 * @file QeOutputParser.hpp
 * @brief Result parser for Quantum ESPRESSO pw.x stdout (.pwo/.out) and data-file-schema.xml.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses Quantum ESPRESSO pw.x text outputs and data-file-schema.xml into CalculationResult.
 */
class QeOutputParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "QE Output"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::QuantumEspresso; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".pwo", ".xml"};
  }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
