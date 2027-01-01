/**
 * @file QeElectronicParser.hpp
 * @brief Result parsers for Quantum ESPRESSO bands.x (bands.dat) and dos.x (dos.dat / pdos_tot).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses Quantum ESPRESSO bands.x filband output into ElectronicBands.
 */
class QeBandsParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "QE Bands"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::QuantumEspresso; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".bands.dat"};
  }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

/**
 * @brief Parses Quantum ESPRESSO dos.x output into DosData.
 */
class QeDosParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "QE DOS"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::QuantumEspresso; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".dos.dat"};
  }

  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;

  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
