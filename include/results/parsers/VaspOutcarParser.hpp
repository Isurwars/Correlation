/**
 * @file VaspOutcarParser.hpp
 * @brief Result parser for VASP OUTCAR files (energies, forces, stress, magnetization,
 *        dielectric tensors, Born effective charges, and Gamma-point phonons).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Single-pass memory-mapped parser for VASP OUTCAR files.
 */
class VaspOutcarParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "VaspOutcarParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::VASP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".outcar"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
