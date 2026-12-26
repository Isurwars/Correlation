/**
 * @file LammpsFixAveParser.hpp
 * @brief Parser for LAMMPS `fix ave/time` and `fix ave/chunk` output files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses LAMMPS `fix ave/time` (tabular time series) and `fix ave/chunk`
 *        (multi-timestep spatial chunk profiles) into `CalculationResult::thermo_runs`.
 */
class LammpsFixAveParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "LammpsFixAveParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::LAMMPS; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".ave", ".profile", ".chunk"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
