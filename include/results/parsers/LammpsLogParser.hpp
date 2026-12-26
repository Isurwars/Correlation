/**
 * @file LammpsLogParser.hpp
 * @brief Parser for LAMMPS thermo log files (log.lammps, *.log) supporting multi-run blocks
 *        in custom/one and multi thermo styles.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @brief Parses LAMMPS `log.lammps` files into `CalculationResult::thermo_runs`.
 *
 * Extracts LAMMPS version, units style, and every `run` / `minimize` thermo table
 * (both tabular `one`/`custom` style and `multi` key-value style) into separate
 * `ThermoSeries` entries.
 */
class LammpsLogParser final : public IResultParser {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "LammpsLogParser"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::LAMMPS; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".log", ".lammps"};
  }
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const override;
};

} // namespace correlation::results::parsers
