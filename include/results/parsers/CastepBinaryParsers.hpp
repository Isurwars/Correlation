/**
 * @file CastepBinaryParsers.hpp
 * @brief Fortran unformatted binary parsers for CASTEP `.pdos_bin` and `.elnes_bin` outputs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

namespace correlation::results::parsers {

/**
 * @class CastepPdosBinParser
 * @brief Parses CASTEP Fortran unformatted `.pdos_bin` projected DOS weight files.
 */
class CastepPdosBinParser final : public IResultParser {
public:
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::string_view name() const noexcept override { return "CASTEP .pdos_bin"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".pdos_bin"};
  }
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

/**
 * @class CastepElnesBinParser
 * @brief Parses CASTEP Fortran unformatted `.elnes_bin` core-loss EELS/ELNES matrix elements.
 */
class CastepElnesBinParser final : public IResultParser {
public:
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::string_view name() const noexcept override { return "CASTEP .elnes_bin"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".elnes_bin"};
  }
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

/**
 * @class CastepOmeBinParser
 * @brief Parses CASTEP Fortran unformatted `.ome_bin` optical matrix elements and band gradients.
 */
class CastepOmeBinParser final : public IResultParser {
public:
  [[nodiscard]] bool canParse(const std::filesystem::path &path) const override;
  [[nodiscard]] std::string_view name() const noexcept override { return "CASTEP .ome_bin"; }
  [[nodiscard]] CodeOrigin origin() const noexcept override { return CodeOrigin::CASTEP; }
  [[nodiscard]] std::vector<std::string> supportedExtensions() const override {
    return {".ome_bin"};
  }
  [[nodiscard]] std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &target) const override;
};

} // namespace correlation::results::parsers
