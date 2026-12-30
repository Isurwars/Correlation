/**
 * @file IResultParser.hpp
 * @brief Abstract interface for DFT and MD calculation result parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <expected>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

/**
 * @brief Optional parse-time controls forwarded to result parsers.
 */
struct ParseOptions {
  /// Optional ion/orbital filter applied during parsing (e.g. PROCAR).
  ProjectionFilter projection_filter{};
};

/**
 * @brief Interface for parsers that populate a CalculationResult from a simulation output file.
 *
 * Unlike BaseReader (which returns Cell/Trajectory), IResultParser merges energies, forces,
 * stress, eigenvalues, PDOS weights, phonon modes, volumetric grids, or thermo logs into a
 * CalculationResult so multiple companion files from one calculation directory combine cleanly.
 */
class IResultParser {
public:
  virtual ~IResultParser() = default;

  [[nodiscard]] virtual std::string_view name() const noexcept = 0;
  [[nodiscard]] virtual CodeOrigin origin() const noexcept = 0;
  [[nodiscard]] virtual std::vector<std::string> supportedExtensions() const = 0;

  /**
   * @brief Returns true if this parser recognizes the given file path or extension.
   */
  [[nodiscard]] virtual bool canParse(const std::filesystem::path &path) const = 0;

  /**
   * @brief Parses the file and merges its data into an existing CalculationResult.
   * @param[in] path Path to the simulation output file.
   * @param[in,out] result Target CalculationResult to populate.
   * @return Empty expected on success, or diagnostic error message on failure.
   */
  [[nodiscard]] virtual std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result) const = 0;

  /**
   * @brief Parses the file with explicit parse-time options (defaults to ignoring options).
   */
  [[nodiscard]] virtual std::expected<void, std::string>
  parseInto(const std::filesystem::path &path, CalculationResult &result,
            const ParseOptions & /*options*/) const {
    return parseInto(path, result);
  }

  /**
   * @brief Convenience helper returning a freshly populated CalculationResult for a single file.
   */
  [[nodiscard]] std::expected<CalculationResult, std::string>
  parse(const std::filesystem::path &path) const {
    return parse(path, ParseOptions{});
  }

  /**
   * @brief Convenience helper returning a freshly populated CalculationResult with ParseOptions.
   */
  [[nodiscard]] std::expected<CalculationResult, std::string>
  parse(const std::filesystem::path &path, const ParseOptions &options) const {
    CalculationResult result;
    result.origin = origin();
    result.source_path = path.string();
    auto status = parseInto(path, result, options);
    if (!status) {
      return std::unexpected(status.error());
    }
    return result;
  }
};

} // namespace correlation::results::parsers
