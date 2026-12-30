/**
 * @file ResultParserFactory.hpp
 * @brief Registry and directory scanner dispatching calculation output files to IResultParser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/parsers/IResultParser.hpp"

#include <expected>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

/**
 * @brief Singleton registry of IResultParser implementations with directory-level aggregation.
 */
class ResultParserFactory {
public:
  [[nodiscard]] static ResultParserFactory &instance();

  /**
   * @brief Registers a parser instance (no-op if null or duplicate name).
   */
  void registerParser(std::unique_ptr<IResultParser> parser);

  /**
   * @brief Finds the first registered parser that accepts the given path.
   * @return Non-owning pointer to matching parser, or nullptr if none matches.
   */
  [[nodiscard]] const IResultParser *findParser(const std::filesystem::path &path) const noexcept;

  /**
   * @brief Parses a single calculation output file using the matching registered parser.
   */
  [[nodiscard]] std::expected<CalculationResult, std::string>
  parseFile(const std::filesystem::path &path, const ParseOptions &options = {}) const;

  /**
   * @brief Scans a calculation directory and merges all recognized outputs for a seed.
   *
   * When `seed` is non-empty, only files whose stem equals `seed` are parsed (e.g.
   * `mp-149.castep`, `mp-149.bands`, `mp-149.pdos_weights`). When `seed` is empty, all
   * recognized output files in `dir` are merged in deterministic order (primary `.castep` or
   * `vasprun.xml` -> `OUTCAR` -> `OSZICAR` -> `DOSCAR` -> `PROCAR` first).
   *
   * @param[in] dir Directory containing calculation output files.
   * @param[in] seed Optional file stem filter.
   * @param[in] options Optional parse-time filter controls.
   * @return Aggregated CalculationResult on success, or diagnostic error if nothing matched.
   */
  [[nodiscard]] std::expected<CalculationResult, std::string>
  parseDirectory(const std::filesystem::path &dir, std::string_view seed = {},
                 const ParseOptions &options = {}) const;

  [[nodiscard]] const std::vector<std::unique_ptr<IResultParser>> &parsers() const noexcept {
    return parsers_;
  }

private:
  ResultParserFactory();
  std::vector<std::unique_ptr<IResultParser>> parsers_;
};

} // namespace correlation::results::parsers
