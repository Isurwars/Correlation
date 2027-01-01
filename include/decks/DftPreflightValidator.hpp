/**
 * @file DftPreflightValidator.hpp
 * @brief Pre-flight physics and parameter sanity validator for DFT input deck specs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "decks/DftTaskSpec.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace correlation::decks {

/**
 * @brief Diagnostic severity level for pre-flight deck validation.
 */
enum class PreflightSeverity : std::uint8_t {
  Info,
  Warning,
  Error,
};

/**
 * @brief Single diagnostic emitted by DftPreflightValidator.
 */
struct PreflightDiagnostic {
  PreflightSeverity severity{PreflightSeverity::Info};
  std::string code;
  std::string message;
};

/**
 * @brief Aggregated result of pre-flight DFT deck validation.
 */
struct PreflightReport {
  std::vector<PreflightDiagnostic> diagnostics;

  /**
   * @brief Returns true if at least one Error diagnostic is present.
   */
  [[nodiscard]] bool hasErrors() const noexcept;

  /**
   * @brief Returns true if at least one Warning diagnostic is present.
   */
  [[nodiscard]] bool hasWarnings() const noexcept;
};

/**
 * @brief Validates a Cell and DftTaskSpec before input deck generation.
 */
class DftPreflightValidator {
public:
  /**
   * @brief Audits geometry, electronic settings, constraints, and code-specific parameters.
   * @param[in] cell Atomic structure cell.
   * @param[in] spec Layered DFT task specification.
   * @return Report containing all info, warning, and error diagnostics.
   */
  [[nodiscard]] static PreflightReport validate(const core::Cell &cell, const DftTaskSpec &spec);
};

} // namespace correlation::decks
