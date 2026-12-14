/**
 * @file InverseError.hpp
 * @brief Error types for the correlation_inverse RMC/inverse-modeling module.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstdint>
#include <string>

namespace correlation::inverse {

/**
 * @brief Categorized error codes returned by inverse-modeling operations.
 */
enum class InverseErrorCode : std::uint8_t {
  InvalidConfiguration,
  IncompatibleTargetGrid,
  PackingFailed,
  EmptyCell,
  IoFailure,
  Cancelled
};

/**
 * @brief Error payload returned via std::expected in correlation::inverse.
 */
struct InverseError {
  InverseErrorCode code{InverseErrorCode::InvalidConfiguration};
  std::string message;
};

} // namespace correlation::inverse
