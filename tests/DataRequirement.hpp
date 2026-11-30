// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file DataRequirement.hpp
 * @brief Skip-or-fail policy for tests that depend on optional example data.
 */
#pragma once

#include <cstdlib>
#include <string_view>

#include <gtest/gtest.h>

namespace correlation::testing {

/**
 * @brief Records a test skip locally, or a test failure when CORRELATION_REQUIRE_DATA is set (CI).
 *
 * Callers must immediately `return;` after invoking this helper.
 *
 * @param msg Diagnostic message describing the missing example data.
 */
inline void skipOrFailMissingData(std::string_view msg) {
  if (std::getenv("CORRELATION_REQUIRE_DATA") != nullptr) {
    FAIL() << "Required test data missing: " << msg;
  }
  GTEST_SKIP() << msg;
}

} // namespace correlation::testing
