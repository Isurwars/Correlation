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

#include <gtest/gtest.h>

/// Skips locally when example data is absent; fails when CORRELATION_REQUIRE_DATA is set (CI).
#define CORRELATION_SKIP_OR_FAIL_MISSING_DATA(msg)                                                 \
  do {                                                                                             \
    if (std::getenv("CORRELATION_REQUIRE_DATA") != nullptr) {                                      \
      FAIL() << "Required test data missing: " << msg;                                             \
    }                                                                                              \
    GTEST_SKIP() << msg;                                                                           \
  } while (false)
