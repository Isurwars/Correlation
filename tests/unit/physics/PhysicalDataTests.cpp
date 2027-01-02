// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "calculators/scattering/XRDCalculator.hpp"
#include "physics/AtomicNumbers.hpp"
#include "physics/PhysicalData.hpp"
#include <gtest/gtest.h>

namespace correlation::testing {

using correlation::real_t;
using namespace correlation::physics;

TEST(PhysicalDataTests, GetCovalentRadiusCorrectly) {
  // Test valid elements
  EXPECT_NEAR(getCovalentRadius("C"), 0.75, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("Si"), 1.16, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("O"), 0.63, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("H"), 0.32, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("U"), 1.70, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("Ac"), 1.86, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getCovalentRadius("Zr"), 1.54, correlation::is_single_precision ? 1e-4 : 1e-6);

  // Test invalid element throws
  EXPECT_THROW(getCovalentRadius("Xx"), std::out_of_range);
  EXPECT_THROW(getCovalentRadius("c"), std::out_of_range); // Case sensitivity
  EXPECT_THROW(getCovalentRadius(""), std::out_of_range);
}

TEST(PhysicalDataTests, GetAtomicMassCorrectly) {
  // Test valid elements
  EXPECT_NEAR(getAtomicMass("H"), 1.008, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getAtomicMass("Si"), 28.085, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getAtomicMass("O"), 15.999, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getAtomicMass("Au"), 196.97, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(getAtomicMass("U"), 238.03, correlation::is_single_precision ? 1e-4 : 1e-6);

  // Test invalid element throws
  EXPECT_THROW(getAtomicMass("Xx"), std::out_of_range);
  EXPECT_THROW(getAtomicMass("si"), std::out_of_range);
}

TEST(PhysicalDataTests, GetAtomicFormFactorsCorrectly) {
  // Test valid element (Silicon) — 11-element Waasmaier-Kirfel (1995)
  auto const silicon_ff = getAtomicFormFactors("Si");
  EXPECT_EQ(silicon_ff.size(), 11U);
  EXPECT_NEAR(silicon_ff[0], 5.275329, correlation::is_single_precision ? 1e-4 : 1e-6);
  EXPECT_NEAR(silicon_ff[10], 0.145073, correlation::is_single_precision ? 1e-4 : 1e-6);

  // Test Hydrogen form factors
  auto const h_ff = getAtomicFormFactors("H");
  EXPECT_EQ(h_ff.size(), 11U);

  // Sum rule: f(Q=0) == Z for all 98 elements in the database, with positive decay at finite Q
  for (const auto &entry : detail::DATABASE) {
    const int atomic_number = atomicNumberFromSymbol(entry.symbol);
    ASSERT_GT(atomic_number, 0) << "Unknown Z for " << entry.symbol;
    const real_t f0 =
        correlation::calculators::XRDCalculator::getAtomicFormFactor(std::string(entry.symbol), 0.0);
    EXPECT_NEAR(f0, static_cast<real_t>(atomic_number), static_cast<real_t>(0.05))
        << "Zero-Q form factor sum rule failed for " << entry.symbol;

    const real_t f_mid = correlation::calculators::XRDCalculator::getAtomicFormFactor(
        std::string(entry.symbol), static_cast<real_t>(6.0));
    EXPECT_GT(f_mid, static_cast<real_t>(0.0)) << "Non-positive f(Q=6) for " << entry.symbol;
    EXPECT_LT(f_mid, f0) << "Form factor did not decay at Q=6 for " << entry.symbol;
  }

  // Test invalid element throws
  EXPECT_THROW(getAtomicFormFactors("Xx"), std::out_of_range);
  EXPECT_THROW(getAtomicFormFactors("InvalidElement"), std::out_of_range);
}

} // namespace correlation::testing
