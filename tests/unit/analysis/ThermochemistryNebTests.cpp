/**
 * @file ThermochemistryNebTests.cpp
 * @brief Unit tests for ThermochemistryCalculator (ZPE/H/S/G) and NebProfileAnalyzer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/NebProfileAnalyzer.hpp"
#include "analysis/thermo/ThermochemistryCalculator.hpp"

#include <array>
#include <gtest/gtest.h>

namespace correlation::analysis::thermo {
namespace {

TEST(ThermochemistryTests, ComputesExactSingleModeZpeAndCountsImaginaryModes) {
  const std::array<double, 3> freqs{-150.0, 1000.0, 2000.0};
  ThermochemistryOptions opts{};
  opts.regime = ThermoRegime::HarmonicAdsorbate;
  opts.temperature_k = 300.0;

  const auto res = ThermochemistryCalculator::compute(-100.0, freqs, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->real_mode_count, 2);
  EXPECT_EQ(res->imaginary_mode_count, 1);
  // ZPE = 0.5 * (1000 + 2000) * 1.239841984e-4 eV
  EXPECT_NEAR(res->zpe_ev, 0.5 * 3000.0 * 1.239841984e-4, 1e-8);
  EXPECT_GT(res->entropy_ev_per_k, 0.0);
  EXPECT_NEAR(res->gibbs_free_energy_ev, res->enthalpy_ev - res->t_delta_s_ev, 1e-12);
}

TEST(ThermochemistryTests, IdealGasAddsTranslationalAndRotationalEnthalpy) {
  const std::array<double, 1> freqs{1595.0};
  ThermochemistryOptions ads_opts{};
  ads_opts.regime = ThermoRegime::HarmonicAdsorbate;
  ads_opts.temperature_k = 298.15;

  ThermochemistryOptions gas_opts = ads_opts;
  gas_opts.regime = ThermoRegime::IdealGas;
  gas_opts.molecular_mass_amu = 18.015;
  gas_opts.is_linear = false;

  const auto ads = ThermochemistryCalculator::compute(-14.0, freqs, ads_opts);
  const auto gas = ThermochemistryCalculator::compute(-14.0, freqs, gas_opts);
  ASSERT_TRUE(ads.has_value() && gas.has_value());
  // Nonlinear ideal gas adds (2.5 + 1.5) * kB * T = 4 * kB * T to enthalpy
  const double expected_delta_h = 4.0 * 8.617333262e-5 * 298.15;
  EXPECT_NEAR(gas->enthalpy_ev - ads->enthalpy_ev, expected_delta_h, 1e-6);
  EXPECT_GT(gas->entropy_ev_per_k, ads->entropy_ev_per_k);
}

TEST(NebProfileAnalyzerTests, ComputesForwardReverseBarriersAndReactionEnergy) {
  // Asymmetric barrier: reactant=0.0, TS=1.2, product=-0.4
  const std::array<double, 5> energies{0.0, 0.6, 1.2, 0.4, -0.4};
  const auto profile = NebProfileAnalyzer::analyze(energies, 20);
  ASSERT_TRUE(profile.has_value()) << profile.error();

  EXPECT_EQ(profile->ts_image_index, 2U);
  EXPECT_NEAR(profile->reaction_energy_ev, -0.4, 1e-12);
  EXPECT_GE(profile->forward_barrier_ev, 1.2 - 1e-9);
  EXPECT_NEAR(profile->forward_barrier_ev - profile->reverse_barrier_ev,
              profile->reaction_energy_ev, 1e-9);
  EXPECT_EQ(profile->spline_coords.size(), 81U);
}

} // namespace
} // namespace correlation::analysis::thermo
