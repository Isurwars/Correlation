/**
 * @file ThermoExtensionsTests.cpp
 * @brief Scientific-validation tests for ThermoAnalyzer, TransportCalculator,
 *        SpatialBinner, and ElasticConstantsCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ElasticConstantsCalculator.hpp"
#include "analysis/thermo/SpatialBinner.hpp"
#include "analysis/thermo/ThermoAnalyzer.hpp"
#include "analysis/thermo/TransportCalculator.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <numeric>
#include <random>
#include <vector>

namespace correlation::analysis::thermo {
namespace {

std::vector<double> makeBurnInSeries(uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::normal_distribution<double> noise(0.0, 2.0);
  std::vector<double> series(256U, 0.0);
  for (size_t idx = 0U; idx < series.size(); ++idx) {
    const double transient = 250.0 * std::exp(-static_cast<double>(idx) / 8.0);
    series[idx] = 300.0 + transient + noise(rng);
  }
  return series;
}

struct Ar1Config {
  size_t count{0};
  double phi{0.0};
  uint64_t seed{0};
};

std::vector<double> makeCorrelatedAr1Series(const Ar1Config &cfg) {
  std::mt19937_64 rng(cfg.seed);
  std::normal_distribution<double> noise(0.0, std::sqrt(1.0 - cfg.phi * cfg.phi));
  std::vector<double> series(cfg.count, 0.0);
  for (size_t idx = 1U; idx < cfg.count; ++idx) {
    series[idx] = cfg.phi * series[idx - 1U] + noise(rng);
  }
  return series;
}

std::vector<StressStrainSample> makeCubicSiliconSamples() {
  constexpr double C11 = 165.7;
  constexpr double C12 = 63.9;
  constexpr double C44 = 79.6;
  const std::array<std::array<double, 6>, 6> c_mat = {{
      {C11, C12, C12, 0.0, 0.0, 0.0},
      {C12, C11, C12, 0.0, 0.0, 0.0},
      {C12, C12, C11, 0.0, 0.0, 0.0},
      {0.0, 0.0, 0.0, C44, 0.0, 0.0},
      {0.0, 0.0, 0.0, 0.0, C44, 0.0},
      {0.0, 0.0, 0.0, 0.0, 0.0, C44},
  }};

  std::vector<StressStrainSample> samples;
  for (size_t mode = 0U; mode < 6U; ++mode) {
    for (const double sign : {-1.0, 1.0}) {
      StressStrainSample sample;
      sample.strain_voigt.at(mode) = sign * 0.01;
      for (size_t row = 0U; row < 6U; ++row) {
        sample.stress_voigt_gpa.at(row) = c_mat.at(row).at(mode) * sample.strain_voigt.at(mode);
      }
      samples.push_back(sample);
    }
  }
  return samples;
}

TEST(ThermoExtensionsTests, ThermoAnalyzerDetectsBurnInAndCapturesCorrelation) {
  const auto burn_in = makeBurnInSeries(42ULL);
  const auto stats = ThermoAnalyzer::analyzeColumn(burn_in, "Temp", true);
  ASSERT_TRUE(stats.has_value()) << stats.error();
  EXPECT_GE(stats->equilibration_index, 20U);
  EXPECT_NEAR(stats->mean, 300.0, 1.5);

  const auto ar1 = makeCorrelatedAr1Series(Ar1Config{.count = 2048U, .phi = 0.8, .seed = 123ULL});
  const auto corr_stats = ThermoAnalyzer::analyzeColumn(ar1, "Corr", false);
  ASSERT_TRUE(corr_stats.has_value()) << corr_stats.error();
  EXPECT_GT(corr_stats->sem_blocked, corr_stats->sem_naive);
  EXPECT_GT(corr_stats->statistical_inefficiency, 2.0);
}

TEST(ThermoExtensionsTests, GreenKuboIntegratesCorrelatedFluxToAnalyticLimit) {
  // For AR(1) with phi = exp(-dt/tau) and unit variance, integral_0^inf C(t) dt ~= dt / (1 - phi) - 0.5*dt.
  constexpr double PHI = 0.7;
  constexpr double STEP_DT = 0.1;
  const std::vector<std::vector<double>> comps{
      makeCorrelatedAr1Series(Ar1Config{.count = 8000U, .phi = PHI, .seed = 101ULL}),
      makeCorrelatedAr1Series(Ar1Config{.count = 8000U, .phi = PHI, .seed = 202ULL}),
      makeCorrelatedAr1Series(Ar1Config{.count = 8000U, .phi = PHI, .seed = 303ULL}),
  };

  const auto gk_res = TransportCalculator::greenKuboMultiComponent(comps, STEP_DT, 2.0, 40U);
  ASSERT_TRUE(gk_res.has_value()) << gk_res.error();
  EXPECT_NEAR(gk_res->acf.front(), 1.0, 0.1);

  // Trapezoidal sum of phi^k * dt is dt * (0.5 + phi / (1 - phi)).
  const double expected = 2.0 * STEP_DT * (0.5 + PHI / (1.0 - PHI));
  EXPECT_NEAR(gk_res->plateau_value, expected, expected * 0.2);
}

TEST(ThermoExtensionsTests, IonicConductivityComputesNernstEinsteinAndHavenRatio) {
  constexpr double DIFF_A2_PS = 0.25; // D = 0.25 A^2/ps = 2.5e-9 m^2/s
  constexpr double SUM_Q2 = 16.0;
  std::vector<double> times_ps(20U);
  std::vector<double> tracer_msd(20U);
  std::vector<double> collective_msd(20U);
  for (size_t idx = 0U; idx < 20U; ++idx) {
    const double time_val = static_cast<double>(idx) * 0.5;
    times_ps[idx] = time_val;
    tracer_msd[idx] = 6.0 * DIFF_A2_PS * time_val;
    // Collective mobility is 2x tracer (correlated motion => Haven ratio = 0.5).
    collective_msd[idx] = 2.0 * SUM_Q2 * tracer_msd[idx];
  }

  const auto res = TransportCalculator::ionicConductivity(1000.0, 600.0, times_ps, tracer_msd,
                                                          collective_msd, SUM_Q2);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_NEAR(res->tracer_diffusivity_m2_s, 2.5e-9, 1e-12);
  EXPECT_NEAR(res->haven_ratio, 0.5, 1e-9);
  EXPECT_NEAR(res->collective_einstein_s_m, 2.0 * res->nernst_einstein_s_m, 1e-9);
}

TEST(ThermoExtensionsTests, SpatialBinnerConservesCountsAndAveragesProperties) {
  core::Cell cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(20.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  std::vector<double> energies;
  for (int idx = 0; idx < 8; ++idx) {
    cell.addAtom("Si", {static_cast<real_t>(2.0), static_cast<real_t>(2.0),
                        static_cast<real_t>(1.0 + static_cast<double>(idx))});
    energies.push_back(10.0 + static_cast<double>(idx));
  }

  const auto prof = SpatialBinner::bin1D(cell, 2U, 4U, energies);
  ASSERT_TRUE(prof.has_value()) << prof.error();
  const size_t total_count = std::accumulate(prof->counts.begin(), prof->counts.end(), size_t{0});
  EXPECT_EQ(total_count, 8U);
  EXPECT_EQ(prof->counts[2], 0U);
  EXPECT_EQ(prof->counts[3], 0U);

  const double mean_num_dens =
      std::accumulate(prof->number_density_a3.begin(), prof->number_density_a3.end(), 0.0) / 4.0;
  EXPECT_NEAR(mean_num_dens, 8.0 / 2000.0, 1e-12);
  EXPECT_GT(prof->mass_density_g_cm3[0], 0.0);
}

TEST(ThermoExtensionsTests, ElasticConstantsRecoversCubicSiModuliAndBornStability) {
  const auto samples = makeCubicSiliconSamples();
  const auto res = ElasticConstantsCalculator::fitFromStressStrain(samples);
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_TRUE(res->born_stable);
  EXPECT_NEAR(res->stiffness_gpa[0][0], 165.7, 1e-9);
  EXPECT_NEAR(res->stiffness_gpa[0][1], 63.9, 1e-9);
  EXPECT_NEAR(res->stiffness_gpa[3][3], 79.6, 1e-9);

  // Exact cubic bulk modulus K_V = K_R = K_H = (C11 + 2*C12) / 3.
  const double expected_k = (165.7 + 2.0 * 63.9) / 3.0;
  EXPECT_NEAR(res->bulk_voigt_gpa, expected_k, 1e-9);
  EXPECT_NEAR(res->bulk_reuss_gpa, expected_k, 1e-9);
  EXPECT_NEAR(res->bulk_hill_gpa, expected_k, 1e-9);

  // Exact Voigt shear modulus G_V = (C11 - C12 + 3*C44) / 5.
  const double expected_gv = (165.7 - 63.9 + 3.0 * 79.6) / 5.0;
  EXPECT_NEAR(res->shear_voigt_gpa, expected_gv, 1e-9);
  EXPECT_GT(res->young_hill_gpa, 0.0);
  EXPECT_GT(res->poisson_ratio, 0.0);

  // Born-unstable cubic matrix (C11 < C12).
  std::array<std::array<double, 6>, 6> unstable = res->stiffness_gpa;
  unstable[0][0] = 50.0;
  unstable[1][1] = 50.0;
  unstable[2][2] = 50.0;
  const auto unst_res = ElasticConstantsCalculator::analyzeStiffness(unstable);
  ASSERT_TRUE(unst_res.has_value());
  EXPECT_FALSE(unst_res->born_stable);
}

} // namespace
} // namespace correlation::analysis::thermo
