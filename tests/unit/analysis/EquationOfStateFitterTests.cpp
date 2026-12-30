/**
 * @file EquationOfStateFitterTests.cpp
 * @brief Unit tests for EquationOfStateFitter (Birch-Murnaghan, Vinet, Murnaghan).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/EquationOfStateFitter.hpp"

#include <gtest/gtest.h>
#include <vector>

namespace correlation::analysis::thermo {
namespace {

std::vector<VolumeEnergyPoint> makeSyntheticCurve(EosModel model, double eq_e, double eq_v,
                                                  double bulk_gpa, double bulk_prime) {
  std::vector<VolumeEnergyPoint> pts;
  for (int idx = -3; idx <= 3; ++idx) {
    const double vol = eq_v * (1.0 + 0.03 * static_cast<double>(idx));
    const double energy =
        EquationOfStateFitter::evaluateModel(model, vol, eq_e, eq_v, bulk_gpa, bulk_prime);
    pts.push_back({.volume_a3 = vol, .energy_ev = energy});
  }
  return pts;
}

TEST(EquationOfStateFitterTests, RecoversExactBirchMurnaghanParameters) {
  constexpr double EQ_E = -10.84;
  constexpr double EQ_V = 40.04;
  constexpr double BULK_GPA = 98.5;
  constexpr double BULK_P = 4.2;

  const auto pts = makeSyntheticCurve(EosModel::BirchMurnaghan3, EQ_E, EQ_V, BULK_GPA, BULK_P);
  const auto res = EquationOfStateFitter::fit(pts, EosModel::BirchMurnaghan3);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &fit = res.value();
  EXPECT_NEAR(fit.e0_ev, EQ_E, 1e-7);
  EXPECT_NEAR(fit.v0_a3, EQ_V, 1e-6);
  EXPECT_NEAR(fit.b0_gpa, BULK_GPA, 1e-4);
  EXPECT_NEAR(fit.b0_prime, BULK_P, 1e-3);
  EXPECT_LT(fit.residual_rms_ev, 1e-8);
  EXPECT_FALSE(fit.ill_conditioned);
}

TEST(EquationOfStateFitterTests, RecoversVinetAndMurnaghanAndRejectsTooFewPoints) {
  constexpr double EQ_E = -15.2;
  constexpr double EQ_V = 36.0;
  constexpr double BULK_GPA = 140.0;
  constexpr double BULK_P = 4.5;

  const auto vinet_pts = makeSyntheticCurve(EosModel::Vinet, EQ_E, EQ_V, BULK_GPA, BULK_P);
  const auto v_res = EquationOfStateFitter::fit(vinet_pts, EosModel::Vinet);
  ASSERT_TRUE(v_res.has_value()) << v_res.error();
  EXPECT_NEAR(v_res.value().b0_gpa, BULK_GPA, 1e-3);
  EXPECT_NEAR(v_res.value().b0_prime, BULK_P, 1e-2);

  const auto murn_pts = makeSyntheticCurve(EosModel::Murnaghan, EQ_E, EQ_V, BULK_GPA, BULK_P);
  const auto m_res = EquationOfStateFitter::fit(murn_pts, EosModel::Murnaghan);
  ASSERT_TRUE(m_res.has_value()) << m_res.error();
  EXPECT_NEAR(m_res.value().b0_gpa, BULK_GPA, 1e-3);
  EXPECT_NEAR(m_res.value().b0_prime, BULK_P, 1e-2);

  const std::vector<VolumeEnergyPoint> few(vinet_pts.begin(), vinet_pts.begin() + 4);
  EXPECT_FALSE(EquationOfStateFitter::fit(few).has_value());
}

} // namespace
} // namespace correlation::analysis::thermo
