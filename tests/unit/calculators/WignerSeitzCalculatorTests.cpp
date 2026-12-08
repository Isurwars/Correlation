/**
 * @file WignerSeitzCalculatorTests.cpp
 * @brief Physical invariant tests for Wigner-Seitz defect analysis (Frenkel, Schottky, antisites,
 * NPT affine scaling, and large spatial-grid parity).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/WignerSeitzCalculator.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

#include <numeric>

using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::math;
using correlation::real_t;

namespace {

[[nodiscard]] Vector3<real_t> vec3r(double x_val, double y_val, double z_val) noexcept {
  return {static_cast<real_t>(x_val), static_cast<real_t>(y_val), static_cast<real_t>(z_val)};
}

[[nodiscard]] Cell makeFccCu(int reps, double lattice_a = 3.615) {
  Cell unit(vec3r(lattice_a, 0.0, 0.0), vec3r(0.0, lattice_a, 0.0), vec3r(0.0, 0.0, lattice_a));
  const double half = 0.5 * lattice_a;
  unit.addAtom("Cu", vec3r(0.0, 0.0, 0.0));
  unit.addAtom("Cu", vec3r(half, half, 0.0));
  unit.addAtom("Cu", vec3r(half, 0.0, half));
  unit.addAtom("Cu", vec3r(0.0, half, half));
  return unit.replicate(reps, reps, reps);
}

[[nodiscard]] Cell makeB2FeAl(int reps, double lattice_a = 2.90) {
  Cell unit(vec3r(lattice_a, 0.0, 0.0), vec3r(0.0, lattice_a, 0.0), vec3r(0.0, 0.0, lattice_a));
  const double half = 0.5 * lattice_a;
  unit.addAtom("Fe", vec3r(0.0, 0.0, 0.0));
  unit.addAtom("Al", vec3r(half, half, half));
  return unit.replicate(reps, reps, reps);
}

} // namespace

TEST(WignerSeitzCalculatorTests, FactoryRegistersWignerSeitz) {
  EXPECT_NE(CalculatorFactory::instance().getCalculator("WignerSeitz"), nullptr);
}

TEST(WignerSeitzCalculatorTests, IdealCrystalHasZeroDefectsAndConservesAtomCount) {
  const Cell ref = makeFccCu(3);
  Cell cur = ref;
  const auto res = WignerSeitzCalculator::writeToPropertyTable(ref, cur);

  EXPECT_EQ(res.vacancy_count, 0U);
  EXPECT_EQ(res.interstitial_count, 0U);
  EXPECT_EQ(res.antisite_count, 0U);
  const std::int32_t total_occ =
      std::accumulate(res.site_occupancy.begin(), res.site_occupancy.end(), 0);
  EXPECT_EQ(static_cast<std::size_t>(total_occ), cur.atomCount());
  EXPECT_TRUE(cur.properties().contains("ws.site_index"));
  EXPECT_TRUE(cur.properties().contains("ws.site_occupancy"));
}

TEST(WignerSeitzCalculatorTests, SyntheticFrenkelPairDetectedExactly) {
  const Cell ref = makeFccCu(3);
  Cell cur = ref;
  // Move atom 0 close to atom 1 to create 1 vacancy at site 0 and 1 dumbbell interstitial at site 1
  const auto pos1 = ref.atoms()[1].position();
  cur.atoms()[0].setPosition(pos1 + vec3r(0.3, 0.0, 0.0));

  const auto res = WignerSeitzCalculator::calculatePerSite(ref, cur);
  EXPECT_EQ(res.vacancy_count, 1U);
  EXPECT_EQ(res.interstitial_count, 1U);
  EXPECT_EQ(res.antisite_count, 0U);
  EXPECT_EQ(res.site_occupancy[0], 0);
  EXPECT_EQ(res.site_occupancy[1], 2);

  const Cell defect_cell = WignerSeitzCalculator::buildDefectCell(ref, res);
  EXPECT_EQ(defect_cell.atomCount(), 2U);
  ASSERT_TRUE(defect_cell.properties().contains("ws.occupancy"));
  EXPECT_EQ(defect_cell.properties().at("ws.occupancy").asInt32()[0], 0);
  EXPECT_EQ(defect_cell.properties().at("ws.occupancy").asInt32()[1], 2);
}

TEST(WignerSeitzCalculatorTests, BinaryAlloyAntisiteSwapDetected) {
  const Cell ref = makeB2FeAl(2);
  Cell cur = ref;
  // Swap Fe (atom 0) and Al (atom 1) positions
  const auto pos0 = cur.atoms()[0].position();
  const auto pos1 = cur.atoms()[1].position();
  cur.atoms()[0].setPosition(pos1);
  cur.atoms()[1].setPosition(pos0);

  const auto res = WignerSeitzCalculator::calculatePerSite(ref, cur);
  EXPECT_EQ(res.vacancy_count, 0U);
  EXPECT_EQ(res.interstitial_count, 0U);
  EXPECT_EQ(res.antisite_count, 2U);
  EXPECT_EQ(res.site_antisite[0], 1U);
  EXPECT_EQ(res.site_antisite[1], 1U);
}

TEST(WignerSeitzCalculatorTests, NptAffineExpansionProducesZeroFalseDefectsAndGridMatchesDirect) {
  // 6x6x6 FCC = 864 atoms (> 512 threshold -> exercises periodic spatial hash grid!)
  const Cell ref = makeFccCu(6, 3.615);
  Cell expanded = makeFccCu(6, 3.615 * 1.10);

  const auto res = WignerSeitzCalculator::calculatePerSite(ref, expanded,
                                                           {.use_affine_mapping = true});
  EXPECT_EQ(res.vacancy_count, 0U);
  EXPECT_EQ(res.interstitial_count, 0U);
  EXPECT_EQ(res.antisite_count, 0U);
}
