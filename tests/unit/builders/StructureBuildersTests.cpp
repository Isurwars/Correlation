/**
 * @file StructureBuildersTests.cpp
 * @brief Unit tests for SupercellBuilder, SlabBuilder, DefectBuilder, AmorphousBuilder,
 *        and StrainSeriesBuilder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/StructureBuilders.hpp"

#include <gtest/gtest.h>

#include <cmath>

namespace correlation::builders {

namespace {

core::Cell makeSimpleCubicSi(double lattice_a = 3.0) {
  core::Cell cell({static_cast<real_t>(lattice_a), static_cast<real_t>(lattice_a),
                   static_cast<real_t>(lattice_a), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                      static_cast<real_t>(0.0)});
  return cell;
}

core::Cell makeFccAl(double lattice_a = 4.05) {
  core::Cell cell({static_cast<real_t>(lattice_a), static_cast<real_t>(lattice_a),
                   static_cast<real_t>(lattice_a), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr std::array<std::array<double, 3>, 4> FRACS{{
      {0.0, 0.0, 0.0},
      {0.0, 0.5, 0.5},
      {0.5, 0.0, 0.5},
      {0.5, 0.5, 0.0},
  }};
  for (const auto &frac : FRACS) {
    cell.addAtom("Al", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(frac[0]),
                                                 static_cast<real_t>(frac[1]),
                                                 static_cast<real_t>(frac[2])});
  }
  return cell;
}

} // namespace

TEST(StructureBuildersTests, SupercellMatrixScalesVolumeAndAtomCount) {
  const core::Cell unit = makeSimpleCubicSi(3.0);
  // 45-degree rotated sqrt(2) x sqrt(2) x 2 supercell (det = 4)
  const std::array<std::array<int, 3>, 3> mat{{
      {1, 1, 0},
      {-1, 1, 0},
      {0, 0, 2},
  }};

  const auto super_res = SupercellBuilder::build(unit, mat);
  ASSERT_TRUE(super_res.has_value()) << super_res.error();
  EXPECT_EQ(super_res->atomCount(), 4U);
  EXPECT_NEAR(static_cast<double>(super_res->volume()), 4.0 * static_cast<double>(unit.volume()),
              1e-3);
}

TEST(StructureBuildersTests, SlabBuilderAddsVacuumAndPreservesStoichiometry) {
  const core::Cell bulk = makeFccAl(4.0);
  SlabSpec spec;
  spec.miller = {0, 0, 1};
  spec.layers = 3;
  spec.vacuum_a = 12.0;
  spec.center_slab = true;

  const auto slab = SlabBuilder::build(bulk, spec);
  ASSERT_TRUE(slab.has_value()) << slab.error();
  EXPECT_EQ(slab->atomCount(), 12U);
  // c = 3 * 4.0 + 12.0 = 24.0 A
  EXPECT_NEAR(static_cast<double>(slab->latticeParameters()[2]), 24.0, 1e-3);
}

TEST(StructureBuildersTests, DefectBuilderCreatesVacancySubstitutionAndInterstitial) {
  const core::Cell bulk = makeFccAl(4.0);

  const auto vac = DefectBuilder::createVacancy(bulk, 0);
  ASSERT_TRUE(vac.has_value()) << vac.error();
  EXPECT_EQ(vac->atomCount(), 3U);

  const auto sub = DefectBuilder::substituteAtom(bulk, 1, "Cu");
  ASSERT_TRUE(sub.has_value()) << sub.error();
  EXPECT_EQ(sub->atomCount(), 4U);
  EXPECT_EQ(sub->atoms()[1].element().symbol, "Cu");

  const auto inter = DefectBuilder::insertOptimalInterstitial(makeSimpleCubicSi(4.0), "O", 8);
  ASSERT_TRUE(inter.has_value()) << inter.error();
  EXPECT_EQ(inter->atomCount(), 2U);
  // Optimal void in simple cubic (atom at 0,0,0) is body center (0.5, 0.5, 0.5) => (2, 2, 2) A
  EXPECT_NEAR(static_cast<double>(inter->atoms()[1].position().x()), 2.0, 1e-4);
  EXPECT_NEAR(static_cast<double>(inter->atoms()[1].position().y()), 2.0, 1e-4);
  EXPECT_NEAR(static_cast<double>(inter->atoms()[1].position().z()), 2.0, 1e-4);
}

TEST(StructureBuildersTests, AmorphousBuilderMatchesDensityAndMinDistance) {
  AmorphousSpec spec;
  spec.composition = {{"Si", 16}, {"O", 32}};
  spec.target_density_g_cm3 = 2.2;
  spec.min_distance_a = 1.4;
  spec.seed = 12345;

  const auto glass = AmorphousBuilder::build(spec);
  ASSERT_TRUE(glass.has_value()) << glass.error();
  EXPECT_EQ(glass->atomCount(), 48U);

  for (size_t idx_i = 0; idx_i < glass->atomCount(); ++idx_i) {
    for (size_t idx_j = idx_i + 1; idx_j < glass->atomCount(); ++idx_j) {
      const auto diff =
          glass->minimumImage(glass->atoms()[idx_i].position() - glass->atoms()[idx_j].position());
      EXPECT_GE(static_cast<double>(math::norm(diff)), 1.4 - 1e-4);
    }
  }
}

TEST(StructureBuildersTests, StrainSeriesScalesVolumeCubically) {
  const core::Cell bulk = makeSimpleCubicSi(4.0);
  const auto series = StrainSeriesBuilder::buildEosSeries(bulk, 0.05, 5);
  ASSERT_TRUE(series.has_value()) << series.error();
  ASSERT_EQ(series->size(), 5U);
  EXPECT_NEAR((*series)[0].first, -0.05, 1e-12);
  EXPECT_NEAR((*series)[2].first, 0.0, 1e-12);
  EXPECT_NEAR((*series)[4].first, 0.05, 1e-12);
  EXPECT_NEAR(static_cast<double>((*series)[4].second.volume()),
              static_cast<double>(bulk.volume()) * std::pow(1.05, 3.0), 1e-2);
}

} // namespace correlation::builders
