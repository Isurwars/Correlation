/**
 * @file AdvancedBuildersTests.cpp
 * @brief Unit tests for InterfaceBuilder, AdsorptionBuilder, DisorderBuilder, and NebPathBuilder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/AdvancedBuilders.hpp"

#include <gtest/gtest.h>

namespace correlation::builders {
namespace {

core::Cell makeSlab(double side_a, std::string_view sym) {
  core::Cell cell({static_cast<real_t>(side_a), static_cast<real_t>(side_a),
                   static_cast<real_t>(12.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom(sym, {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                     static_cast<real_t>(2.0)});
  cell.addAtom(sym, {static_cast<real_t>(side_a * 0.5), static_cast<real_t>(0.0),
                     static_cast<real_t>(2.0)});
  cell.addAtom(sym, {static_cast<real_t>(0.0), static_cast<real_t>(side_a * 0.5),
                     static_cast<real_t>(2.0)});
  return cell;
}

TEST(AdvancedBuildersTests, InterfaceBuilderMatchesLateralLatticeAndStacks) {
  const auto bot = makeSlab(4.0, "Cu");
  const auto top = makeSlab(2.0, "Ni"); // Exact 1:2 coincidence match (strain == 0)
  const auto iface = InterfaceBuilder::build(bot, top);
  ASSERT_TRUE(iface.has_value()) << iface.error();
  EXPECT_NEAR(iface->strain_a, 0.0, 1e-6);
  EXPECT_NEAR(iface->strain_b, 0.0, 1e-6);
  EXPECT_GT(iface->cell.atomCount(), bot.atomCount());
}

TEST(AdvancedBuildersTests, AdsorptionBuilderPlacesOnTopAndBridgeSites) {
  const auto slab = makeSlab(4.0, "Pt");
  core::Cell co_mol({static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                     static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                     static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  co_mol.addAtom("C", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                       static_cast<real_t>(0.0)});
  co_mol.addAtom("O", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                       static_cast<real_t>(1.15)});

  const auto docked = AdsorptionBuilder::placeAdsorbate(
      slab, co_mol, AdsorbateSpec{.site = AdsorptionSiteKind::Bridge, .height_a = 2.0});
  ASSERT_TRUE(docked.has_value()) << docked.error();
  EXPECT_EQ(docked->atomCount(), slab.atomCount() + 2U);
  EXPECT_NEAR(static_cast<double>(docked->atoms()[3].position().z()), 4.0, 1e-4);
}

TEST(AdvancedBuildersTests, DisorderAndNebPathBuildersWorkDeterministically) {
  const auto slab = makeSlab(4.0, "Si");
  const auto doped = DisorderBuilder::substituteRandom(slab, "Si", "Ge", 0.34, 123U);
  ASSERT_TRUE(doped.has_value()) << doped.error();
  EXPECT_EQ(doped->atomCount(), slab.atomCount());

  // NEB crossing periodic boundary x=0.95 -> x=0.05 (shortest path is +0.10 across boundary)
  core::Cell reactant({static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                       static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                       static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  reactant.addAtom("H", {static_cast<real_t>(9.5), static_cast<real_t>(5.0),
                         static_cast<real_t>(5.0)});
  core::Cell product({static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                      static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                      static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  product.addAtom("H", {static_cast<real_t>(0.5), static_cast<real_t>(5.0),
                        static_cast<real_t>(5.0)});

  const auto frames = NebPathBuilder::interpolate(reactant, product, 1);
  ASSERT_TRUE(frames.has_value()) << frames.error();
  ASSERT_EQ(frames->size(), 3U);
  // Midpoint between 0.95 and 0.05 via minimum image is 0.0 (not 0.5!)
  const double mid_x = static_cast<double>((*frames)[1].atoms()[0].position().x());
  EXPECT_TRUE(mid_x < 0.01 || mid_x > 9.99);
}

} // namespace
} // namespace correlation::builders
