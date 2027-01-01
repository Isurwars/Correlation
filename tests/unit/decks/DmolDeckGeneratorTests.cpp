/**
 * @file DmolDeckGeneratorTests.cpp
 * @brief Unit tests for DmolDeckGenerator (.input, .car, .kpoints).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "decks/DmolDeckGenerator.hpp"

#include <gtest/gtest.h>

namespace correlation::decks {
namespace {

core::Cell makeWaterBox() {
  core::Cell cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("O", {static_cast<real_t>(5.0), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  cell.addAtom("H", {static_cast<real_t>(5.76), static_cast<real_t>(5.59),
                     static_cast<real_t>(5.0)});
  cell.addAtom("H", {static_cast<real_t>(4.24), static_cast<real_t>(5.59),
                     static_cast<real_t>(5.0)});
  return cell;
}

TEST(DmolDeckGeneratorTests, GeneratesInputAndCarWithCosmoAndFixedAtoms) {
  const auto cell = makeWaterBox();
  DftTaskSpec spec;
  spec.seed_name = "h2o_opt";
  spec.task = DftTaskType::Relax;
  spec.dispersion = DispersionCorrection::TS;
  spec.solvation = SolvationModel::ImplicitWater;
  spec.selective_dynamics.movable_flags = {
      {false, false, false}, {true, true, true}, {true, true, true}};

  const auto deck = DmolDeckGenerator::generate(cell, spec);
  ASSERT_TRUE(deck.has_value());
  ASSERT_TRUE(deck->files.contains("h2o_opt.input"));
  ASSERT_TRUE(deck->files.contains("h2o_opt.car"));

  const auto &inp = deck->files.at("h2o_opt.input");
  EXPECT_NE(inp.find("Calculate               optimize"), std::string::npos);
  EXPECT_NE(inp.find("DFT_D                   TS"), std::string::npos);
  EXPECT_NE(inp.find("COSMO                   on"), std::string::npos);
  EXPECT_NE(inp.find("Opt_fixed\n  1  XYZ\nEnd_opt_fixed"), std::string::npos);

  const auto &car = deck->files.at("h2o_opt.car");
  EXPECT_NE(car.find("!BIOSYM archive 3"), std::string::npos);
  EXPECT_NE(car.find("PBC=ON"), std::string::npos);
}

TEST(DmolDeckGeneratorTests, GeneratesKpointsFileForBandStructure) {
  const auto cell = makeWaterBox();
  DftTaskSpec spec;
  spec.seed_name = "h2o_band";
  spec.task = DftTaskType::BandStructure;

  const auto deck = DmolDeckGenerator::generate(cell, spec);
  ASSERT_TRUE(deck.has_value());
  EXPECT_TRUE(deck->files.contains("h2o_band.kpoints"));
  EXPECT_NE(deck->files.at("h2o_band.input").find("Kpoints                 file h2o_band.kpoints"),
            std::string::npos);
}

TEST(DmolDeckGeneratorTests, RejectsInvalidBasisSet) {
  const auto cell = makeWaterBox();
  DftTaskSpec spec;
  spec.dmol.basis_set = "invalid_basis";

  const auto deck = DmolDeckGenerator::generate(cell, spec);
  EXPECT_FALSE(deck.has_value());
}

} // namespace
} // namespace correlation::decks
