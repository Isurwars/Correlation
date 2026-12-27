/**
 * @file InputDeckGeneratorsTests.cpp
 * @brief Unit tests for CastepDeckGenerator, LammpsDeckGenerator, and WorkflowDeckGenerator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "readers/FileReader.hpp"

#include <gtest/gtest.h>

#include <filesystem>

namespace correlation::decks {

namespace {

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

TEST(InputDeckGeneratorsTests, CastepBandStructureDeckIncludesKPathAndRoundTripsCell) {
  const core::Cell al_cell = makeFccAl(4.05);
  CastepDeckSpec spec;
  spec.seed_name = "al_bands";
  spec.preset = CastepPreset::BandStructure;
  spec.cutoff_energy_ev = 550.0;

  const auto deck = CastepDeckGenerator::generate(al_cell, spec);
  ASSERT_TRUE(deck.has_value()) << deck.error();
  ASSERT_TRUE(deck->files.contains("al_bands.cell"));
  ASSERT_TRUE(deck->files.contains("al_bands.param"));

  const std::string &cell_txt = deck->files.at("al_bands.cell");
  const std::string &param_txt = deck->files.at("al_bands.param");
  EXPECT_TRUE(cell_txt.contains("%BLOCK LATTICE_CART"));
  EXPECT_TRUE(cell_txt.contains("%BLOCK BS_KPOINT_PATH"));
  EXPECT_TRUE(param_txt.contains("Spectral"));
  EXPECT_TRUE(param_txt.contains("BandStructure"));
  EXPECT_TRUE(param_txt.contains("550.00 eV"));

  // Write to isolated temp directory and verify Correlation's own CellReader parses it back cleanly
  const testing::ScopedTempDir tmp_dir("castep_deck");
  ASSERT_TRUE(deck->writeToDirectory(tmp_dir.path()).has_value());
  const auto parsed = readers::readStructureExpected(tmp_dir.file("al_bands.cell").string());
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  EXPECT_EQ(parsed->atomCount(), 4U);
  EXPECT_NEAR(static_cast<double>(parsed->volume()), static_cast<double>(al_cell.volume()), 1e-2);
}

TEST(InputDeckGeneratorsTests, LammpsMeltQuenchDeckProducesValidScriptAndData) {
  const core::Cell al_cell = makeFccAl(4.05);
  LammpsDeckSpec spec;
  spec.seed_name = "al_quench";
  spec.preset = LammpsPreset::MeltQuench;
  spec.melt_temperature_k = 1800.0;
  spec.temperature_k = 300.0;

  const auto deck = LammpsDeckGenerator::generate(al_cell, spec);
  ASSERT_TRUE(deck.has_value()) << deck.error();
  ASSERT_TRUE(deck->files.contains("in.al_quench"));
  ASSERT_TRUE(deck->files.contains("al_quench.data"));

  const std::string &in_txt = deck->files.at("in.al_quench");
  const std::string &data_txt = deck->files.at("al_quench.data");
  EXPECT_TRUE(in_txt.contains("read_data       al_quench.data"));
  EXPECT_TRUE(in_txt.contains("1800"));
  EXPECT_TRUE(in_txt.contains("300"));
  EXPECT_TRUE(data_txt.contains("4 atoms"));
  EXPECT_TRUE(data_txt.contains("1 atom types"));
  EXPECT_TRUE(data_txt.contains("Masses"));
}

TEST(InputDeckGeneratorsTests, WorkflowDeckGeneratorBuildsEosAndCutoffTrees) {
  const core::Cell al_cell = makeFccAl(4.05);
  CastepDeckSpec base;
  base.seed_name = "al";

  const auto eos_tree = WorkflowDeckGenerator::buildCastepEosTree(al_cell, base, 0.04, 5);
  ASSERT_TRUE(eos_tree.has_value()) << eos_tree.error();
  EXPECT_EQ(eos_tree->files.size(), 10U);
  EXPECT_TRUE(eos_tree->files.contains("eos_00/al.cell"));
  EXPECT_TRUE(eos_tree->files.contains("eos_04/al.param"));

  const auto cut_tree =
      WorkflowDeckGenerator::buildCastepCutoffTree(al_cell, base, {400.0, 500.0, 600.0});
  ASSERT_TRUE(cut_tree.has_value()) << cut_tree.error();
  EXPECT_EQ(cut_tree->files.size(), 6U);
  EXPECT_TRUE(cut_tree->files.contains("encut_400/al.param"));
  EXPECT_TRUE(cut_tree->files.contains("encut_600/al.cell"));
}

} // namespace correlation::decks
