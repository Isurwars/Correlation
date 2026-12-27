/**
 * @file VaspParsersAndDecksTests.cpp
 * @brief Unit and scientific-validation tests for VasprunParser, VaspVolumetricReader,
 *        and VaspDeckGenerator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "calculators/electronic/BandGapCalculator.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "readers/FileReader.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <gtest/gtest.h>
#include <string>

namespace correlation::results::parsers {
namespace {

using correlation::testing::ScopedTempDir;

std::filesystem::path findWorkflowFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data/workflows", "../tests/data/workflows",
                           "tests/data/workflows"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data/workflows") / rel;
}

TEST(VaspParsersAndDecksTests, VasprunParserExtractsEnergiesForcesStressAndBandGap) {
  const auto path = findWorkflowFixture("vasp/vasprun.xml");
  ASSERT_TRUE(std::filesystem::exists(path)) << "Missing fixture: " << path;

  const auto parsed = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();

  EXPECT_EQ(parsed->origin, CodeOrigin::VASP);
  EXPECT_TRUE(parsed->converged);
  ASSERT_TRUE(parsed->total_energy_ev.has_value());
  EXPECT_NEAR(parsed->total_energy_ev.value(), -10.84251, 1e-5);
  ASSERT_TRUE(parsed->fermi_energy_ev.has_value());
  EXPECT_NEAR(parsed->fermi_energy_ev.value(), 5.62, 1e-6);
  ASSERT_TRUE(parsed->stress.has_value());
  EXPECT_NEAR(parsed->stress->gpa[0][0], 1.25, 1e-6);
  EXPECT_NEAR(parsed->stress->gpa[2][2], 1.25, 1e-6);
  ASSERT_EQ(parsed->forces_ev_a.size(), 2U);

  ASSERT_TRUE(parsed->bands.has_value());
  const auto gap = calculators::electronic::BandGapCalculator::calculate(parsed->bands.value());
  ASSERT_TRUE(gap.has_value()) << gap.error();
  EXPECT_FALSE(gap->is_metal);
  EXPECT_FALSE(gap->is_direct);
  EXPECT_NEAR(gap->band_gap_ev, 1.08, 1e-4);
}

TEST(VaspParsersAndDecksTests, VaspVolumetricReaderNormalizesChgcarAndPreservesLocpot) {
  // 2x2x2 grid in a 4x4x4 A^3 cell (V = 64 A^3). Constant CHGCAR value 8.0 => integral == 8.0 e.
  const std::string chgcar = "Si test\n"
                             "1.0\n"
                             "4.0 0.0 0.0\n"
                             "0.0 4.0 0.0\n"
                             "0.0 0.0 4.0\n"
                             "Si\n"
                             "1\n"
                             "Direct\n"
                             "0.0 0.0 0.0\n"
                             "\n"
                             "2 2 2\n"
                             "8.0 8.0 8.0 8.0 8.0 8.0 8.0 8.0\n";

  const ScopedTempDir tmp("vasp_volumetric");
  const auto chg_path = tmp.writeFile("CHGCAR", chgcar);
  const auto chg_res = ResultParserFactory::instance().parseFile(chg_path);
  ASSERT_TRUE(chg_res.has_value()) << chg_res.error();
  ASSERT_EQ(chg_res->grids.size(), 1U);
  EXPECT_NEAR(chg_res->grids.front().integrate(), 8.0, 1e-9);
  EXPECT_EQ(chg_res->grids.front().units(), "e/A^3");

  const auto loc_path = tmp.writeFile("LOCPOT", chgcar);
  const auto loc_res = ResultParserFactory::instance().parseFile(loc_path);
  ASSERT_TRUE(loc_res.has_value()) << loc_res.error();
  ASSERT_EQ(loc_res->grids.size(), 1U);
  EXPECT_NEAR(loc_res->grids.front().at(0, 0, 0), 8.0, 1e-9);
  EXPECT_EQ(loc_res->grids.front().units(), "eV");
}

TEST(VaspParsersAndDecksTests, VaspDeckGeneratorProducesPoscarIncarKpointsAndPotcarSpec) {
  core::Cell cell({static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});

  decks::VaspDeckSpec bs_spec;
  bs_spec.preset = decks::VaspPreset::BandStructure;
  const auto bs_deck = decks::VaspDeckGenerator::generate(cell, bs_spec);
  ASSERT_TRUE(bs_deck.has_value()) << bs_deck.error();
  EXPECT_TRUE(bs_deck->files.contains("POSCAR"));
  EXPECT_TRUE(bs_deck->files.contains("INCAR"));
  EXPECT_TRUE(bs_deck->files.contains("KPOINTS"));
  EXPECT_TRUE(bs_deck->files.contains("POTCAR.spec"));
  EXPECT_NE(bs_deck->files.at("KPOINTS").find("Line-mode"), std::string::npos);
  EXPECT_NE(bs_deck->files.at("INCAR").find("ICHARG = 11"), std::string::npos);
  EXPECT_NE(bs_deck->files.at("POTCAR.spec").find("1: Si"), std::string::npos);

  // Round-trip generated POSCAR back through Correlation's reader
  const ScopedTempDir deck_tmp("vasp_deck_roundtrip");
  ASSERT_TRUE(bs_deck->writeToDirectory(deck_tmp.path()).has_value());
  const auto parsed_poscar =
      readers::readStructureExpected(deck_tmp.file("POSCAR").string(), readers::FileType::Vasp);
  ASSERT_TRUE(parsed_poscar.has_value()) << parsed_poscar.error();
  EXPECT_EQ(parsed_poscar->atomCount(), 1U);
  EXPECT_NEAR(static_cast<double>(parsed_poscar->volume()), static_cast<double>(cell.volume()),
              1e-2);

  decks::VaspDeckSpec md_spec;
  md_spec.preset = decks::VaspPreset::AIMD;
  md_spec.md_temperature_k = 600.0;
  const auto md_deck = decks::VaspDeckGenerator::generate(cell, md_spec);
  ASSERT_TRUE(md_deck.has_value()) << md_deck.error();
  EXPECT_NE(md_deck->files.at("KPOINTS").find("Gamma"), std::string::npos);
  EXPECT_NE(md_deck->files.at("INCAR").find("TEBEG  = 600"), std::string::npos);
}

} // namespace
} // namespace correlation::results::parsers
