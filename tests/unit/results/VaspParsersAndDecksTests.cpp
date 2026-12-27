/**
 * @file VaspParsersAndDecksTests.cpp
 * @brief Unit and scientific-validation tests for VasprunParser, VaspVolumetricReader,
 *        and VaspDeckGenerator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/BandGapCalculator.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>

namespace correlation::results::parsers {
namespace {

std::filesystem::path writeTempFile(const std::string &name, const std::string &content) {
  const auto dir = std::filesystem::temp_directory_path() / "correlation_vasp_tests";
  std::filesystem::create_directories(dir);
  const auto path = dir / name;
  std::ofstream ofs(path);
  ofs << content;
  return path;
}

TEST(VaspParsersAndDecksTests, VasprunParserExtractsEnergiesForcesStressAndBandGap) {
  const std::string xml = R"(<?xml version="1.0" encoding="ISO-8859-1"?>
<modeling>
 <kpoints>
  <varray name="kpointlist" >
   <v> 0.00000000 0.00000000 0.00000000 </v>
   <v> 0.50000000 0.00000000 0.00000000 </v>
  </varray>
  <varray name="weights" >
   <v> 0.50000000 </v>
   <v> 0.50000000 </v>
  </varray>
 </kpoints>
 <calculation>
  <varray name="forces" >
   <v> 0.00000000 0.00000000 0.03000000 </v>
   <v> 0.00000000 0.00000000 -0.04000000 </v>
  </varray>
  <varray name="stress" >
   <v> 10.00000000 0.00000000 0.00000000 </v>
   <v> 0.00000000 20.00000000 0.00000000 </v>
   <v> 0.00000000 0.00000000 30.00000000 </v>
  </varray>
  <energy>
   <i name="e_fr_energy"> -10.84250000 </i>
   <i name="e_0_energy"> -10.84250000 </i>
  </energy>
  <dos>
   <i name="efermi"> 5.50000000 </i>
  </dos>
  <eigenvalues>
   <array>
    <set>
     <set comment="spin 1">
      <set comment="kpoint 1">
       <r> 5.0000 1.0000 </r>
       <r> 6.5000 0.0000 </r>
      </set>
      <set comment="kpoint 2">
       <r> 4.8000 1.0000 </r>
       <r> 6.1200 0.0000 </r>
      </set>
     </set>
    </set>
   </array>
  </eigenvalues>
 </calculation>
</modeling>
)";

  const auto path = writeTempFile("vasprun.xml", xml);
  const auto parsed = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();

  EXPECT_EQ(parsed->origin, CodeOrigin::VASP);
  EXPECT_TRUE(parsed->converged);
  ASSERT_TRUE(parsed->total_energy_ev.has_value());
  EXPECT_NEAR(parsed->total_energy_ev.value(), -10.8425, 1e-6);
  ASSERT_TRUE(parsed->fermi_energy_ev.has_value());
  EXPECT_NEAR(parsed->fermi_energy_ev.value(), 5.5, 1e-6);
  ASSERT_TRUE(parsed->stress.has_value());
  EXPECT_NEAR(parsed->stress->gpa[0][0], 1.0, 1e-6);
  EXPECT_NEAR(parsed->stress->gpa[2][2], 3.0, 1e-6);
  ASSERT_EQ(parsed->forces_ev_a.size(), 2U);

  ASSERT_TRUE(parsed->bands.has_value());
  const auto gap = calculators::electronic::BandGapCalculator::calculate(parsed->bands.value());
  ASSERT_TRUE(gap.has_value()) << gap.error();
  EXPECT_FALSE(gap->is_metal);
  EXPECT_FALSE(gap->is_direct);
  EXPECT_NEAR(gap->band_gap_ev, 1.12, 1e-6);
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

  const auto chg_path = writeTempFile("CHGCAR", chgcar);
  const auto chg_res = ResultParserFactory::instance().parseFile(chg_path);
  ASSERT_TRUE(chg_res.has_value()) << chg_res.error();
  ASSERT_EQ(chg_res->grids.size(), 1U);
  EXPECT_NEAR(chg_res->grids.front().integrate(), 8.0, 1e-9);
  EXPECT_EQ(chg_res->grids.front().units(), "e/A^3");

  const auto loc_path = writeTempFile("LOCPOT", chgcar);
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
