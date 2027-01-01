/**
 * @file QeDeckGeneratorTests.cpp
 * @brief Unit tests for QeInputWriter and QeDeckGenerator across tasks and physics options.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "decks/QeDeckGenerator.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <sstream>

namespace correlation::decks {
namespace {

core::Cell makeSiCell() {
  core::Cell cell({static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(1.3575), static_cast<real_t>(1.3575),
                static_cast<real_t>(1.3575)});
  return cell;
}

TEST(QeInputWriterTests, RegisteredInFactoryAndWritesValidPwi) {
  auto *writer = writers::structure::StructureWriterFactory::instance().getWriterForExtension("pwi");
  ASSERT_NE(writer, nullptr);

  const auto out_path = std::filesystem::temp_directory_path() / "corr_test_si.pwi";
  writer->write(out_path.string(), makeSiCell());

  std::ifstream input(out_path);
  std::ostringstream buf;
  buf << input.rdbuf();
  const std::string content = buf.str();
  EXPECT_NE(content.find("&CONTROL"), std::string::npos);
  EXPECT_NE(content.find("CELL_PARAMETERS {angstrom}"), std::string::npos);
  EXPECT_NE(content.find("ATOMIC_POSITIONS {crystal}"), std::string::npos);
  EXPECT_NE(content.find("Si.pbe-n-rrkjus_psl.1.0.0.UPF"), std::string::npos);

  std::filesystem::remove(out_path);
}

TEST(QeDeckGeneratorTests, GeneratesBandStructureAndDosDecks) {
  const auto cell = makeSiCell();

  DftTaskSpec band_spec;
  band_spec.seed_name = "si_band";
  band_spec.task = DftTaskType::BandStructure;
  const auto band_deck = QeDeckGenerator::generate(cell, band_spec);
  ASSERT_TRUE(band_deck.has_value());
  EXPECT_TRUE(band_deck->files.contains("si_band.scf.in"));
  EXPECT_TRUE(band_deck->files.contains("si_band.bands.in"));
  EXPECT_TRUE(band_deck->files.contains("si_band.bandsx.in"));
  EXPECT_NE(band_deck->files.at("si_band.bands.in").find("K_POINTS {crystal_b}"),
            std::string::npos);

  DftTaskSpec dos_spec;
  dos_spec.seed_name = "si_dos";
  dos_spec.task = DftTaskType::Dos;
  const auto dos_deck = QeDeckGenerator::generate(cell, dos_spec);
  ASSERT_TRUE(dos_deck.has_value());
  EXPECT_TRUE(dos_deck->files.contains("si_dos.nscf.in"));
  EXPECT_TRUE(dos_deck->files.contains("si_dos.dos.in"));
  EXPECT_TRUE(dos_deck->files.contains("si_dos.projwfc.in"));
}

TEST(QeDeckGeneratorTests, EmitsHubbardDispersionSpinAndSelectiveDynamics) {
  const auto cell = makeSiCell();
  DftTaskSpec spec;
  spec.seed_name = "si_adv";
  spec.task = DftTaskType::Relax;
  spec.dispersion = DispersionCorrection::D3BJ;
  spec.spin = SpinMode::Collinear;
  spec.initial_magmoms["Si"] = 0.2;
  spec.hubbard_u.push_back(HubbardUSpec{.species = "Si", .angular_momentum_l = 1, .u_ev = 2.5});
  spec.selective_dynamics.movable_flags = {{false, false, false}, {true, true, true}};

  const auto deck = QeDeckGenerator::generate(cell, spec);
  ASSERT_TRUE(deck.has_value());
  const auto &pw_in = deck->files.at("si_adv.pw.in");
  EXPECT_NE(pw_in.find("vdw_corr = 'grimme-d3'"), std::string::npos);
  EXPECT_NE(pw_in.find("nspin = 2"), std::string::npos);
  EXPECT_NE(pw_in.find("HUBBARD {ortho-atomic}"), std::string::npos);
  EXPECT_NE(pw_in.find("U Si-3p 2.500"), std::string::npos);
  EXPECT_NE(pw_in.find(" 0 0 0\n"), std::string::npos);
  EXPECT_NE(pw_in.find(" 1 1 1\n"), std::string::npos);
}

TEST(QeDeckGeneratorTests, GeneratesPhononCompanionFiles) {
  const auto cell = makeSiCell();
  DftTaskSpec spec;
  spec.seed_name = "si_ph";
  spec.task = DftTaskType::Phonon;
  const auto deck = QeDeckGenerator::generate(cell, spec);
  ASSERT_TRUE(deck.has_value());
  EXPECT_TRUE(deck->files.contains("si_ph.scf.in"));
  EXPECT_TRUE(deck->files.contains("si_ph.ph.in"));
  EXPECT_TRUE(deck->files.contains("si_ph.q2r.in"));
  EXPECT_TRUE(deck->files.contains("si_ph.matdyn.in"));
}

} // namespace
} // namespace correlation::decks
