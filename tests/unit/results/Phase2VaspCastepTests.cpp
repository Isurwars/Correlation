/**
 * @file Phase2VaspCastepTests.cpp
 * @brief Unit tests for Phase 2 VASP/CASTEP parsers, POTCAR assembler, HSE06 KPOINTS, and batch
 * trees.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/InputDeckGenerators.hpp"
#include "decks/PotcarAssembler.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <vector>

namespace correlation::results::parsers {
namespace {

void writeFortranRecord(std::ofstream &out, const char *data, std::uint32_t byte_len) {
  out.write(reinterpret_cast<const char *>(&byte_len), sizeof(byte_len));
  out.write(data, static_cast<std::streamsize>(byte_len));
  out.write(reinterpret_cast<const char *>(&byte_len), sizeof(byte_len));
}

[[nodiscard]] core::Cell makeCubicSiCell() {
  core::Cell cell({5.43F, 5.43F, 5.43F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {0.0F, 0.0F, 0.0F});
  cell.addAtom("Si", {1.3575F, 1.3575F, 1.3575F});
  return cell;
}

TEST(Phase2VaspCastepTests, VaspEigenvalParserReadsSpinPolarizedBands) {
  const auto tmp_path = std::filesystem::temp_directory_path() / "test_phase2_EIGENVAL";
  {
    std::ofstream out(tmp_path);
    out << "    2    2    1    2\n"
        << "  0.1000000E+02  0.5430000E-09  0.5430000E-09  0.5430000E-09  0.5000000E-15\n"
        << "  1.000000000000000E-004\n"
        << "  CAR\n"
        << "  Silicon test\n"
        << "     8     2     3\n\n"
        << "  0.0000000E+00  0.0000000E+00  0.0000000E+00  0.5000000E+00\n"
        << "   1      -5.100000      -4.900000   1.000000   1.000000\n"
        << "   2       0.200000       0.400000   1.000000   1.000000\n"
        << "   3       2.500000       2.700000   0.000000   0.000000\n\n"
        << "  0.5000000E+00  0.0000000E+00  0.0000000E+00  0.5000000E+00\n"
        << "   1      -4.200000      -4.000000   1.000000   1.000000\n"
        << "   2       0.500000       0.700000   1.000000   1.000000\n"
        << "   3       1.800000       2.000000   0.000000   0.000000\n";
  }

  const auto parsed = ResultParserFactory::instance().parseFile(tmp_path);
  std::filesystem::remove(tmp_path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_TRUE(parsed->bands.has_value());
  EXPECT_EQ(parsed->bands->num_spins, 2);
  EXPECT_EQ(parsed->bands->num_kpoints, 2);
  EXPECT_EQ(parsed->bands->num_bands, 3);
  EXPECT_NEAR(parsed->bands->eigenvalue(0, 0, 0), -5.1, 1e-6);
  EXPECT_NEAR(parsed->bands->eigenvalue(1, 1, 2), 2.0, 1e-6);
}

TEST(Phase2VaspCastepTests, CastepCstEspConvertsHartreeToEvAndOmeBinParses) {
  const auto esp_path = std::filesystem::temp_directory_path() / "test_phase2.cst_esp";
  {
    std::ofstream out(esp_path);
    out << "BEGIN header\n"
        << "  5.0 0.0 0.0\n"
        << "  0.0 5.0 0.0\n"
        << "  0.0 0.0 5.0\n"
        << "  2 2 2 ! fine FFT grid\n"
        << "END header\n"
        << "  1 1 1  0.5\n"
        << "  2 2 2  1.0\n";
  }
  const auto esp_res = ResultParserFactory::instance().parseFile(esp_path);
  std::filesystem::remove(esp_path);
  ASSERT_TRUE(esp_res.has_value()) << esp_res.error();
  ASSERT_EQ(esp_res->grids.size(), 1U);
  EXPECT_EQ(esp_res->grids.front().units(), "eV");
  EXPECT_NEAR(esp_res->grids.front().at(1U, 1U, 1U), 27.211386245988, 1e-5);

  const auto ome_path = std::filesystem::temp_directory_path() / "test_phase2.ome_bin";
  {
    std::ofstream out(ome_path, std::ios::binary);
    const double version = 1.0;
    writeFortranRecord(out, reinterpret_cast<const char *>(&version), sizeof(version));
    const std::vector<double> matrix_elems(12U, 0.25); // 6 complex doubles
    writeFortranRecord(out, reinterpret_cast<const char *>(matrix_elems.data()),
                       static_cast<std::uint32_t>(matrix_elems.size() * sizeof(double)));
  }
  const auto ome_res = ResultParserFactory::instance().parseFile(ome_path);
  std::filesystem::remove(ome_path);
  ASSERT_TRUE(ome_res.has_value()) << ome_res.error();
  EXPECT_EQ(ome_res->metadata.at("ome_bin_records"), "2");
  EXPECT_EQ(ome_res->metadata.at("ome_bin_complex_elements"), "6");
}

TEST(Phase2VaspCastepTests, PotcarAssemblerSelectsRecommendedVariantsAndEnmax) {
  const auto root = std::filesystem::temp_directory_path() / "corr_mock_vasp_pp";
  std::filesystem::create_directories(root / "Si");
  std::filesystem::create_directories(root / "Fe_pv");
  std::filesystem::create_directories(root / "Fe");
  {
    std::ofstream out(root / "Si" / "POTCAR");
    out << "PAW_PBE Si 05Jan2001\n   ENMAX  =  245.345;\nEnd of Dataset\n";
  }
  {
    std::ofstream out(root / "Fe_pv" / "POTCAR");
    out << "PAW_PBE Fe_pv 06Sep2000\n   ENMAX  =  293.238;\nEnd of Dataset\n";
  }
  {
    std::ofstream out(root / "Fe" / "POTCAR");
    out << "PAW_PBE Fe 06Sep2000\n   ENMAX  =  267.882;\nEnd of Dataset\n";
  }

  const std::vector<std::string> species = {"Si", "Fe"};
  const auto rec =
      decks::PotcarAssembler::assemble(species, root, decks::PotcarProfile::Recommended);
  ASSERT_TRUE(rec.has_value()) << rec.error();
  ASSERT_EQ(rec->resolved_dirs.size(), 2U);
  EXPECT_EQ(rec->resolved_dirs[0], "Si");
  EXPECT_EQ(rec->resolved_dirs[1], "Fe_pv");
  EXPECT_NEAR(rec->max_enmax_ev, 293.238, 1e-3);

  const auto std_res =
      decks::PotcarAssembler::assemble(species, root, decks::PotcarProfile::Standard);
  ASSERT_TRUE(std_res.has_value()) << std_res.error();
  EXPECT_EQ(std_res->resolved_dirs[1], "Fe");
  std::filesystem::remove_all(root);
}

TEST(Phase2VaspCastepTests, Hse06KpointsAndVaspBatchTreesGenerateExpectedFiles) {
  const auto cell = makeCubicSiCell();
  const auto hse = decks::VaspDeckGenerator::generateHse06Kpoints(cell, 0.1, 5);
  ASSERT_TRUE(hse.has_value()) << hse.error();
  EXPECT_NE(hse->find("Reciprocal"), std::string::npos);
  EXPECT_NE(hse->find("0.00000000"), std::string::npos);

  const auto eos_tree = decks::WorkflowDeckGenerator::buildVaspEosTree(cell, {}, 0.03, 5);
  ASSERT_TRUE(eos_tree.has_value()) << eos_tree.error();
  EXPECT_TRUE(eos_tree->files.contains("eos_00/POSCAR"));
  EXPECT_TRUE(eos_tree->files.contains("eos_04/INCAR"));

  const auto cut_tree =
      decks::WorkflowDeckGenerator::buildVaspCutoffTree(cell, {}, {400.0, 500.0, 600.0});
  ASSERT_TRUE(cut_tree.has_value()) << cut_tree.error();
  EXPECT_TRUE(cut_tree->files.contains("encut_400/INCAR"));
  EXPECT_TRUE(cut_tree->files.contains("encut_600/KPOINTS"));
}

} // namespace
} // namespace correlation::results::parsers
