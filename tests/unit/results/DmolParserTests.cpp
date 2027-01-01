/**
 * @file DmolParserTests.cpp
 * @brief Unit tests for DMol3 .outmol, .dos, .band, and .grd parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>

namespace correlation::results::parsers {
namespace {

TEST(DmolParserTests, ParsesOutmolOptChargesFrequenciesAndCosmo) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_dmol_outmol_test";
  std::filesystem::create_directories(temp_dir);
  const auto outmol_path = temp_dir / "h2o.outmol";
  {
    std::ofstream out(outmol_path);
    out << "opt==    1   -76.4100000   -0.002000   0.015000\n"
        << "opt==    2   -76.4125000   -0.000010   0.000200\n"
        << "Fermi Energy: -0.25000 Ha\n"
        << "Total energy + COSMO   -76.425000 Ha\n"
        << "Mulliken atomic charges:\n"
        << "  1  O  -0.640\n"
        << "  2  H   0.320\n"
        << "  3  H   0.320\n\n"
        << "Hirshfeld atomic charges:\n"
        << "  1  O  -0.310\n"
        << "  2  H   0.155\n"
        << "  3  H   0.155\n\n"
        << "vibrational frequencies, intensities\n"
        << "  1  1595.40   72.30\n"
        << "  2  3657.10    5.10\n"
        << "  3  3756.20   44.80\n\n"
        << "Message: DMol3 job finished successfully\n";
  }

  const auto res = ResultParserFactory::instance().parseFile(outmol_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->origin, CodeOrigin::DMol3);
  EXPECT_TRUE(res->converged);
  EXPECT_EQ(res->ionic_history.size(), 2U);
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_NEAR(*res->total_energy_ev, -76.4125 * 27.211386245988, 1e-4);
  EXPECT_EQ(res->mulliken_charges.size(), 3U);
  EXPECT_EQ(res->hirshfeld_charges.size(), 3U);
  ASSERT_TRUE(res->phonons.has_value());
  ASSERT_EQ(res->phonons->modes_by_qpoint[0].size(), 3U);
  EXPECT_NEAR(res->phonons->modes_by_qpoint[0][0].frequency_cm1, 1595.40, 1e-4);
  EXPECT_TRUE(res->metadata.contains("cosmo_energy_ev"));

  std::filesystem::remove_all(temp_dir);
}

TEST(DmolParserTests, ParsesDosBandAndGrdVolumetricInDirectory) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_dmol_dir_test";
  std::filesystem::create_directories(temp_dir);
  {
    std::ofstream out(temp_dir / "h2o.dos");
    out << "# E(eV) DOS\n"
        << "-2.0  0.5\n"
        << " 0.0  1.4\n";
  }
  {
    std::ofstream out(temp_dir / "h2o.band");
    out << "# k  b1  b2\n"
        << "0.0  -0.40  0.10\n"
        << "0.5  -0.35  0.15\n";
  }
  {
    std::ofstream out(temp_dir / "h2o_density.grd");
    out << "DMol3 electron density\n"
        << "(1p,e12.5)\n"
        << "5.0 5.0 5.0 90.0 90.0 90.0\n"
        << "1 1 1\n"
        << "1 0 1 0 1 0 1\n"
        << "1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0\n";
  }

  const auto merged = ResultParserFactory::instance().parseDirectory(temp_dir);
  ASSERT_TRUE(merged.has_value()) << merged.error();
  EXPECT_EQ(merged->origin, CodeOrigin::DMol3);
  ASSERT_TRUE(merged->dos.has_value());
  EXPECT_EQ(merged->dos->energies_ev.size(), 2U);
  ASSERT_TRUE(merged->bands.has_value());
  EXPECT_EQ(merged->bands->num_kpoints, 2);
  EXPECT_EQ(merged->bands->num_bands, 2);
  ASSERT_EQ(merged->grids.size(), 1U);
  EXPECT_DOUBLE_EQ(merged->grids[0].at(1, 0, 0), 2.0);
  EXPECT_DOUBLE_EQ(merged->grids[0].at(0, 0, 1), 5.0);

  std::filesystem::remove_all(temp_dir);
}

} // namespace
} // namespace correlation::results::parsers
