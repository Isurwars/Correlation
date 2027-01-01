/**
 * @file QePhononXsfTests.cpp
 * @brief Unit tests for QE phonon (.freq, .phdos) and XSF 3D volumetric parsers.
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

TEST(QePhononXsfTests, ParsesFreqAndPhdosFiles) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_qe_phonon_test";
  std::filesystem::create_directories(temp_dir);
  {
    std::ofstream out(temp_dir / "si.freq");
    out << " &plot nbnd=   6, nks=   2 /\n"
        << "   0.000000  0.000000  0.000000\n"
        << "   0.000   0.000   0.000  510.000  510.000  510.000\n"
        << "   0.500000  0.000000  0.000000\n"
        << " 140.000 140.000 380.000  410.000  460.000  460.000\n";
  }
  {
    std::ofstream out(temp_dir / "si.phdos");
    out << "# freq(cm-1) dos\n"
        << "   0.0   0.000\n"
        << " 510.0   0.420\n";
  }

  const auto merged = ResultParserFactory::instance().parseDirectory(temp_dir);
  ASSERT_TRUE(merged.has_value()) << merged.error();
  ASSERT_TRUE(merged->phonons.has_value());
  EXPECT_EQ(merged->phonons->qpoints.size(), 2U);
  ASSERT_EQ(merged->phonons->modes_by_qpoint.size(), 2U);
  EXPECT_NEAR(merged->phonons->modes_by_qpoint[0][3].frequency_cm1, 510.0, 1e-6);
  EXPECT_NEAR(merged->phonons->modes_by_qpoint[0][3].frequency_thz, 510.0 / 33.3564095198152, 1e-5);
  EXPECT_EQ(merged->phonons->dos_frequencies_cm1.size(), 2U);

  std::filesystem::remove_all(temp_dir);
}

TEST(QePhononXsfTests, ParsesXsfDatagrid3DAndReordersFortranLayout) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_xsf_test";
  std::filesystem::create_directories(temp_dir);
  const auto xsf_path = temp_dir / "rho.xsf";
  {
    std::ofstream out(xsf_path);
    out << "BEGIN_BLOCK_DATAGRID_3D\n"
        << "  charge_density\n"
        << "  BEGIN_DATAGRID_3D_charge\n"
        << "    2 2 2\n"
        << "    0.0 0.0 0.0\n"
        << "    4.0 0.0 0.0\n"
        << "    0.0 4.0 0.0\n"
        << "    0.0 0.0 4.0\n"
        // Fortran X-fastest: (0,0,0)=1, (1,0,0)=2, (0,1,0)=3, (1,1,0)=4,
        //                    (0,0,1)=5, (1,0,1)=6, (0,1,1)=7, (1,1,1)=8
        << "    1.0 2.0 3.0 4.0\n"
        << "    5.0 6.0 7.0 8.0\n"
        << "  END_DATAGRID_3D\n"
        << "END_BLOCK_DATAGRID_3D\n";
  }

  const auto res = ResultParserFactory::instance().parseFile(xsf_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_EQ(res->grids.size(), 1U);
  const auto &grid = res->grids[0];
  EXPECT_EQ(grid.dims(), (std::array<std::size_t, 3>{2U, 2U, 2U}));
  EXPECT_DOUBLE_EQ(grid.at(0, 0, 0), 1.0);
  EXPECT_DOUBLE_EQ(grid.at(1, 0, 0), 2.0);
  EXPECT_DOUBLE_EQ(grid.at(0, 1, 0), 3.0);
  EXPECT_DOUBLE_EQ(grid.at(0, 0, 1), 5.0);
  EXPECT_DOUBLE_EQ(grid.at(1, 1, 1), 8.0);

  std::filesystem::remove_all(temp_dir);
}

} // namespace
} // namespace correlation::results::parsers
