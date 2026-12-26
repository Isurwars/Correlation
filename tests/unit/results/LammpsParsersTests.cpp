/**
 * @file LammpsParsersTests.cpp
 * @brief Unit tests for LammpsLogParser (multi-run tabular & multi thermo styles)
 *        and LammpsFixAveParser (fix ave/time and fix ave/chunk outputs).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/ResultParserFactory.hpp"

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>

namespace correlation::results::parsers {

TEST(LammpsParsersTests, ParsesMultiRunTabularLammpsLog) {
  const auto tmp_path = std::filesystem::temp_directory_path() / "log.lammps";
  {
    std::ofstream out(tmp_path);
    out << "LAMMPS (29 Aug 2024 - Update 1)\n"
        << "units metal\n"
        << "Per MPI rank memory allocation (min/avg/max) = 4.2 | 4.2 | 4.2 Mbytes\n"
        << "Step Temp PotEng TotEng Press Volume\n"
        << "       0          300   -1000.5   -980.2    1.2   500.0\n"
        << "     100          305   -1001.0   -980.4   -0.5   501.2\n"
        << "Loop time of 0.42 on 8 procs for 100 steps\n"
        << "\n"
        << "Step Temp TotEng Density\n"
        << "     100          305   -980.4   2.32\n"
        << "     200          298   -981.1   2.33\n"
        << "     300          301   -981.5   2.33\n"
        << "Loop time of 0.85 on 8 procs for 200 steps\n";
  }

  const auto res = ResultParserFactory::instance().parseFile(tmp_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->origin, CodeOrigin::LAMMPS);
  EXPECT_TRUE(res->converged);
  EXPECT_NE(res->code_version.find("29 Aug 2024"), std::string::npos);
  EXPECT_EQ(res->metadata.at("lammps_units"), "metal");
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_DOUBLE_EQ(res->total_energy_ev.value(), -981.5);

  ASSERT_EQ(res->thermo_runs.size(), 2U);
  EXPECT_EQ(res->thermo_runs[0].rowCount(), 2U);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Temp")[1], 305.0);
  EXPECT_EQ(res->thermo_runs[1].rowCount(), 3U);
  EXPECT_DOUBLE_EQ(res->thermo_runs[1].columns.at("Density")[2], 2.33);

  std::filesystem::remove(tmp_path);
}

TEST(LammpsParsersTests, ParsesMultiStyleLammpsLog) {
  const auto tmp_path = std::filesystem::temp_directory_path() / "multi_style.log";
  {
    std::ofstream out(tmp_path);
    out << "LAMMPS (29 Aug 2024)\n"
        << "------------ Step        0 ----- CPU =      0.0000 (sec) ------------\n"
        << "TotEng   =     -512.2500 KinEng   =       12.2500 Temp     =      300.0000\n"
        << "PotEng   =     -524.5000 Press    =        0.1500 Volume   =      400.0000\n"
        << "------------ Step       50 ----- CPU =      0.1200 (sec) ------------\n"
        << "TotEng   =     -513.0000 KinEng   =       12.0000 Temp     =      295.0000\n"
        << "PotEng   =     -525.0000 Press    =       -0.0500 Volume   =      401.0000\n"
        << "Loop time of 0.12 on 4 procs for 50 steps\n";
  }

  const auto res = ResultParserFactory::instance().parseFile(tmp_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_EQ(res->thermo_runs.size(), 1U);
  EXPECT_EQ(res->thermo_runs[0].rowCount(), 2U);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Step")[1], 50.0);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Temp")[1], 295.0);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("TotEng")[0], -512.25);

  std::filesystem::remove(tmp_path);
}

TEST(LammpsParsersTests, ParsesFixAveTimeAndFixAveChunk) {
  const auto ave_path = std::filesystem::temp_directory_path() / "thermo_avg.ave";
  {
    std::ofstream out(ave_path);
    out << "# Time-averaged data for fix 1\n"
        << "# TimeStep v_temp c_press\n"
        << "1000 300.5 0.12\n"
        << "2000 299.8 -0.04\n";
  }

  const auto ave_res = ResultParserFactory::instance().parseFile(ave_path);
  ASSERT_TRUE(ave_res.has_value()) << ave_res.error();
  ASSERT_EQ(ave_res->thermo_runs.size(), 1U);
  EXPECT_EQ(ave_res->thermo_runs[0].rowCount(), 2U);
  EXPECT_DOUBLE_EQ(ave_res->thermo_runs[0].columns.at("v_temp")[0], 300.5);
  EXPECT_DOUBLE_EQ(ave_res->thermo_runs[0].columns.at("c_press")[1], -0.04);

  const auto chunk_path = std::filesystem::temp_directory_path() / "density_z.profile";
  {
    std::ofstream out(chunk_path);
    out << "# Chunk-averaged data for fix 2\n"
        << "# Timestep Number-of-chunks Total-count\n"
        << "# Chunk Coord1 Ncount density/mass\n"
        << "1000 2 100\n"
        << "  1 0.25 48 0.95\n"
        << "  2 0.75 52 1.05\n"
        << "2000 2 100\n"
        << "  1 0.25 50 1.00\n"
        << "  2 0.75 50 1.00\n";
  }

  const auto chunk_res = ResultParserFactory::instance().parseFile(chunk_path);
  ASSERT_TRUE(chunk_res.has_value()) << chunk_res.error();
  ASSERT_EQ(chunk_res->thermo_runs.size(), 2U);
  EXPECT_EQ(chunk_res->thermo_runs[0].rowCount(), 2U);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[0].columns.at("Timestep")[0], 1000.0);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[0].columns.at("density/mass")[1], 1.05);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[1].columns.at("Timestep")[0], 2000.0);

  std::filesystem::remove(ave_path);
  std::filesystem::remove(chunk_path);
}

} // namespace correlation::results::parsers
