/**
 * @file LammpsParsersTests.cpp
 * @brief Unit, real-corpus, and boundary tests for LammpsLogParser (multi-run tabular &
 *        multi thermo styles) and LammpsFixAveParser (fix ave/time and fix ave/chunk).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>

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

TEST(LammpsParsersTests, ParsesRealCorpusMultiRunLammpsLog) {
  const auto log_path = findWorkflowFixture("lammps/log.lammps");
  ASSERT_TRUE(std::filesystem::exists(log_path)) << "Missing fixture: " << log_path;

  const auto res = ResultParserFactory::instance().parseFile(log_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->origin, CodeOrigin::LAMMPS);
  EXPECT_TRUE(res->converged);
  EXPECT_NE(res->code_version.find("29 Aug 2024"), std::string::npos);
  EXPECT_EQ(res->metadata.at("lammps_units"), "metal");
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_DOUBLE_EQ(res->total_energy_ev.value(), -294.1693);

  ASSERT_EQ(res->thermo_runs.size(), 2U);
  EXPECT_EQ(res->thermo_runs[0].rowCount(), 6U);
  EXPECT_EQ(res->thermo_runs[1].rowCount(), 4U);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Temp")[1], 304.125);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Press")[0], 12.45);
}

TEST(LammpsParsersTests, ParsesMultiStyleLammpsLog) {
  const ScopedTempDir tmp("lammps_multi_style");
  const auto tmp_path = tmp.writeFile(
      "multi_style.log",
      "LAMMPS (29 Aug 2024)\n"
      "------------ Step        0 ----- CPU =      0.0000 (sec) ------------\n"
      "TotEng   =     -512.2500 KinEng   =       12.2500 Temp     =      300.0000\n"
      "PotEng   =     -524.5000 Press    =        0.1500 Volume   =      400.0000\n"
      "------------ Step       50 ----- CPU =      0.1200 (sec) ------------\n"
      "TotEng   =     -513.0000 KinEng   =       12.0000 Temp     =      295.0000\n"
      "PotEng   =     -525.0000 Press    =       -0.0500 Volume   =      401.0000\n"
      "Loop time of 0.12 on 4 procs for 50 steps\n");

  const auto res = ResultParserFactory::instance().parseFile(tmp_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_EQ(res->thermo_runs.size(), 1U);
  EXPECT_EQ(res->thermo_runs[0].rowCount(), 2U);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Step")[1], 50.0);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("Temp")[1], 295.0);
  EXPECT_DOUBLE_EQ(res->thermo_runs[0].columns.at("TotEng")[0], -512.25);
}

TEST(LammpsParsersTests, ParsesRealCorpusFixAveTimeAndFixAveChunk) {
  const auto ave_path = findWorkflowFixture("lammps/thermo.ave");
  ASSERT_TRUE(std::filesystem::exists(ave_path)) << "Missing fixture: " << ave_path;
  const auto ave_res = ResultParserFactory::instance().parseFile(ave_path);
  ASSERT_TRUE(ave_res.has_value()) << ave_res.error();
  ASSERT_EQ(ave_res->thermo_runs.size(), 1U);
  EXPECT_EQ(ave_res->thermo_runs[0].rowCount(), 4U);
  EXPECT_DOUBLE_EQ(ave_res->thermo_runs[0].columns.at("v_temp")[0], 300.125);
  EXPECT_DOUBLE_EQ(ave_res->thermo_runs[0].columns.at("c_press")[1], -0.051);

  const auto chunk_path = findWorkflowFixture("lammps/density.profile");
  ASSERT_TRUE(std::filesystem::exists(chunk_path)) << "Missing fixture: " << chunk_path;
  const auto chunk_res = ResultParserFactory::instance().parseFile(chunk_path);
  ASSERT_TRUE(chunk_res.has_value()) << chunk_res.error();
  ASSERT_EQ(chunk_res->thermo_runs.size(), 2U);
  EXPECT_EQ(chunk_res->thermo_runs[0].rowCount(), 4U);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[0].columns.at("Timestep")[0], 1000.0);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[0].columns.at("density/mass")[1], 2.34);
  EXPECT_DOUBLE_EQ(chunk_res->thermo_runs[1].columns.at("Timestep")[0], 2000.0);
}

void assertRectangularFiniteRun(const ThermoSeries &run) {
  const std::size_t rows = run.rowCount();
  EXPECT_GE(rows, 1U);
  for (const auto &[col, vals] : run.columns) {
    EXPECT_EQ(vals.size(), rows) << "Ragged column: " << col;
    const bool all_finite =
        std::ranges::all_of(vals, [](double val) { return std::isfinite(val); });
    EXPECT_TRUE(all_finite) << "Non-finite value in column: " << col;
  }
}

TEST(LammpsParsersTests, HandlesInterleavedWarningsAndTruncatedRunGracefully) {
  const ScopedTempDir tmp("lammps_edge_cases");
  const auto log_path = tmp.writeFile(
      "log.lammps",
      "LAMMPS (29 Aug 2024)\n"
      "units metal\n"
      "Step Temp TotEng\n"
      "   0 3.00e+02 -1.0005e+03\n"
      "WARNING: Bond/angle/dihedral extent > half of periodic box length\n"
      " 100 3.05e+02 -1.0010e+03\n"
      " 200 3.01e+02\n"); // truncated row without Loop time

  const auto res = ResultParserFactory::instance().parseFile(log_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_FALSE(res->converged);
  ASSERT_EQ(res->thermo_runs.size(), 1U);
  assertRectangularFiniteRun(res->thermo_runs[0]);
}

TEST(LammpsParsersTests, RejectsEmptyLogAndMalformedFixAve) {
  const ScopedTempDir tmp("lammps_malformed");
  const auto empty_log = tmp.writeFile("log.lammps", "");
  EXPECT_FALSE(ResultParserFactory::instance().parseFile(empty_log).has_value());

  const auto empty_ave = tmp.writeFile("bad.ave", "# Time-averaged data\n# TimeStep Temp\n");
  EXPECT_FALSE(ResultParserFactory::instance().parseFile(empty_ave).has_value());
}

} // namespace
} // namespace correlation::results::parsers
