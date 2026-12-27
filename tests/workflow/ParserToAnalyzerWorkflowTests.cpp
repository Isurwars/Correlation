/**
 * @file ParserToAnalyzerWorkflowTests.cpp
 * @brief End-to-end workflow integrity tests from ResultParserFactory through
 *        electronic and thermodynamic analyzers on real-corpus fixtures.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ThermoAnalyzer.hpp"
#include "calculators/electronic/BandGapCalculator.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <numeric>
#include <string>
#include <vector>

namespace correlation::workflow_tests {
namespace {

using correlation::analysis::thermo::ThermoAnalyzer;
using correlation::calculators::electronic::BandGapCalculator;
using correlation::results::CalculationResult;
using correlation::results::CodeOrigin;
using correlation::results::parsers::ResultParserFactory;

std::filesystem::path findTestDataDir(const std::filesystem::path &subpath) {
  for (const auto *root : {"../../tests/data", "../tests/data", "tests/data"}) {
    const auto candidate = std::filesystem::path(root) / subpath;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data") / subpath;
}

void assertFiniteColumn(const std::string &col_name, const std::vector<double> &values,
                        std::size_t expected_rows) {
  EXPECT_FALSE(col_name.empty());
  EXPECT_EQ(values.size(), expected_rows) << "Column length mismatch for " << col_name;
  const bool all_finite =
      std::ranges::all_of(values, [](double val) { return std::isfinite(val); });
  EXPECT_TRUE(all_finite) << "Non-finite value in column " << col_name;
}

void assertThermoSchemaIntegrity(const CalculationResult &res) {
  ASSERT_FALSE(res.thermo_runs.empty());
  for (const auto &run : res.thermo_runs) {
    const std::size_t expected_rows = run.rowCount();
    EXPECT_GT(expected_rows, 0U);
    for (const auto &[col_name, values] : run.columns) {
      assertFiniteColumn(col_name, values, expected_rows);
    }
  }
}

void assertElectronicSchemaIntegrity(const correlation::results::ElectronicBands &bands) {
  EXPECT_GT(bands.num_kpoints, 0);
  EXPECT_GT(bands.num_spins, 0);
  EXPECT_GT(bands.num_bands, 0);
  ASSERT_EQ(bands.kpoint_weights.size(), static_cast<std::size_t>(bands.num_kpoints));
  const double weight_sum =
      std::accumulate(bands.kpoint_weights.begin(), bands.kpoint_weights.end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-4);
}

void assertPositiveSemiconductorGap(const correlation::results::ElectronicBands &bands) {
  const auto gap = BandGapCalculator::calculate(bands);
  ASSERT_TRUE(gap.has_value()) << gap.error();
  EXPECT_FALSE(gap->is_metal);
  EXPECT_GT(gap->band_gap_ev, 0.0);
  EXPECT_TRUE(std::isfinite(gap->band_gap_ev));
}

TEST(ParserToAnalyzerWorkflowTests, LammpsLogToThermoAnalyzerPreservesSchemaAndStats) {
  const auto log_path = findTestDataDir("workflows/lammps/log.lammps");
  ASSERT_TRUE(std::filesystem::exists(log_path)) << "Missing fixture: " << log_path;

  const auto res = ResultParserFactory::instance().parseFile(log_path);
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_EQ(res->origin, CodeOrigin::LAMMPS);
  EXPECT_TRUE(res->converged);
  EXPECT_FALSE(res->code_version.empty());
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_TRUE(std::isfinite(res->total_energy_ev.value()));
  assertThermoSchemaIntegrity(*res);

  ASSERT_EQ(res->thermo_runs.size(), 2U);
  const auto &temp_col = res->thermo_runs[0].columns.at("Temp");
  const auto stats = ThermoAnalyzer::analyzeColumn(temp_col, "Temp", false);
  ASSERT_TRUE(stats.has_value()) << stats.error();
  EXPECT_TRUE(std::isfinite(stats->mean));
  EXPECT_NEAR(stats->mean, 300.0, 5.0);
}

TEST(ParserToAnalyzerWorkflowTests, LammpsFixAveAndChunkPreserveSchemaIntegrity) {
  const auto ave_path = findTestDataDir("workflows/lammps/thermo.ave");
  ASSERT_TRUE(std::filesystem::exists(ave_path)) << "Missing fixture: " << ave_path;
  const auto ave_res = ResultParserFactory::instance().parseFile(ave_path);
  ASSERT_TRUE(ave_res.has_value()) << ave_res.error();
  EXPECT_EQ(ave_res->origin, CodeOrigin::LAMMPS);
  assertThermoSchemaIntegrity(*ave_res);

  const auto chunk_path = findTestDataDir("workflows/lammps/density.profile");
  ASSERT_TRUE(std::filesystem::exists(chunk_path)) << "Missing fixture: " << chunk_path;
  const auto chunk_res = ResultParserFactory::instance().parseFile(chunk_path);
  ASSERT_TRUE(chunk_res.has_value()) << chunk_res.error();
  EXPECT_EQ(chunk_res->origin, CodeOrigin::LAMMPS);
  assertThermoSchemaIntegrity(*chunk_res);
  EXPECT_EQ(chunk_res->thermo_runs.size(), 2U);
}

TEST(ParserToAnalyzerWorkflowTests, VaspRunToBandGapPreservesUnitsAndProvenance) {
  const auto xml_path = findTestDataDir("workflows/vasp/vasprun.xml");
  ASSERT_TRUE(std::filesystem::exists(xml_path)) << "Missing fixture: " << xml_path;

  const auto res = ResultParserFactory::instance().parseFile(xml_path);
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_EQ(res->origin, CodeOrigin::VASP);
  EXPECT_TRUE(res->converged);
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_TRUE(std::isfinite(res->total_energy_ev.value()));
  ASSERT_TRUE(res->stress.has_value());
  // 12.5 kbar == 1.25 GPa
  EXPECT_NEAR(res->stress->gpa[0][0], 1.25, 1e-6);
  ASSERT_TRUE(res->bands.has_value());
  assertElectronicSchemaIntegrity(res->bands.value());

  const auto gap = BandGapCalculator::calculate(res->bands.value());
  ASSERT_TRUE(gap.has_value()) << gap.error();
  EXPECT_FALSE(gap->is_metal);
  EXPECT_FALSE(gap->is_direct);
  EXPECT_NEAR(gap->band_gap_ev, 1.08, 1e-4);
}

TEST(ParserToAnalyzerWorkflowTests, CastepDirectoryToBandGapWorkflowIsConsistent) {
  const auto castep_dir = findTestDataDir("castep");
  if (!std::filesystem::is_directory(castep_dir)) {
    GTEST_SKIP() << "CASTEP data directory not present";
  }

  const auto res = ResultParserFactory::instance().parseDirectory(castep_dir, "mp-149");
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->origin, CodeOrigin::CASTEP);
  EXPECT_TRUE(res->converged);
  ASSERT_TRUE(res->bands.has_value());
  assertElectronicSchemaIntegrity(res->bands.value());
  assertPositiveSemiconductorGap(res->bands.value());
}

} // namespace
} // namespace correlation::workflow_tests
