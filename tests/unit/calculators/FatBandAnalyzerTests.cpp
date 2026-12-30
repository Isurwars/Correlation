/**
 * @file FatBandAnalyzerTests.cpp
 * @brief Unit and sum-rule tests for FatBandAnalyzer (fat bands and PROCAR-based PDOS).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/FatBandAnalyzer.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <gtest/gtest.h>
#include <vector>

namespace correlation::calculators::electronic {
namespace {

std::filesystem::path findVaspFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data/vasp", "../tests/data/vasp", "tests/data/vasp"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data/vasp") / rel;
}

double verifyFatBandSumRule(const results::ElectronicBands &bands,
                            const results::ProjectionStore &proj, const FatBandResult &fat) {
  double expected_states = 0.0;
  for (int kpt = 0; kpt < fat.num_kpoints; ++kpt) {
    for (int band = 0; band < fat.num_bands; ++band) {
      const double grp_sum =
          fat.weight(0, 0, kpt, band) + fat.weight(1, 0, kpt, band) + fat.weight(2, 0, kpt, band);
      EXPECT_NEAR(grp_sum, proj.stateSum(0, kpt, band), 1e-5);
      expected_states += 2.0 * bands.kpoint_weights[kpt] * proj.stateSum(0, kpt, band);
    }
  }
  return expected_states;
}

double integrateProjectedDos(const ProjectedDosResult &pdos) {
  const double delta_e = pdos.energies_ev[1] - pdos.energies_ev[0];
  double total_integral = 0.0;
  for (const auto &grp_dos : pdos.dos) {
    for (const double val : grp_dos[0]) {
      total_integral += val * delta_e;
    }
  }
  return total_integral;
}

TEST(FatBandAnalyzerTests, GroupWeightsSumToStateTotalAndPdosIntegratesCorrectly) {
  const auto path = findVaspFixture("si_bands/PROCAR");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;
  const auto parsed = results::parsers::ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_TRUE(parsed.value().bands.has_value());
  ASSERT_TRUE(parsed.value().projections.has_value());
  const auto &bands = parsed.value().bands.value();
  const auto &proj = parsed.value().projections.value();

  const std::vector<FatBandGroup> groups = {
      {.name = "Si s", .ions = {}, .orbitals = {"s"}},
      {.name = "Si p", .ions = {}, .orbitals = {"p"}},
      {.name = "Si d", .ions = {}, .orbitals = {"d"}},
  };

  const auto fb_res = FatBandAnalyzer::computeFatBands(bands, proj, groups);
  ASSERT_TRUE(fb_res.has_value()) << fb_res.error();
  const auto &fat = fb_res.value();
  ASSERT_EQ(fat.group_names.size(), 3U);

  const double expected_states = verifyFatBandSumRule(bands, proj, fat);
  const auto pdos_res =
      FatBandAnalyzer::computeProjectedDos(bands, proj, groups, 0.2, -15.0, 15.0, 1001U);
  ASSERT_TRUE(pdos_res.has_value()) << pdos_res.error();
  EXPECT_NEAR(integrateProjectedDos(pdos_res.value()), expected_states, 1e-2);
}

} // namespace
} // namespace correlation::calculators::electronic
