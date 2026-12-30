/**
 * @file VaspTextParsersTests.cpp
 * @brief Unit and physical sum-rule tests for VaspOutcarParser, VaspOszicarParser,
 *        VaspDoscarParser, and VaspProcarParser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/ResultParserFactory.hpp"

#include <cmath>
#include <filesystem>
#include <gtest/gtest.h>
#include <string>

namespace correlation::results::parsers {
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

size_t findNearestIndex(const std::vector<double> &values, double target) noexcept {
  size_t best_idx = 0U;
  double best_diff = 1e9;
  for (size_t idx = 0U; idx < values.size(); ++idx) {
    const double diff = std::abs(values[idx] - target);
    if (diff < best_diff) {
      best_diff = diff;
      best_idx = idx;
    }
  }
  return best_idx;
}

TEST(VaspTextParsersTests, OutcarRelaxExtractsHistoryForcesStressAndFermi) {
  const auto path = findVaspFixture("si_relax/OUTCAR");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto parsed = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  const auto &res = parsed.value();

  EXPECT_EQ(res.origin, CodeOrigin::VASP);
  EXPECT_TRUE(res.converged);
  EXPECT_EQ(res.code_version, "vasp.6.4.2");
  ASSERT_TRUE(res.total_energy_ev.has_value());
  EXPECT_NEAR(res.total_energy_ev.value(), -10.84250617, 1e-6);
  ASSERT_TRUE(res.free_energy_ev.has_value());
  EXPECT_NEAR(res.free_energy_ev.value(), -10.84251234, 1e-6);
  ASSERT_TRUE(res.fermi_energy_ev.has_value());
  EXPECT_NEAR(res.fermi_energy_ev.value(), 5.62, 1e-6);
  ASSERT_EQ(res.ionic_history.size(), 3U);
  ASSERT_EQ(res.forces_ev_a.size(), 2U);
  EXPECT_NEAR(res.forces_ev_a[1].x(), 0.000100, 1e-6);
  ASSERT_TRUE(res.stress.has_value());
  EXPECT_NEAR(res.stress.value().gpa[0][0], 0.12, 1e-4);
}

TEST(VaspTextParsersTests, OutcarLepsilonExtractsDielectricBornAndGammaPhonons) {
  const auto path = findVaspFixture("gaas_lepsilon/OUTCAR");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto parsed = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  const auto &res = parsed.value();

  ASSERT_TRUE(res.dielectric.has_value());
  const auto &diel = res.dielectric.value();
  ASSERT_TRUE(diel.epsilon_electronic.has_value());
  ASSERT_TRUE(diel.epsilon_ionic.has_value());
  ASSERT_TRUE(diel.epsilon_static.has_value());
  EXPECT_NEAR(diel.epsilon_electronic.value()[0][0], 13.2041, 1e-4);
  EXPECT_NEAR(diel.epsilon_ionic.value()[0][0], 1.8123, 1e-4);
  EXPECT_NEAR(diel.epsilon_static.value()[0][0], 15.0164, 1e-4);
  ASSERT_EQ(diel.born_charges.size(), 2U);
  EXPECT_NEAR(diel.born_charges[0][0][0], 2.0712, 1e-4);
  EXPECT_NEAR(diel.born_charges[1][0][0], -2.0682, 1e-4);
  EXPECT_LT(diel.bornAcousticSumRuleResidual(), 0.05);

  ASSERT_TRUE(res.phonons.has_value());
  const auto &phonons = res.phonons.value();
  ASSERT_EQ(phonons.modes_by_qpoint.size(), 1U);
  ASSERT_EQ(phonons.modes_by_qpoint[0].size(), 6U);
  EXPECT_NEAR(phonons.modes_by_qpoint[0][0].frequency_thz, 8.0123, 1e-4);
  EXPECT_LT(phonons.modes_by_qpoint[0][5].frequency_thz, 0.0);
}

TEST(VaspTextParsersTests, OszicarExtractsScfAndIonicSteps) {
  const auto path = findVaspFixture("si_relax/OSZICAR");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto parsed = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  const auto &res = parsed.value();

  ASSERT_EQ(res.ionic_history.size(), 3U);
  EXPECT_EQ(res.ionic_history[0].scf_steps.size(), 4U);
  EXPECT_EQ(res.ionic_history[1].scf_steps.size(), 3U);
  EXPECT_EQ(res.ionic_history[2].scf_steps.size(), 2U);
  ASSERT_TRUE(res.total_energy_ev.has_value());
  EXPECT_NEAR(res.total_energy_ev.value(), -10.84250617, 1e-5);
}

TEST(VaspTextParsersTests, DirectoryAggregationMergesOutcarAndOszicarWithoutOverwriting) {
  const auto dir = findVaspFixture("si_relax");
  ASSERT_TRUE(std::filesystem::is_directory(dir)) << dir;

  const auto merged = ResultParserFactory::instance().parseDirectory(dir);
  ASSERT_TRUE(merged.has_value()) << merged.error();
  const auto &res = merged.value();

  ASSERT_EQ(res.ionic_history.size(), 3U);
  EXPECT_FALSE(res.forces_ev_a.empty());
  EXPECT_TRUE(res.stress.has_value());
  EXPECT_EQ(res.ionic_history[0].scf_steps.size(), 4U);
}

TEST(VaspTextParsersTests, DoscarNonSpinSatisfiesElectronCountSumRule) {
  const auto si_path = findVaspFixture("si_bands/DOSCAR");
  ASSERT_TRUE(std::filesystem::exists(si_path));
  const auto si_res = ResultParserFactory::instance().parseFile(si_path);
  ASSERT_TRUE(si_res.has_value()) << si_res.error();
  ASSERT_TRUE(si_res.value().dos.has_value());
  const auto &dos = si_res.value().dos.value();
  EXPECT_EQ(dos.num_spins, 1);
  EXPECT_EQ(dos.energies_ev.size(), 301U);
  EXPECT_NEAR(dos.fermi_energy_ev, 0.5, 1e-6);
  EXPECT_EQ(dos.num_ions, 2);
  EXPECT_EQ(dos.orbital_labels.size(), 9U);

  const size_t ef_idx = findNearestIndex(dos.energies_ev, dos.fermi_energy_ev);
  EXPECT_NEAR(dos.integrated_dos[0][ef_idx], 8.0, 0.05);
}

TEST(VaspTextParsersTests, DoscarSpinPolarizedParsesTwoSpinChannels) {
  const auto fe_path = findVaspFixture("fe_spin/DOSCAR");
  ASSERT_TRUE(std::filesystem::exists(fe_path));
  const auto fe_res = ResultParserFactory::instance().parseFile(fe_path);
  ASSERT_TRUE(fe_res.has_value()) << fe_res.error();
  ASSERT_TRUE(fe_res.value().dos.has_value());
  const auto &dos = fe_res.value().dos.value();
  EXPECT_EQ(dos.num_spins, 2);
  EXPECT_EQ(dos.num_ions, 1);
  EXPECT_EQ(dos.orbital_labels.size(), 9U);
}

void assertProcarStateSumsBounded(const ProjectionStore &proj) {
  for (int kpt = 0; kpt < proj.num_kpoints; ++kpt) {
    for (int band = 0; band < proj.num_bands; ++band) {
      EXPECT_LE(proj.stateSum(0, kpt, band), 1.05);
      EXPECT_GE(proj.stateSum(0, kpt, band), 0.0);
    }
  }
}

TEST(VaspTextParsersTests, ProcarStreamingAndStateSumRule) {
  const auto path = findVaspFixture("si_bands/PROCAR");
  ASSERT_TRUE(std::filesystem::exists(path));

  const auto full_res = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(full_res.has_value()) << full_res.error();
  ASSERT_TRUE(full_res.value().projections.has_value());
  const auto &full_proj = full_res.value().projections.value();
  EXPECT_EQ(full_proj.num_spins, 1);
  EXPECT_EQ(full_proj.num_kpoints, 3);
  EXPECT_EQ(full_proj.num_bands, 6);
  EXPECT_EQ(full_proj.num_ions, 2);
  EXPECT_EQ(full_proj.num_orbitals, 9);
  assertProcarStateSumsBounded(full_proj);
}

TEST(VaspTextParsersTests, ProcarParseTimeFilterMatchesUnfilteredSubset) {
  const auto path = findVaspFixture("si_bands/PROCAR");
  const auto full_res = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(full_res.has_value()) << full_res.error();
  ASSERT_TRUE(full_res.value().projections.has_value());
  const auto &full_proj = full_res.value().projections.value();

  ParseOptions opts{};
  opts.projection_filter.ions = {1};
  opts.projection_filter.orbitals = {"s", "p"};
  opts.projection_filter.sum_m = true;
  const auto filt_res = ResultParserFactory::instance().parseFile(path, opts);
  ASSERT_TRUE(filt_res.has_value()) << filt_res.error();
  ASSERT_TRUE(filt_res.value().projections.has_value());
  const auto &filt_proj = filt_res.value().projections.value();
  EXPECT_EQ(filt_proj.num_ions, 1);
  EXPECT_EQ(filt_proj.num_orbitals, 2);
  EXPECT_LT(filt_proj.memoryBytes(), full_proj.memoryBytes());

  const float p_expected =
      full_proj.at(0, 1, 2, 1, 1) + full_proj.at(0, 1, 2, 1, 2) + full_proj.at(0, 1, 2, 1, 3);
  EXPECT_NEAR(filt_proj.at(0, 1, 2, 0, 0), full_proj.at(0, 1, 2, 1, 0), 1e-5F);
  EXPECT_NEAR(filt_proj.at(0, 1, 2, 0, 1), p_expected, 1e-5F);
}

TEST(VaspTextParsersTests, ProcarSpinPolarizedAndNonCollinearParseCleanly) {
  const auto fe_res = ResultParserFactory::instance().parseFile(findVaspFixture("fe_spin/PROCAR"));
  ASSERT_TRUE(fe_res.has_value()) << fe_res.error();
  ASSERT_TRUE(fe_res.value().projections.has_value());
  EXPECT_EQ(fe_res.value().projections.value().num_spins, 2);

  const auto bi_res = ResultParserFactory::instance().parseFile(findVaspFixture("bi_soc/PROCAR"));
  ASSERT_TRUE(bi_res.has_value()) << bi_res.error();
  ASSERT_TRUE(bi_res.value().projections.has_value());
  EXPECT_EQ(bi_res.value().projections.value().num_spins, 1);
}

} // namespace
} // namespace correlation::results::parsers
