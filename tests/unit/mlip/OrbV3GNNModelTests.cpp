/**
 * @file OrbV3GNNModelTests.cpp
 * @brief Unit tests for native C++23 OrbV3GNNModel and Cellulose eDoS inference.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/CorrelationEngine.hpp"
#include "calculators/scattering/TDOSCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "mlip/OrbV3GNNModel.hpp"
#include "mlip/PeriodicGraphBuilder.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using correlation::real_t;

namespace correlation::mlip {

namespace {

[[nodiscard]] std::string findTestFixturePath(std::string_view filename = "mini_ldos.bin") {
  const std::array<std::filesystem::path, 3> candidates = {
      std::filesystem::path("tests/data/mlip") / filename,
      std::filesystem::path("../tests/data/mlip") / filename,
      std::filesystem::path("../../tests/data/mlip") / filename,
  };
  for (const auto &cand : candidates) {
    if (std::filesystem::exists(cand)) {
      return std::filesystem::canonical(cand).string();
    }
  }
  return "";
}

[[nodiscard]] std::string findNamedModelPath(std::string_view filename) {
  const std::array<std::filesystem::path, 3> candidates = {
      std::filesystem::path("models") / filename,
      std::filesystem::path("../models") / filename,
      std::filesystem::path("../../models") / filename,
  };
  for (const auto &cand : candidates) {
    if (std::filesystem::is_regular_file(cand)) {
      return std::filesystem::canonical(cand).string();
    }
  }
  return "";
}

[[nodiscard]] correlation::core::Cell buildCelluloseSnippetCell() {
  correlation::core::Cell cell({8.0, 8.0, 8.0, 90.0, 90.0, 90.0});
  cell.addAtom("C", {1.0, 1.0, 1.0});
  cell.addAtom("O", {static_cast<real_t>(2.4), 1.0, 1.0});
  cell.addAtom("H", {static_cast<real_t>(0.4), static_cast<real_t>(1.8), 1.0});
  cell.addAtom("H", {static_cast<real_t>(2.9), static_cast<real_t>(1.7), 1.0});
  return cell;
}

void verifyZeroNetForce(std::span<const correlation::math::Vector3<real_t>> forces) {
  correlation::math::Vector3<real_t> net_force{0.0, 0.0, 0.0};
  bool all_finite = true;
  for (const auto &force : forces) {
    all_finite = all_finite && std::isfinite(force.x()) && std::isfinite(force.y()) &&
                 std::isfinite(force.z());
    net_force += force;
  }
  EXPECT_TRUE(all_finite);
  EXPECT_LT(correlation::math::norm(net_force), static_cast<real_t>(1e-4));
}

void verifyNonNegativeLdos(std::span<const real_t> ldos) {
  bool valid = true;
  for (const real_t val : ldos) {
    valid = valid && std::isfinite(val) && (val >= static_cast<real_t>(0.0));
  }
  EXPECT_TRUE(valid);
}

[[nodiscard]] real_t maxAbsDiff(std::span<const real_t> actual, std::span<const real_t> expected) {
  auto max_err = static_cast<real_t>(0.0);
  for (size_t idx = 0; idx < expected.size(); ++idx) {
    max_err = std::max(max_err, std::abs(actual[idx] - expected[idx]));
  }
  return max_err;
}

} // namespace

TEST(OrbV3GNNModelTests, LoadMiniFixtureAndValidateHeader) {
  const std::string fixture = findTestFixturePath();
  ASSERT_FALSE(fixture.empty()) << "mini_ldos.bin test fixture not found.";

  OrbV3GNNModel const model(fixture);
  ASSERT_TRUE(model.isLoaded());

  const auto &hdr = model.header();
  EXPECT_EQ(hdr.version, 1U);
  EXPECT_EQ(model.version(), 1U);
  EXPECT_EQ(model.elementEmbedDim(), 0U);
  EXPECT_TRUE(model.hasDirectForces());
  EXPECT_TRUE(model.hasDirectStress());
  EXPECT_FALSE(model.isFermiReferenced());
  EXPECT_EQ(hdr.latent_dim, 16U);
  EXPECT_EQ(hdr.mlp_hidden_dim, 32U);
  EXPECT_EQ(hdr.num_stacks, 2U);
  EXPECT_EQ(hdr.num_rbf, 8U);
  EXPECT_EQ(hdr.l_max, 3U);
  EXPECT_EQ(hdr.ldos_bins, 32U);
  EXPECT_EQ(hdr.max_neighbors, 120U);
  EXPECT_NEAR(hdr.r_max, 6.0F, 1e-5F);
  EXPECT_NEAR(hdr.ldos_emin, -30.0F, 1e-5F);
  EXPECT_NEAR(hdr.ldos_emax, 15.0F, 1e-5F);
}

TEST(OrbV3GNNModelTests, EvaluateCelluloseSnippetProducesFiniteEnergyForcesStressAndLDOS) {
  const std::string fixture = findTestFixturePath();
  ASSERT_FALSE(fixture.empty());

  OrbV3GNNModel const model(fixture);
  const auto cell = buildCelluloseSnippetCell();

  const auto out = model.evaluate(cell);
  EXPECT_TRUE(std::isfinite(out.total_energy));
  ASSERT_EQ(out.per_atom_energy.size(), 4U);
  ASSERT_EQ(out.forces.size(), 4U);
  EXPECT_EQ(out.ldos_bins, 32U);
  ASSERT_EQ(out.ldos.size(), 4U * 32U);
  EXPECT_NEAR(out.ldos_e_min, static_cast<real_t>(-30.0), 1e-5);
  EXPECT_NEAR(out.ldos_e_max, static_cast<real_t>(15.0), 1e-5);

  verifyZeroNetForce(out.forces);
  verifyNonNegativeLdos(out.ldos);
}

TEST(OrbV3GNNModelTests, RejectsUnmappedNumericSpeciesWithActionableError) {
  const std::string fixture = findTestFixturePath();
  ASSERT_FALSE(fixture.empty());

  OrbV3GNNModel const model(fixture);
  correlation::core::Cell unmapped_cell({8.0, 8.0, 8.0, 90.0, 90.0, 90.0});
  unmapped_cell.addAtom("1", {1.0, 1.0, 1.0});
  unmapped_cell.addAtom("2", {2.5, 1.0, 1.0});

  const auto report = PeriodicGraphBuilder::validateElementCompatibility(unmapped_cell);
  EXPECT_TRUE(report.has_unmapped_elements);
  ASSERT_EQ(report.unmapped_symbols.size(), 2U);

  EXPECT_THROW((void)model.evaluate(unmapped_cell), std::runtime_error);
}

TEST(OrbV3GNNModelTests, AllowsNonCelluloseValidElementsWithCalibrationReport) {
  const std::string fixture = findTestFixturePath();
  ASSERT_FALSE(fixture.empty());

  OrbV3GNNModel const model(fixture);
  correlation::core::Cell si_cell({8.0, 8.0, 8.0, 90.0, 90.0, 90.0});
  si_cell.addAtom("Si", {1.0, 1.0, 1.0});
  si_cell.addAtom("O", {static_cast<real_t>(2.6), 1.0, 1.0});

  const auto report = PeriodicGraphBuilder::validateElementCompatibility(si_cell);
  EXPECT_FALSE(report.has_unmapped_elements);
  EXPECT_TRUE(report.has_out_of_domain_elements);
  ASSERT_EQ(report.out_of_domain_symbols.size(), 1U);
  EXPECT_EQ(report.out_of_domain_symbols[0], "Si");

  const auto out = model.evaluate(si_cell);
  EXPECT_EQ(out.ldos.size(), 2U * 32U);
}

TEST(OrbV3GNNModelTests, EndToEndTDOSAndCorrelationEnginePipeline) {
  const std::string fixture = findTestFixturePath();
  ASSERT_FALSE(fixture.empty());

  correlation::core::Trajectory traj;
  traj.addFrame(buildCelluloseSnippetCell());

  correlation::analysis::CorrelationEngineConfig config;
  config.settings.mlip_model_path = fixture;
  config.settings.active_calculators["TDOS"] = true;
  config.settings.active_calculators["MLIP"] = true;
  config.settings.smoothing = false;

  auto res = correlation::analysis::CorrelationEngine::runAnalysis(traj, config);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &dists = *res.value();

  ASSERT_TRUE(dists.hasHistogram("TDOS"));
  const auto &tdos = dists.getHistogram("TDOS");
  EXPECT_EQ(tdos.bins.size(), 32U);
  EXPECT_TRUE(tdos.partials.contains("total"));
  EXPECT_TRUE(tdos.partials.contains("C"));
  EXPECT_TRUE(tdos.partials.contains("O"));
  EXPECT_TRUE(tdos.partials.contains("H"));

  ASSERT_TRUE(dists.hasHistogram("MLIP_Forces"));
}

TEST(OrbV3GNNModelTests, LoadMiniV2FixtureAndVerifyElementConditionedLDOS) {
  const std::string fixture = findTestFixturePath("mini_ldos_v2.bin");
  ASSERT_FALSE(fixture.empty()) << "mini_ldos_v2.bin test fixture not found.";

  OrbV3GNNModel const model(fixture);
  ASSERT_TRUE(model.isLoaded());
  EXPECT_EQ(model.version(), 2U);
  EXPECT_EQ(model.elementEmbedDim(), 8U);
  EXPECT_TRUE(model.isFermiReferenced());
  EXPECT_FALSE(model.hasDirectForces());
  EXPECT_FALSE(model.hasDirectStress());

  // Symmetric 2-atom cell with identical neighbor distances but different Z (H vs Bi)
  correlation::core::Cell sym_cell({8.0, 8.0, 8.0, 90.0, 90.0, 90.0});
  sym_cell.addAtom("H", {0.0, 0.0, 0.0});
  sym_cell.addAtom("Bi", {4.0, 0.0, 0.0});

  const auto out = model.evaluate(sym_cell);
  EXPECT_TRUE(std::isfinite(out.total_energy));
  ASSERT_EQ(out.per_atom_energy.size(), 2U);
  EXPECT_TRUE(out.forces.empty());
  EXPECT_EQ(out.ldos_bins, 32U);
  ASSERT_EQ(out.ldos.size(), 2U * 32U);
  verifyNonNegativeLdos(out.ldos);

  const auto ldos_h = out.getLdos(0);
  const auto ldos_bi = out.getLdos(1);
  EXPECT_GT(maxAbsDiff(ldos_h, ldos_bi), static_cast<real_t>(1e-4));

  // Verify TDOSCalculator labels Fermi-referenced v2 models as "E - E_F"
  calculators::TDOSParams tdos_params;
  tdos_params.model = &model;
  const auto tdos = calculators::TDOSCalculator::calculate(sym_cell, tdos_params);
  EXPECT_EQ(tdos.x_label, "E - E_F");
}

TEST(OrbV3GNNModelTests, RejectsMalformedAndTruncatedV2Headers) {
  const std::filesystem::path tmp_dir = std::filesystem::temp_directory_path();
  const auto write_bytes = [](const std::filesystem::path &path, const std::vector<char> &bytes) {
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  };

  // 1. Truncated v2 header (68 bytes < 72 bytes)
  {
    const auto path = tmp_dir / "corrorb3_trunc_v2.bin";
    OrbV3ModelHeader hdr{};
    std::memcpy(hdr.magic.data(), "CORRORB3", 8);
    hdr.version = 2U;
    std::vector<char> bytes(68, 0);
    std::memcpy(bytes.data(), &hdr, sizeof(hdr));
    write_bytes(path, bytes);
    OrbV3GNNModel const model(path.string());
    EXPECT_FALSE(model.isLoaded());
    std::filesystem::remove(path);
  }

  // 2. Unknown version == 99
  {
    const auto path = tmp_dir / "corrorb3_bad_ver.bin";
    OrbV3ModelHeader hdr{};
    std::memcpy(hdr.magic.data(), "CORRORB3", 8);
    hdr.version = 99U;
    std::vector<char> bytes(72, 0);
    std::memcpy(bytes.data(), &hdr, sizeof(hdr));
    write_bytes(path, bytes);
    OrbV3GNNModel const model(path.string());
    EXPECT_FALSE(model.isLoaded());
    std::filesystem::remove(path);
  }

  // 3. Trailing garbage bytes appended to valid v2 fixture
  const std::string valid_v2 = findTestFixturePath("mini_ldos_v2.bin");
  ASSERT_FALSE(valid_v2.empty());
  {
    const auto path = tmp_dir / "corrorb3_trailing_v2.bin";
    std::ifstream input_stream(valid_v2, std::ios::binary);
    std::vector<char> bytes((std::istreambuf_iterator<char>(input_stream)),
                            std::istreambuf_iterator<char>());
    bytes.insert(bytes.end(), 16, 0);
    write_bytes(path, bytes);
    OrbV3GNNModel const model(path.string());
    EXPECT_FALSE(model.isLoaded());
    std::filesystem::remove(path);
  }
}

namespace {

void verifyJointV2Header(const OrbV3GNNModel &model) {
  EXPECT_EQ(model.version(), 2U);
  EXPECT_EQ(model.elementEmbedDim(), 64U);
  EXPECT_TRUE(model.isFermiReferenced());
  EXPECT_FALSE(model.hasDirectForces());
  EXPECT_FALSE(model.hasDirectStress());
  EXPECT_EQ(model.header().ldos_bins, 512U);
}

void verifyJointV2Eval(const OrbV3GNNModel &model, const correlation::core::Cell &cell) {
  const auto out = model.evaluate(cell);
  EXPECT_TRUE(std::isfinite(out.total_energy));
  EXPECT_TRUE(out.forces.empty());
  ASSERT_EQ(out.ldos.size(), cell.atoms().size() * 512U);
  verifyNonNegativeLdos(out.ldos);
}

} // namespace

TEST(OrbV3GNNModelTests, JointCelluloseBismuthV2ModelEvaluatesBothDomains) {
  const std::string v2_model_path = findNamedModelPath("joint_ldos.bin");
  if (v2_model_path.empty()) {
    GTEST_SKIP() << "models/joint_ldos.bin not present; skipping v2 model test.";
  }

  const std::string default_path = OrbV3GNNModel::findDefaultModelPath();
  EXPECT_FALSE(default_path.empty());
  EXPECT_TRUE(default_path.ends_with("joint_ldos.bin"));

  OrbV3GNNModel const model(v2_model_path);
  ASSERT_TRUE(model.isLoaded());
  verifyJointV2Header(model);

  verifyJointV2Eval(model, buildCelluloseSnippetCell());

  correlation::core::Cell bi_cell({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  bi_cell.addAtom("Bi", {1.0, 1.0, 1.0});
  bi_cell.addAtom("Bi", {static_cast<real_t>(4.1), 1.0, 1.0});
  verifyJointV2Eval(model, bi_cell);
}

} // namespace correlation::mlip
