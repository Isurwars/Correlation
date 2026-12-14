// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/CorrelationEngine.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <gtest/gtest.h>

namespace {

using correlation::real_t;
using correlation::analysis::CorrelationEngine;
using correlation::analysis::CorrelationEngineConfig;

TEST(CorrelationEngineTests, ValidateConfigAcceptsValidDefaults) {
  CorrelationEngineConfig const config;
  const auto res = CorrelationEngine::validateConfig(config);
  EXPECT_TRUE(res.has_value()) << "Unexpected error: " << (res ? "" : res.error());
}

TEST(CorrelationEngineTests, ValidateConfigRejectsInvalidRMax) {
  CorrelationEngineConfig config;
  config.settings.r_max = -1.0;
  const auto res = CorrelationEngine::validateConfig(config);
  EXPECT_FALSE(res.has_value());
  EXPECT_NE(res.error().find("r_max"), std::string::npos);
}

TEST(CorrelationEngineTests, ValidateConfigRejectsInvalidRBinWidth) {
  CorrelationEngineConfig config;
  config.settings.r_max = 10.0;
  config.settings.r_bin_width = 10.0;
  const auto res = CorrelationEngine::validateConfig(config);
  EXPECT_FALSE(res.has_value());
  EXPECT_NE(res.error().find("r_bin_width"), std::string::npos);
}

TEST(CorrelationEngineTests, ValidateConfigRejectsInvalidRingSize) {
  CorrelationEngineConfig config;
  config.settings.max_ring_size = 2;
  const auto res = CorrelationEngine::validateConfig(config);
  EXPECT_FALSE(res.has_value());
  EXPECT_NE(res.error().find("max_ring_size"), std::string::npos);
}

TEST(CorrelationEngineTests, ValidateConfigRejectsInvertedFrames) {
  CorrelationEngineConfig config;
  config.min_frame = 10;
  config.max_frame = 5;
  const auto res = CorrelationEngine::validateConfig(config);
  EXPECT_FALSE(res.has_value());
  EXPECT_NE(res.error().find("min_frame"), std::string::npos);
}

TEST(CorrelationEngineTests, RunAnalysisAbortsOnEmptyTrajectory) {
  correlation::core::Trajectory empty_traj;
  CorrelationEngineConfig const config;

  auto const result = CorrelationEngine::runAnalysis(empty_traj, config);
  ASSERT_FALSE(result.has_value());
  EXPECT_EQ(result.error(), "Analysis aborted: No trajectory loaded.");
}

TEST(CorrelationEngineTests, RunAnalysisFailsOnInvalidConfig) {
  correlation::core::Trajectory traj;
  correlation::core::Cell cell(std::array<real_t, 6>{10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("C", correlation::math::Vector3<real_t>{0.0, 0.0, 0.0});
  traj.addFrame(cell);

  CorrelationEngineConfig config;
  config.settings.r_max = -5.0;

  auto const result = CorrelationEngine::runAnalysis(traj, config);
  ASSERT_FALSE(result.has_value());
  EXPECT_NE(result.error().find("r_max"), std::string::npos);
}

TEST(CorrelationEngineTests, RunAnalysisSucceedsOnSingleFrameTrajectory) {
  correlation::core::Trajectory traj;
  correlation::core::Cell cell(std::array<real_t, 6>{10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("C", correlation::math::Vector3<real_t>{0.0, 0.0, 0.0});
  cell.addAtom("O", correlation::math::Vector3<real_t>{static_cast<real_t>(1.2), 0.0, 0.0});
  traj.addFrame(cell);

  CorrelationEngineConfig config;
  config.settings.r_max = 5.0;
  config.settings.r_bin_width = 0.5;
  config.settings.active_calculators["RDF"] = true;

  bool progress_called = false;
  auto const result = CorrelationEngine::runAnalysis(
      traj, config,
      [&progress_called](float /*p*/, const std::string & /*msg*/) { progress_called = true; });

  ASSERT_TRUE(result.has_value()) << "runAnalysis failed: " << (result ? "" : result.error());
  ASSERT_NE(result.value(), nullptr);
  EXPECT_TRUE(progress_called);
  EXPECT_TRUE(result.value()->getAllHistograms().contains("g_r"));
}

namespace {

correlation::core::Trajectory makeOscillatingArDimerTrajectory() {
  correlation::core::Trajectory traj;
  traj.setTimeStep(static_cast<real_t>(1.0));
  for (int frame_idx = 0; frame_idx < 10; ++frame_idx) {
    correlation::core::Cell cell(std::array<real_t, 6>{10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
    const auto disp_x = static_cast<real_t>(0.05 * std::sin(0.5 * static_cast<double>(frame_idx)));
    cell.addAtom("Ar",
                 correlation::math::Vector3<real_t>{static_cast<real_t>(1.0) + disp_x, 1.0, 1.0});
    cell.addAtom("Ar",
                 correlation::math::Vector3<real_t>{static_cast<real_t>(3.0) - disp_x, 1.0, 1.0});
    traj.addFrame(cell);
  }
  return traj;
}

void verifyVdosHistogramsPresent(
    const std::map<std::string, correlation::analysis::Histogram> &hists) {
  EXPECT_TRUE(hists.contains("VACF"));
  EXPECT_TRUE(hists.contains("VDOS"));
  EXPECT_TRUE(hists.contains("VDOS_Translational"));
  EXPECT_FALSE(hists.at("VDOS").bins.empty());
}

} // namespace

TEST(CorrelationEngineTests, RunAnalysisComputesVDOSWhenSelectedWithoutExplicitVACF) {
  auto traj = makeOscillatingArDimerTrajectory();

  CorrelationEngineConfig config;
  config.time_step = static_cast<real_t>(1.0);
  config.settings.r_max = static_cast<real_t>(5.0);
  config.settings.r_bin_width = static_cast<real_t>(0.5);
  // Explicitly enable ONLY VDOS (without VACF)
  config.settings.active_calculators["Vibrational Density of States"] = true;
  config.settings.active_calculators["VACF"] = false;

  auto const result = CorrelationEngine::runAnalysis(traj, config);
  ASSERT_TRUE(result.has_value()) << "runAnalysis failed: " << (result ? "" : result.error());
  ASSERT_NE(result.value(), nullptr);
  verifyVdosHistogramsPresent(result.value()->getAllHistograms());
}

TEST(DistributionFunctionsTests, PartialKeyHandlesValidAndOutOfBoundsIndices) {
  correlation::core::Cell cell(std::array<real_t, 6>{10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("Si", correlation::math::Vector3<real_t>{0.0, 0.0, 0.0});
  cell.addAtom("O", correlation::math::Vector3<real_t>{static_cast<real_t>(1.6), 0.0, 0.0});

  const correlation::analysis::DistributionFunctions dists(cell);

  // Valid indices
  EXPECT_EQ(dists.getPartialKey(0, 1), "Si-O");
  EXPECT_EQ(dists.getPartialKey(1, 0), "Si-O");
  EXPECT_EQ(dists.getInversePartialKey(0, 1), "O-Si");
  EXPECT_EQ(dists.getInversePartialKey(1, 0), "O-Si");

  // Out of bounds / negative indices
  EXPECT_EQ(dists.getPartialKey(-1, 0), "Unknown-Unknown");
  EXPECT_EQ(dists.getPartialKey(0, 99), "Unknown-Unknown");
  EXPECT_EQ(dists.getInversePartialKey(-1, 0), "Unknown-Unknown");
  EXPECT_EQ(dists.getInversePartialKey(5, 10), "Unknown-Unknown");
}

TEST(BondCutoffRangeTests, ValidRangeAcceptsPositiveBounds) {
  const correlation::analysis::BondCutoffRange range{
      .min_sq = static_cast<real_t>(0.0),
      .max_sq = static_cast<real_t>(10.0),
  };
  EXPECT_TRUE(range.isValid());
}

TEST(BondCutoffRangeTests, ValidRangeAcceptsEqualPositiveBounds) {
  const correlation::analysis::BondCutoffRange range{
      .min_sq = static_cast<real_t>(5.0),
      .max_sq = static_cast<real_t>(5.0),
  };
  EXPECT_TRUE(range.isValid());
}

TEST(BondCutoffRangeTests, InvalidRangeRejectsZeroUpperBound) {
  const correlation::analysis::BondCutoffRange range{
      .min_sq = static_cast<real_t>(0.0),
      .max_sq = static_cast<real_t>(0.0),
  };
  EXPECT_FALSE(range.isValid());
}

TEST(BondCutoffRangeTests, InvalidRangeRejectsInvertedBounds) {
  const correlation::analysis::BondCutoffRange range{
      .min_sq = static_cast<real_t>(10.0),
      .max_sq = static_cast<real_t>(4.0),
  };
  EXPECT_FALSE(range.isValid());
}

TEST(BondCutoffRangeTests, InvalidRangeRejectsNegativeBounds) {
  const correlation::analysis::BondCutoffRange range1{
      .min_sq = static_cast<real_t>(-1.0),
      .max_sq = static_cast<real_t>(4.0),
  };
  const correlation::analysis::BondCutoffRange range2{
      .min_sq = static_cast<real_t>(0.0),
      .max_sq = static_cast<real_t>(-2.0),
  };
  EXPECT_FALSE(range1.isValid());
  EXPECT_FALSE(range2.isValid());
}

} // namespace
