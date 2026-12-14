// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/DistributionFunctions.hpp"
#include "analysis/TrajectoryAnalyzer.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <gtest/gtest.h>

using correlation::real_t;

namespace correlation::analysis {

TEST(TrajectoryAnalyzerTests, BasicUsage) {
  // Create a dummy cell
  correlation::core::Cell cell;
  cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
  cell.addAtom("H", {0.5, 0.5, 0.5});
  cell.addAtom("H", {1.5, 0.5, 0.5}); // Distance 1.0

  // Create a trajectory with multiple frames
  correlation::core::Trajectory trajectory;
  trajectory.addFrame(cell);
  trajectory.addFrame(cell);

  real_t const neighbor_cutoff = 2.0;
  BondCutoffMatrix const bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(1.1)}},
  }; // Assuming H-H is index 0-0, simplified

  TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs);

  EXPECT_EQ(analyzer.getNumFrames(), 2);
  EXPECT_EQ(analyzer.getNeighborCutoff(), neighbor_cutoff);
  EXPECT_NEAR(analyzer.getBondCutoffs()[0][0].max_sq, 1.1, 1e-4);

  // Verify that StructureAnalyzers can be created dynamically
  for (size_t i = 0; i < analyzer.getNumFrames(); ++i) {
    const auto analyzer_ptr = analyzer.createAnalyzer(i);
    // Just checking if we can access them and they are not null
    EXPECT_TRUE(analyzer_ptr != nullptr);
    // In a real test we might check neighbor counts if we knew indices
  }
}

TEST(TrajectoryAnalyzerTests, StartAndEndFrameLimits) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
  cell.addAtom("H", {0.5, 0.5, 0.5});

  correlation::core::Trajectory trajectory;
  trajectory.setTimeStep(2.5); // 2.5 fs
  trajectory.addFrame(cell);
  trajectory.addFrame(cell);
  trajectory.addFrame(cell);
  trajectory.addFrame(cell); // 4 frames total

  real_t const neighbor_cutoff = 2.0;
  BondCutoffMatrix const bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(1.1)}},
  };

  // Case 1: Analyze frames from index 1 to 3 (exclusive, so frames 1 and 2, getNumFrames() = 2)
  {
    TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs, StartFrame{1},
                                      EndFrame{3});
    EXPECT_EQ(analyzer.getStartFrame(), 1);
    EXPECT_EQ(analyzer.getNumFrames(), 2);
    EXPECT_DOUBLE_EQ(analyzer.getTimeStep(), 2.5);
    EXPECT_TRUE(analyzer.getIgnorePeriodicSelfInteractions());
  }

  // Case 2: Analyze all frames using default/out-of-bounds limits
  {
    TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs, StartFrame{0},
                                      EndFrame{999}, false);
    EXPECT_EQ(analyzer.getStartFrame(), 0);
    EXPECT_EQ(analyzer.getNumFrames(), 4);
    EXPECT_FALSE(analyzer.getIgnorePeriodicSelfInteractions());
  }

  // Case 3: Start frame out of bounds (should clamp to n_frames and start == end == 4)
  {
    TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs, StartFrame{10},
                                      EndFrame{15});
    EXPECT_EQ(analyzer.getStartFrame(), 4);
    EXPECT_EQ(analyzer.getNumFrames(), 0);
  }
}

TEST(TrajectoryAnalyzerTests, ProgressCallbackIsCalled) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
  cell.addAtom("H", {0.5, 0.5, 0.5});

  correlation::core::Trajectory trajectory;
  trajectory.addFrame(cell);

  real_t const neighbor_cutoff = 2.0;
  BondCutoffMatrix const bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(1.1)}},
  };

  bool callback_called = false;
  float progress_val = 0.0F;
  std::string progress_msg;

  const auto callback = [&](float progress, const std::string &message) {
    callback_called = true;
    progress_val = progress;
    progress_msg = message;
  };

  TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs, StartFrame{0},
                                    EndFrame{1}, true, callback);

  EXPECT_TRUE(callback_called);
  EXPECT_EQ(progress_val, 1.0F);
  EXPECT_EQ(progress_msg, "TrajectoryAnalyzer initialized.");
}

TEST(TrajectoryAnalyzerTests, CreateAnalyzerOutOfBoundsReturnsNullptr) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
  cell.addAtom("H", {0.5, 0.5, 0.5});

  correlation::core::Trajectory trajectory;
  trajectory.addFrame(cell); // 1 frame total

  real_t const neighbor_cutoff = 2.0;
  BondCutoffMatrix const bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(1.1)}},
  };

  TrajectoryAnalyzer const analyzer(trajectory, neighbor_cutoff, bond_cutoffs);

  // Index 0 is valid
  const auto analyzer_ptr = analyzer.createAnalyzer(0);
  EXPECT_NE(analyzer_ptr, nullptr);

  // Index 1 is out of bounds
  const auto analyzer_invalid = analyzer.createAnalyzer(1);
  EXPECT_EQ(analyzer_invalid, nullptr);
}

namespace {

void verifySingleBinVariance(const Histogram &gr_hist,
                             const std::vector<std::vector<real_t>> &frame_totals, size_t idx,
                             bool &found_nonzero_var) {
  const double mean_ref =
      (static_cast<double>(frame_totals[0][idx]) + static_cast<double>(frame_totals[1][idx]) +
       static_cast<double>(frame_totals[2][idx])) /
      3.0;
  double sum_sq = 0.0;
  for (size_t frame_idx = 0; frame_idx < 3; ++frame_idx) {
    const double diff = static_cast<double>(frame_totals[frame_idx][idx]) - mean_ref;
    sum_sq += diff * diff;
  }
  const double var_ref = sum_sq / 2.0; // N - 1 = 2
  EXPECT_NEAR(gr_hist.partials.at("Total")[idx], static_cast<real_t>(mean_ref), 1e-4);
  EXPECT_NEAR(gr_hist.variances.at("Total")[idx], static_cast<real_t>(var_ref), 1e-3);
  EXPECT_GE(gr_hist.smoothed_variances.at("Total")[idx], static_cast<real_t>(0.0));
  if (var_ref > 1e-3) {
    found_nonzero_var = true;
  }
}

void verifyUnbiasedFrameVariance(const Histogram &gr_hist,
                                 const std::vector<std::vector<real_t>> &frame_totals) {
  EXPECT_EQ(gr_hist.compute_count, 3);
  ASSERT_TRUE(gr_hist.variances.contains("Total"));
  ASSERT_TRUE(gr_hist.smoothed_variances.contains("Total"));
  EXPECT_EQ(gr_hist.variances.at("Total").size(), gr_hist.partials.at("Total").size());
  bool found_nonzero_var = false;
  for (size_t i = 0; i < gr_hist.bins.size(); ++i) {
    verifySingleBinVariance(gr_hist, frame_totals, i, found_nonzero_var);
  }
  EXPECT_TRUE(found_nonzero_var);
}

void verifyScaledVariance(DistributionFunctions &dist_fn) {
  dist_fn.scale(static_cast<real_t>(2.0));
  EXPECT_NEAR(dist_fn.getHistogram("test").partials.at("Total")[0], 24.0, 1e-5);
  EXPECT_NEAR(dist_fn.getHistogram("test").variances.at("Total")[0], 32.0, 1e-5);
}

void verifyAddedAndScaledVariance(DistributionFunctions &dist_fn) {
  const auto &hist = dist_fn.getHistogram("test");
  ASSERT_TRUE(hist.variances.contains("Total"));
  EXPECT_EQ(hist.compute_count, 3);
  EXPECT_NEAR(hist.partials.at("Total")[0], 12.0, 1e-5);
  EXPECT_NEAR(hist.variances.at("Total")[0], 8.0, 1e-5);
  EXPECT_NEAR(hist.partials.at("Total")[1], 30.0, 1e-5);
  EXPECT_NEAR(hist.variances.at("Total")[1], 0.0, 1e-5);
  verifyScaledVariance(dist_fn);
}

} // namespace

TEST(TrajectoryAnalyzerTests, ComputeMeanCalculatesUnbiasedTrajectoryVariance) {
  const auto make_dimer_cell = [](real_t sep) {
    correlation::core::Cell cell;
    cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
    cell.addAtom("Ar",
                 {static_cast<real_t>(1.0), static_cast<real_t>(1.0), static_cast<real_t>(1.0)});
    cell.addAtom(
        "Ar", {static_cast<real_t>(1.0) + sep, static_cast<real_t>(1.0), static_cast<real_t>(1.0)});
    return cell;
  };

  correlation::core::Trajectory traj;
  traj.addFrame(make_dimer_cell(static_cast<real_t>(2.0)));
  traj.addFrame(make_dimer_cell(static_cast<real_t>(2.5)));
  traj.addFrame(make_dimer_cell(static_cast<real_t>(3.0)));
  traj.precomputeBondCutoffs();

  AnalysisSettings settings;
  settings.r_max = static_cast<real_t>(5.0);
  settings.r_bin_width = static_cast<real_t>(0.5);
  settings.smoothing = true;
  settings.smoothing_sigma = static_cast<real_t>(0.2);
  settings.active_calculators = {{"RDF", true}};

  const TrajectoryAnalyzer analyzer(traj, settings.r_max, traj.getBondCutoffsSQ());
  auto mean_df = DistributionFunctions::computeMean(traj, analyzer, 0, settings);
  ASSERT_NE(mean_df, nullptr);
  ASSERT_TRUE(mean_df->hasHistogram("g_r"));

  std::vector<std::vector<real_t>> frame_totals;
  for (size_t frame_idx = 0; frame_idx < 3; ++frame_idx) {
    DistributionFunctions single(traj.getFrame(frame_idx), settings.r_max, traj.getBondCutoffsSQ());
    single.calculateRDF({.r_max = settings.r_max, .r_bin_width = settings.r_bin_width});
    frame_totals.push_back(single.getHistogram("g_r").partials.at("Total"));
  }
  verifyUnbiasedFrameVariance(mean_df->getHistogram("g_r"), frame_totals);

  // Single-frame trajectory must leave variances empty
  correlation::core::Trajectory single_traj;
  single_traj.addFrame(make_dimer_cell(static_cast<real_t>(2.0)));
  single_traj.precomputeBondCutoffs();
  const TrajectoryAnalyzer single_analyzer(single_traj, settings.r_max,
                                           single_traj.getBondCutoffsSQ());
  auto single_df = DistributionFunctions::computeMean(single_traj, single_analyzer, 0, settings);
  ASSERT_NE(single_df, nullptr);
  EXPECT_TRUE(single_df->getHistogram("g_r").variances.empty());
}

TEST(TrajectoryAnalyzerTests, AddNormalizeAndScalePreserveVarianceMath) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10, 10, 10, 90, 90, 90});
  cell.addAtom("Ar",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});

  const auto make_df = [&](real_t val0, real_t val1) {
    DistributionFunctions dist_fn(cell);
    Histogram hist;
    hist.bins = {static_cast<real_t>(1.0), static_cast<real_t>(2.0)};
    hist.partials["Total"] = {val0, val1};
    hist.compute_count = 1;
    dist_fn.addHistogram("test", std::move(hist));
    return dist_fn;
  };

  auto df1 = make_df(static_cast<real_t>(2.0), static_cast<real_t>(10.0));
  const auto df2 = make_df(static_cast<real_t>(4.0), static_cast<real_t>(10.0));
  const auto df3 = make_df(static_cast<real_t>(6.0), static_cast<real_t>(10.0));

  df1.add(df2);
  df1.add(df3);
  verifyAddedAndScaledVariance(df1);
}

} // namespace correlation::analysis
