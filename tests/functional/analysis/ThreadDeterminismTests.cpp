// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file ThreadDeterminismTests.cpp
 * @brief Multi-threaded determinism tests verifying oneTBB parallel consistency across thread
 * counts.
 */

#include "analysis/DistributionFunctions.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/SteinhardtCalculator.hpp"
#include "calculators/scattering/StructureFactorCalculator.hpp"
#include "calculators/spatial/CNCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"

#include "../../CrystalTestHelper.hpp"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <string_view>
#include <tbb/task_arena.h>
#include <utility>
#include <vector>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::analysis::DistributionFunctions;
using correlation::analysis::StructureAnalyzer;
using correlation::calculators::CNCalculator;
using correlation::calculators::SteinhardtCalculator;
using correlation::calculators::StructureFactorCalculator;
using correlation::core::Cell;
using correlation::core::Trajectory;

/// Executes a callable inside an isolated tbb::task_arena with a specified thread count.
template <typename Func> decltype(auto) runInArena(int num_threads, Func &&func) {
  tbb::task_arena arena(num_threads);
  return arena.execute(std::forward<Func>(func));
}

/// Asserts that two histogram partials are numerically identical within allowed relative tolerance.
void assertHistogramsMatch(const std::vector<real_t> &baseline, const std::vector<real_t> &target,
                           double max_rel_err) {
  ASSERT_EQ(baseline.size(), target.size());
  for (std::size_t i = 0; i < baseline.size(); ++i) {
    auto const baseline_val = static_cast<double>(baseline[i]);
    auto const target_val = static_cast<double>(target[i]);
    double const abs_err = std::abs(baseline_val - target_val);
    double const denom = std::max(std::abs(baseline_val), 1e-12);
    double const rel_err = abs_err / denom;
    EXPECT_LE(rel_err, max_rel_err) << "Bin " << i << ": Baseline=" << baseline_val
                                    << ", Target=" << target_val << ", RelError=" << rel_err;
  }
}

/// Asserts that two discrete histogram partials are bitwise identical across threads.
void assertDiscreteHistogramsEqual(const std::vector<real_t> &baseline,
                                   const std::vector<real_t> &target, int thread_count) {
  ASSERT_EQ(baseline.size(), target.size());
  for (std::size_t i = 0; i < baseline.size(); ++i) {
    EXPECT_DOUBLE_EQ(static_cast<double>(target[i]), static_cast<double>(baseline[i]))
        << "Mismatch at bin " << i << " with " << thread_count << " threads";
  }
}

class ThreadDeterminismTests : public ::testing::Test {
protected:
  static constexpr double REDUCTION_REL_TOL = 1e-6;
  std::vector<int> thread_counts_{1, 2, 4};
};

} // namespace

TEST_F(ThreadDeterminismTests, CoordinationNumberDeterminismAcrossThreads) {
  // Dense BCC Iron supercell (3x3x3 unit cells = 54 atoms)
  constexpr auto LAT_A = static_cast<real_t>(2.8665);
  Cell cell = crystals::createBCCCell(LAT_A, "Fe", 3, 3, 3);

  constexpr auto CUTOFF = static_cast<real_t>(3.1);

  std::vector<real_t> baseline_cn;

  for (const int threads : thread_counts_) {
    Trajectory traj;
    traj.addFrame(cell);
    traj.precomputeBondCutoffs();

    auto hist = runInArena(threads, [&] {
      StructureAnalyzer const analyzer(cell, CUTOFF, traj.getBondCutoffsSQ());
      return CNCalculator::calculate(cell, &analyzer);
    });

    ASSERT_TRUE(hist.partials.contains("Fe-Fe"));
    const auto &partial = hist.partials.at("Fe-Fe");

    if (baseline_cn.empty()) {
      baseline_cn = partial;
    } else {
      assertDiscreteHistogramsEqual(baseline_cn, partial, threads);
    }
  }
}

TEST_F(ThreadDeterminismTests, RDFDeterminismAcrossThreads) {
  // FCC Copper supercell (3x3x3 unit cells = 108 atoms)
  constexpr auto LAT_A = static_cast<real_t>(3.615);
  Cell cell = crystals::createFCCCell(LAT_A, "Cu", 3, 3, 3);

  constexpr auto MAX_R = static_cast<real_t>(5.0);

  std::vector<real_t> baseline_gr;

  for (const int threads : thread_counts_) {
    Trajectory traj;
    traj.addFrame(cell);
    traj.precomputeBondCutoffs();

    DistributionFunctions dists(cell, MAX_R, traj.getBondCutoffsSQ());

    runInArena(threads, [&] {
      dists.calculateRDF({.r_max = MAX_R, .r_bin_width = static_cast<real_t>(0.02)});
    });

    const auto &hist = dists.getHistogram("g_r");
    ASSERT_TRUE(hist.partials.contains("Cu-Cu"));
    const auto &partial = hist.partials.at("Cu-Cu");

    if (baseline_gr.empty()) {
      baseline_gr = partial;
    } else {
      assertHistogramsMatch(baseline_gr, partial, REDUCTION_REL_TOL);
    }
  }
}

TEST_F(ThreadDeterminismTests, PADDeterminismAcrossThreads) {
  // Diamond Silicon supercell (2x2x2 = 64 atoms)
  constexpr auto LAT_A = static_cast<real_t>(5.43);
  Cell cell = crystals::createDiamondCell(LAT_A, "Si", 2, 2, 2);

  constexpr auto CUTOFF = static_cast<real_t>(2.60);

  std::vector<real_t> baseline_pad;

  for (const int threads : thread_counts_) {
    Trajectory traj;
    traj.addFrame(cell);
    traj.precomputeBondCutoffs();

    DistributionFunctions dists(cell, CUTOFF, traj.getBondCutoffsSQ());

    runInArena(threads, [&] { dists.calculatePAD(static_cast<real_t>(0.2)); });

    const auto &hist = dists.getHistogram("PAD");
    ASSERT_TRUE(hist.partials.contains("Si-Si-Si"));
    const auto &partial = hist.partials.at("Si-Si-Si");

    if (baseline_pad.empty()) {
      baseline_pad = partial;
    } else {
      assertHistogramsMatch(baseline_pad, partial, REDUCTION_REL_TOL);
    }
  }
}

TEST_F(ThreadDeterminismTests, StructureFactorDeterminismAcrossThreads) {
  // BCC Iron supercell (3x3x3 unit cells = 54 atoms)
  constexpr auto LAT_A = static_cast<real_t>(2.8665);
  Cell cell = crystals::createBCCCell(LAT_A, "Fe", 3, 3, 3);

  std::vector<real_t> baseline_sq;

  for (const int threads : thread_counts_) {
    DistributionFunctions dists(cell);
    StructureFactorCalculator calc;
    analysis::AnalysisSettings settings;
    settings.q_max = static_cast<real_t>(6.0);
    settings.q_bin_width = static_cast<real_t>(0.05);

    runInArena(threads, [&] { calc.calculateFrame(dists, settings); });

    const auto &hist = dists.getHistogram("S_q");
    ASSERT_TRUE(hist.partials.contains("Total"));
    const auto &partial = hist.partials.at("Total");

    if (baseline_sq.empty()) {
      baseline_sq = partial;
    } else {
      assertHistogramsMatch(baseline_sq, partial, REDUCTION_REL_TOL);
    }
  }
}

TEST_F(ThreadDeterminismTests, SteinhardtOrderParametersDeterminismAcrossThreads) {
  // FCC Copper supercell (2x2x2 = 32 atoms)
  constexpr auto LAT_A = static_cast<real_t>(3.615);
  Cell cell = crystals::createFCCCell(LAT_A, "Cu", 2, 2, 2);

  constexpr auto CUTOFF = static_cast<real_t>(2.8);

  std::vector<real_t> baseline_q6;

  for (const int threads : thread_counts_) {
    Trajectory traj;
    traj.addFrame(cell);
    traj.precomputeBondCutoffs();

    auto hists = runInArena(threads, [&] {
      StructureAnalyzer const analyzer(cell, CUTOFF, traj.getBondCutoffsSQ());
      return SteinhardtCalculator::calculate(cell, &analyzer);
    });

    ASSERT_TRUE(hists.contains("Q6"));
    const auto &q6_data = hists.at("Q6").partials.at("Total");

    if (baseline_q6.empty()) {
      baseline_q6 = q6_data;
    } else {
      assertHistogramsMatch(baseline_q6, q6_data, REDUCTION_REL_TOL);
    }
  }
}

namespace {

struct FrameDeterminismSpec {
  std::string_view calc_name;
  std::string_view hist_name;
  std::string_view partial_key;
  real_t cutoff;
};

void verifyFrameDeterminism(const Cell &cell, const FrameDeterminismSpec &spec,
                            const std::vector<int> &thread_counts, double rel_tol) {
  const auto *calc = calculators::CalculatorFactory::instance().getCalculator(spec.calc_name);
  ASSERT_NE(calc, nullptr) << "Calculator not found: " << spec.calc_name;

  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  analysis::AnalysisSettings settings;
  settings.r_max = static_cast<real_t>(5.0);
  settings.r_bin_width = static_cast<real_t>(0.05);
  settings.q_max = static_cast<real_t>(6.0);
  settings.q_bin_width = static_cast<real_t>(0.1);
  settings.lef_cutoff = spec.cutoff;

  std::vector<real_t> baseline;
  for (const int threads : thread_counts) {
    DistributionFunctions dists(cell, spec.cutoff, traj.getBondCutoffsSQ());
    runInArena(threads, [&] { calc->calculateFrame(dists, settings); });

    const auto &hist = dists.getHistogram(std::string(spec.hist_name));
    ASSERT_TRUE(hist.partials.contains(std::string(spec.partial_key)))
        << spec.calc_name << " missing partial " << spec.partial_key;
    const auto &vals = hist.partials.at(std::string(spec.partial_key));
    if (baseline.empty()) {
      baseline = vals;
    } else {
      assertHistogramsMatch(baseline, vals, rel_tol);
    }
  }
}

Trajectory makeSyntheticDynamicsTrajectory() {
  Trajectory traj;
  traj.setTimeStep(static_cast<real_t>(1.0));
  const Cell base = crystals::createFCCCell(static_cast<real_t>(3.615), "Cu", 2, 2, 2);
  for (int frame_idx = 0; frame_idx < 12; ++frame_idx) {
    Cell frame = base;
    const auto t_val = static_cast<double>(frame_idx);
    for (std::size_t atom_idx = 0; atom_idx < frame.atomCount(); ++atom_idx) {
      const double phase = 0.3 * t_val + 0.2 * static_cast<double>(atom_idx);
      frame.atoms()[atom_idx].setPosition(
          frame.atoms()[atom_idx].position() +
          math::Vector3<real_t>{static_cast<real_t>(0.04 * t_val + 0.02 * std::sin(phase)),
                                static_cast<real_t>(0.02 * std::cos(phase)),
                                static_cast<real_t>(-0.01 * t_val)});
    }
    traj.addFrame(frame);
  }
  traj.calculateVelocities();
  traj.precomputeBondCutoffs();
  return traj;
}

void verifyTrajectoryDeterminism(const Trajectory &traj, std::string_view calc_name,
                                 std::string_view hist_name, const std::vector<int> &thread_counts,
                                 double rel_tol) {
  const auto *calc = calculators::CalculatorFactory::instance().getCalculator(calc_name);
  ASSERT_NE(calc, nullptr) << "Calculator not found: " << calc_name;
  const analysis::AnalysisSettings settings;

  std::vector<real_t> baseline;
  for (const int threads : thread_counts) {
    DistributionFunctions dists(traj.getFrame(0), static_cast<real_t>(3.0),
                                traj.getBondCutoffsSQ());
    runInArena(threads, [&] { calc->calculateTrajectory(dists, traj, settings); });
    const auto &hist = dists.getHistogram(std::string(hist_name));
    ASSERT_TRUE(hist.partials.contains("Total")) << calc_name << " missing Total";
    const auto &vals = hist.partials.at("Total");
    if (baseline.empty()) {
      baseline = vals;
    } else {
      assertHistogramsMatch(baseline, vals, rel_tol);
    }
  }
}

} // namespace

TEST_F(ThreadDeterminismTests, ExtendedFrameCalculatorsDeterminismAcrossThreads) {
  const Cell cu_fcc = crystals::createFCCCell(static_cast<real_t>(3.615), "Cu", 3, 3, 3);
  const Cell si_dia = crystals::createDiamondCell(static_cast<real_t>(5.43), "Si", 2, 2, 2);

  verifyFrameDeterminism(cu_fcc,
                         {.calc_name = "CNA",
                          .hist_name = "CNA",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(3.1)},
                         thread_counts_, REDUCTION_REL_TOL);
  verifyFrameDeterminism(cu_fcc,
                         {.calc_name = "Voronoi",
                          .hist_name = "voronoi_volume",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(3.1)},
                         thread_counts_, REDUCTION_REL_TOL);
  verifyFrameDeterminism(cu_fcc,
                         {.calc_name = "XRD",
                          .hist_name = "XRD",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(5.0)},
                         thread_counts_, REDUCTION_REL_TOL);
  verifyFrameDeterminism(cu_fcc,
                         {.calc_name = "LEF",
                          .hist_name = "LEF",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(4.5)},
                         thread_counts_, REDUCTION_REL_TOL);
  verifyFrameDeterminism(si_dia,
                         {.calc_name = "q_tet",
                          .hist_name = "Q_tet",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(2.6)},
                         thread_counts_, REDUCTION_REL_TOL);
  verifyFrameDeterminism(si_dia,
                         {.calc_name = "RD",
                          .hist_name = "RD",
                          .partial_key = "Total",
                          .cutoff = static_cast<real_t>(2.6)},
                         thread_counts_, REDUCTION_REL_TOL);
}

TEST_F(ThreadDeterminismTests, TemporalCalculatorsDeterminismAcrossThreads) {
  const Trajectory traj = makeSyntheticDynamicsTrajectory();
  verifyTrajectoryDeterminism(traj, "MSD", "MSD", thread_counts_, REDUCTION_REL_TOL);
  verifyTrajectoryDeterminism(traj, "VACF", "VACF", thread_counts_, REDUCTION_REL_TOL);

  const auto *vacf_calc = calculators::CalculatorFactory::instance().getCalculator("VACF");
  const auto *vdos_calc = calculators::CalculatorFactory::instance().getCalculator("VDOS");
  ASSERT_NE(vacf_calc, nullptr);
  ASSERT_NE(vdos_calc, nullptr);
  const analysis::AnalysisSettings settings;
  std::vector<real_t> baseline_vdos;
  for (const int threads : thread_counts_) {
    DistributionFunctions dists(traj.getFrame(0), static_cast<real_t>(3.0),
                                traj.getBondCutoffsSQ());
    runInArena(threads, [&] {
      vacf_calc->calculateTrajectory(dists, traj, settings);
      vdos_calc->calculateTrajectory(dists, traj, settings);
    });
    const auto &vals = dists.getHistogram("VDOS").partials.at("Total");
    if (baseline_vdos.empty()) {
      baseline_vdos = vals;
    } else {
      assertHistogramsMatch(baseline_vdos, vals, REDUCTION_REL_TOL);
    }
  }
}

} // namespace correlation::testing
