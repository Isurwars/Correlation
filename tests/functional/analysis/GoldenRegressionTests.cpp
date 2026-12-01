// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file GoldenRegressionTests.cpp
 * @brief JSON golden-file regression tests across spatial, order, scattering, and temporal
 * calculators.
 */

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"

#include "../../CrystalTestHelper.hpp"
#include "../../GoldenTestHelper.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <initializer_list>
#include <map>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::analysis::AnalysisSettings;
using correlation::analysis::DistributionFunctions;
using correlation::calculators::CalculatorFactory;
using correlation::core::Cell;
using correlation::core::Trajectory;

AnalysisSettings makeGoldenSettings() {
  AnalysisSettings settings;
  settings.r_max = static_cast<real_t>(5.0);
  settings.r_bin_width = static_cast<real_t>(0.1);
  settings.q_max = static_cast<real_t>(6.0);
  settings.q_bin_width = static_cast<real_t>(0.2);
  settings.r_int_max = static_cast<real_t>(5.0);
  settings.angle_bin_width = static_cast<real_t>(7.0);
  settings.dihedral_bin_width = static_cast<real_t>(10.0);
  settings.lef_cutoff = static_cast<real_t>(4.5);
  return settings;
}

void runFrameCalculators(DistributionFunctions &dists, const AnalysisSettings &settings,
                         std::initializer_list<std::string_view> names) {
  for (const std::string_view name : names) {
    const auto *calc = CalculatorFactory::instance().getCalculator(name);
    ASSERT_NE(calc, nullptr) << "Calculator not registered: " << name;
    calc->calculateFrame(dists, settings);
  }
}

void runTrajectoryCalculators(DistributionFunctions &dists, const Trajectory &traj,
                              const AnalysisSettings &settings,
                              std::initializer_list<std::string_view> names) {
  for (const std::string_view name : names) {
    const auto *calc = CalculatorFactory::instance().getCalculator(name);
    ASSERT_NE(calc, nullptr) << "Calculator not registered: " << name;
    calc->calculateTrajectory(dists, traj, settings);
  }
}

Cell makeSeededDisorderedSiOCell(unsigned seed = 12345U) {
  constexpr double BOX = 14.0;
  constexpr std::size_t TARGET_ATOMS = 120;
  constexpr double MIN_DIST_SQ = 1.6 * 1.6;
  Cell cell({static_cast<real_t>(BOX), static_cast<real_t>(BOX), static_cast<real_t>(BOX),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  std::mt19937 gen{seed};
  std::uniform_real_distribution<double> uni(0.0, BOX);
  std::vector<std::array<double, 3>> placed;
  placed.reserve(TARGET_ATOMS);

  auto min_img = [](double delta) { return delta - BOX * std::round(delta / BOX); };
  while (placed.size() < TARGET_ATOMS) {
    const std::array<double, 3> cand{uni(gen), uni(gen), uni(gen)};
    const bool overlaps = std::ranges::any_of(placed, [&](const auto &other) {
      const double delta_x = min_img(cand[0] - other[0]);
      const double delta_y = min_img(cand[1] - other[1]);
      const double delta_z = min_img(cand[2] - other[2]);
      return (delta_x * delta_x + delta_y * delta_y + delta_z * delta_z) < MIN_DIST_SQ;
    });
    if (overlaps) {
      continue;
    }
    cell.addAtom(
        (placed.size() % 3 == 0) ? "O" : "Si",
        {static_cast<real_t>(cand[0]), static_cast<real_t>(cand[1]), static_cast<real_t>(cand[2])});
    placed.push_back(cand);
  }
  return cell;
}

Trajectory makeDeterministicSyntheticTrajectory() {
  Trajectory traj;
  traj.setTimeStep(static_cast<real_t>(1.0));
  const Cell base = crystals::createFCCCell(static_cast<real_t>(3.615), "Cu", 2, 2, 2);

  for (int frame_idx = 0; frame_idx < 20; ++frame_idx) {
    Cell frame = base;
    const auto t_val = static_cast<double>(frame_idx);
    for (std::size_t atom_idx = 0; atom_idx < frame.atomCount(); ++atom_idx) {
      const double phase = 0.35 * t_val + 0.25 * static_cast<double>(atom_idx);
      const math::Vector3<real_t> disp{
          static_cast<real_t>(0.05 * t_val + 0.04 * std::sin(phase)),
          static_cast<real_t>(0.03 * std::cos(phase * 1.3)),
          static_cast<real_t>(-0.02 * t_val + 0.03 * std::sin(phase * 0.7)),
      };
      frame.atoms()[atom_idx].setPosition(frame.atoms()[atom_idx].position() + disp);
    }
    traj.addFrame(frame);
  }
  traj.calculateVelocities();
  traj.precomputeBondCutoffs();
  return traj;
}

} // namespace

TEST(GoldenRegressionTests, FccCopperFrameBaseline) {
  const Cell cell = crystals::createFCCCell(static_cast<real_t>(3.615), "Cu", 2, 2, 2);
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  DistributionFunctions dists(cell, static_cast<real_t>(5.0), traj.getBondCutoffsSQ());
  runFrameCalculators(dists, makeGoldenSettings(),
                      {"RDF", "PAD", "CN", "SQ", "XRD", "Steinhardt", "CNA", "Voronoi", "LEF"});
  verifyOrUpdateGolden("fcc_cu_frame.json", captureGoldenSnapshot(dists));
}

TEST(GoldenRegressionTests, DiamondSiliconFrameBaseline) {
  const Cell cell = crystals::createDiamondCell(static_cast<real_t>(5.43), "Si", 2, 2, 2);
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  DistributionFunctions dists(cell, static_cast<real_t>(5.0), traj.getBondCutoffsSQ());
  runFrameCalculators(dists, makeGoldenSettings(),
                      {"RDF", "PAD", "CN", "SQ", "XRD", "Steinhardt", "q_tet", "RD"});
  verifyOrUpdateGolden("diamond_si_frame.json", captureGoldenSnapshot(dists));
}

TEST(GoldenRegressionTests, DisorderedSiOFrameBaseline) {
  const Cell cell = makeSeededDisorderedSiOCell();
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  DistributionFunctions dists(cell, static_cast<real_t>(5.0), traj.getBondCutoffsSQ());
  runFrameCalculators(dists, makeGoldenSettings(),
                      {"RDF", "PAD", "CN", "SQ", "XRD", "Steinhardt", "q_tet", "LEF", "Voronoi"});
  verifyOrUpdateGolden("disordered_sio_frame.json", captureGoldenSnapshot(dists));
}

TEST(GoldenRegressionTests, SyntheticTrajectoryTemporalBaseline) {
  const Trajectory traj = makeDeterministicSyntheticTrajectory();
  DistributionFunctions dists(traj.getFrame(0), static_cast<real_t>(3.2), traj.getBondCutoffsSQ());
  runTrajectoryCalculators(dists, traj, makeGoldenSettings(), {"MSD", "VACF", "VDOS"});

  const std::map<std::string, double> scalars{
      {"diffusion_msd", static_cast<double>(dists.getDiffusionCoefficientMSD())},
      {"diffusion_vacf", static_cast<double>(dists.getDiffusionCoefficientVACF())},
  };
  verifyOrUpdateGolden("synthetic_trajectory_temporal.json", captureGoldenSnapshot(dists, scalars));
}

} // namespace correlation::testing
