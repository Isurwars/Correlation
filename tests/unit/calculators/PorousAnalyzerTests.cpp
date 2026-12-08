/**
 * @file PorousAnalyzerTests.cpp
 * @brief Analytical validation tests for PorousAnalyzer (SC sphere-packing LCD/PLD, 1D cylindrical
 * nanopore dimensionality & tortuosity, and Gelb-Gubbins PSD invariants).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/spatial/PorousAnalyzer.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

#include <cmath>

using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::math;
using correlation::real_t;

namespace {

[[nodiscard]] Vector3<real_t> vec3r(double x_val, double y_val, double z_val) noexcept {
  return {static_cast<real_t>(x_val), static_cast<real_t>(y_val), static_cast<real_t>(z_val)};
}

} // namespace

TEST(PorousAnalyzerTests, FactoryRegistersPorousAnalyzer) {
  EXPECT_NE(CalculatorFactory::instance().getCalculator("PorousAnalyzer"), nullptr);
}

TEST(PorousAnalyzerTests, SimpleCubicSpherePackingMatchesAnalyticalLcdPldAnd3DPercolation) {
  // Simple cubic lattice a = 10.0 A with single sphere R = 3.0 A at (0, 0, 0).
  // Analytical LCD at body center (5, 5, 5):  2 * (sqrt(3)/2 * 10 - 3) = 11.3205 A
  // Analytical PLD at face center (5, 5, 0):  2 * (sqrt(2)/2 * 10 - 3) =  8.1421 A
  Cell cell(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 10.0, 0.0), vec3r(0.0, 0.0, 10.0));
  cell.addAtom("C", vec3r(0.0, 0.0, 0.0));

  PorousAnalysisParams params;
  params.custom_radii["C"] = 3.0F;
  params.probe_radius = 1.28F;
  params.grid_spacing = 0.25F;
  params.max_grid_dim = 48U;
  params.psd_bins = 40U;

  const auto res = PorousAnalyzer::analyze(cell, params);
  const double expected_lcd = 2.0 * ((0.5 * std::sqrt(3.0) * 10.0) - 3.0);
  const double expected_pld = 2.0 * ((0.5 * std::sqrt(2.0) * 10.0) - 3.0);

  EXPECT_NEAR(res.lcd_ang, expected_lcd, 0.45);
  EXPECT_NEAR(res.pld_ang, expected_pld, 0.45);
  EXPECT_GE(res.dif_ang, res.pld_ang);
  EXPECT_EQ(res.channel_dimensionality, 3);
  EXPECT_TRUE(res.percolates_axis[0]);
  EXPECT_TRUE(res.percolates_axis[1]);
  EXPECT_TRUE(res.percolates_axis[2]);
  EXPECT_NEAR(res.tortuosity[0], 1.0, 0.05);
  EXPECT_NEAR(res.tortuosity[1], 1.0, 0.05);
  EXPECT_NEAR(res.tortuosity[2], 1.0, 0.05);
  EXPECT_GT(res.channel_skeleton.size(), 10U);
  ASSERT_FALSE(res.cumulative_psd_histogram.partials.at("Total").empty());
  EXPECT_NEAR(res.cumulative_psd_histogram.partials.at("Total").front(), 1.0, 1e-3);
}

namespace {

Cell buildCylindricalNanoporeCell() {
  Cell cell(vec3r(12.0, 0.0, 0.0), vec3r(0.0, 12.0, 0.0), vec3r(0.0, 0.0, 10.0));
  for (int x_idx = 0; x_idx < 6; ++x_idx) {
    for (int y_idx = 0; y_idx < 6; ++y_idx) {
      const double pos_x = (static_cast<double>(x_idx) + 0.5) * 2.0;
      const double pos_y = (static_cast<double>(y_idx) + 0.5) * 2.0;
      if (std::hypot(pos_x - 6.0, pos_y - 6.0) < 4.5) {
        continue; // Carve cylindrical channel along Z
      }
      for (int z_idx = 0; z_idx < 5; ++z_idx) {
        cell.addAtom("C", vec3r(pos_x, pos_y, (static_cast<double>(z_idx) + 0.5) * 2.0));
      }
    }
  }
  return cell;
}

} // namespace

TEST(PorousAnalyzerTests, CylindricalNanoporeHas1DPercolationAndUnitTortuosity) {
  // Dense framework wall around a straight 1D cylindrical pore along Z (radius ~3.5 A)
  const Cell cell = buildCylindricalNanoporeCell();

  PorousAnalysisParams params;
  params.probe_gas = ProbeGas::Helium;
  params.grid_spacing = 0.40F;
  params.max_grid_dim = 32U;
  params.compute_psd = false;

  const auto res = PorousAnalyzer::analyze(cell, params);
  EXPECT_EQ(res.channel_dimensionality, 1);
  EXPECT_FALSE(res.percolates_axis[0]);
  EXPECT_FALSE(res.percolates_axis[1]);
  EXPECT_TRUE(res.percolates_axis[2]);
  EXPECT_NEAR(res.tortuosity[2], 1.0, 0.05);
  EXPECT_GT(res.pld_ang, 2.5);
}
