/**
 * @file VolumetricGridTests.cpp
 * @brief Unit tests for VolumetricGrid indexing, trilinear sampling, integration, and planar averages.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/VolumetricGrid.hpp"
#include "math/Constants.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace correlation::core {

TEST(VolumetricGridTests, ConstantFieldIntegrationAndInterpolation) {
  Cell cell({static_cast<real_t>(4.0), static_cast<real_t>(5.0), static_cast<real_t>(6.0),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kRho = 2.5;
  std::vector<double> vals(size_t{4} * size_t{5} * size_t{6}, kRho);
  VolumetricGrid grid(cell, {4, 5, 6}, std::move(vals), "charge_density", "e/A^3");

  EXPECT_NEAR(grid.voxelVolume(), 1.0, 1e-6);
  EXPECT_NEAR(grid.integrate(), kRho * 120.0, 1e-5);
  EXPECT_DOUBLE_EQ(grid.minValue(), kRho);
  EXPECT_DOUBLE_EQ(grid.maxValue(), kRho);

  // Wrapped fractional sampling (negative and > 1.0)
  EXPECT_NEAR(grid.sampleFractional(-0.25, 1.37, 2.81), kRho, 1e-12);
  EXPECT_NEAR(grid.sampleCartesian({static_cast<real_t>(1.5), static_cast<real_t>(2.5),
                                    static_cast<real_t>(3.5)}),
              kRho, 1e-6);
}

TEST(VolumetricGridTests, PlanarAverageRecoversZProfile) {
  Cell cell({static_cast<real_t>(4.0), static_cast<real_t>(4.0), static_cast<real_t>(8.0),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  VolumetricGrid grid(cell, {4, 4, 16}, "potential", "eV");
  for (size_t ix = 0; ix < 4; ++ix) {
    for (size_t iy = 0; iy < 4; ++iy) {
      for (size_t iz = 0; iz < 16; ++iz) {
        const double z_frac = static_cast<double>(iz) / 16.0;
        grid.at(ix, iy, iz) = std::sin(2.0 * std::numbers::pi * z_frac);
      }
    }
  }

  const auto prof_z = grid.planarAverage(2);
  ASSERT_EQ(prof_z.size(), 16U);
  for (size_t iz = 0; iz < 16; ++iz) {
    const double expected = std::sin(2.0 * std::numbers::pi * static_cast<double>(iz) / 16.0);
    EXPECT_NEAR(prof_z[iz], expected, 1e-12);
  }

  const auto prof_x = grid.planarAverage(0);
  ASSERT_EQ(prof_x.size(), 4U);
  for (double val : prof_x) {
    EXPECT_NEAR(val, 0.0, 1e-12);
  }
}

TEST(VolumetricGridTests, DifferenceAndErrorHandling) {
  Cell cell({static_cast<real_t>(3.0), static_cast<real_t>(3.0), static_cast<real_t>(3.0),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  VolumetricGrid a(cell, {2, 2, 2}, std::vector<double>(8, 5.0), "a");
  VolumetricGrid b(cell, {2, 2, 2}, std::vector<double>(8, 2.0), "b");
  VolumetricGrid c(cell, {3, 2, 2}, "c");

  const auto diff = a.difference(b, "delta");
  ASSERT_TRUE(diff.has_value());
  EXPECT_EQ(diff->name(), "delta");
  EXPECT_DOUBLE_EQ(diff->at(0, 0, 0), 3.0);

  EXPECT_FALSE(a.difference(c).has_value());
  EXPECT_THROW((void)a.at(2, 0, 0), std::out_of_range);
  EXPECT_THROW((void)VolumetricGrid(cell, {0, 2, 2}), std::invalid_argument);
}

} // namespace correlation::core
