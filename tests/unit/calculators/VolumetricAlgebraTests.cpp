/**
 * @file VolumetricAlgebraTests.cpp
 * @brief Unit tests for Charge Density Difference (EDD), ESP colormap, and HOMO/LUMO extraction.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/VolumetricAlgebra.hpp"

#include <gtest/gtest.h>

namespace correlation::calculators::volumetric {
namespace {

core::Cell makeCubeCell(double side) {
  return core::Cell({static_cast<real_t>(side), static_cast<real_t>(side),
                     static_cast<real_t>(side), static_cast<real_t>(90.0),
                     static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
}

TEST(VolumetricAlgebraTests, ChargeDensityDifferenceConservesNetZeroIntegral) {
  const auto cell = makeCubeCell(4.0); // volume = 64 A^3, 8 voxels -> voxel_vol = 8 A^3
  const std::array<std::size_t, 3> dims{2U, 2U, 2U};

  const core::VolumetricGrid rho_a(cell, dims, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, "a",
                                   "e/A^3");
  const core::VolumetricGrid rho_b(cell, dims, {0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5}, "b",
                                   "e/A^3");
  // Redistribution: +0.25 on 4 voxels, -0.25 on 4 voxels -> net integral == 0.0
  const core::VolumetricGrid rho_ab(cell, dims, {1.75, 1.75, 1.75, 1.75, 1.25, 1.25, 1.25, 1.25},
                                    "ab", "e/A^3");

  const auto edd = VolumetricAlgebra::chargeDensityDifference(rho_ab, rho_a, rho_b);
  ASSERT_TRUE(edd.has_value()) << edd.error();
  EXPECT_NEAR(edd->net_integral_e, 0.0, 1e-12);
  EXPECT_NEAR(edd->accumulation_e, 4.0 * 0.25 * 8.0, 1e-12);
  EXPECT_NEAR(edd->depletion_e, -4.0 * 0.25 * 8.0, 1e-12);
  EXPECT_EQ(edd->planar_average_c.size(), 2U);
}

TEST(VolumetricAlgebraTests, EspColormapAndMappedVertices) {
  const auto cold = VolumetricAlgebra::mapScalarToDivergingRgb(-1.0, -1.0, 1.0);
  const auto mid = VolumetricAlgebra::mapScalarToDivergingRgb(0.0, -1.0, 1.0);
  const auto hot = VolumetricAlgebra::mapScalarToDivergingRgb(1.0, -1.0, 1.0);
  EXPECT_GT(cold[2], cold[0]); // Blue dominant
  EXPECT_NEAR(mid[0], mid[1], 1e-5F);
  EXPECT_GT(hot[0], hot[2]); // Red dominant

  const auto cell = makeCubeCell(4.0);
  const core::VolumetricGrid esp(cell, {2U, 2U, 2U}, {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0},
                                 "esp", "eV");
  IsosurfaceMesh iso;
  iso.vertices.push_back({0.0, 0.0, 0.0});
  iso.vertices.push_back({0.0, 0.0, 2.0});
  const auto colors = VolumetricAlgebra::sampleMappedColors(iso, esp, -1.0, 1.0);
  ASSERT_EQ(colors.size(), 2U);
  EXPECT_GT(colors[0][2], colors[0][0]);
  EXPECT_GT(colors[1][0], colors[1][2]);
}

TEST(VolumetricAlgebraTests, ExtractsHomoLumoGap) {
  results::ElectronicBands bands;
  bands.num_spins = 1;
  bands.num_kpoints = 2;
  bands.num_bands = 4;
  bands.fermi_energy_ev = 0.0;
  bands.eigenvalues_ev = {-3.0, -0.5, 1.2, 4.0, -2.8, -0.4, 0.9, 3.8};

  const auto frontier = VolumetricAlgebra::extractFrontierOrbitals(bands);
  ASSERT_TRUE(frontier.has_value()) << frontier.error();
  EXPECT_EQ(frontier->homo_band_index, 1);
  EXPECT_EQ(frontier->lumo_band_index, 2);
  EXPECT_NEAR(frontier->homo_ev, -0.4, 1e-9);
  EXPECT_NEAR(frontier->lumo_ev, 0.9, 1e-9);
  EXPECT_NEAR(frontier->gap_ev, 1.3, 1e-9);
  EXPECT_FALSE(frontier->is_metallic);
}

} // namespace
} // namespace correlation::calculators::volumetric
