/**
 * @file VolumetricToolsTests.cpp
 * @brief Unit and scientific-validation tests for PlanarAverageCalculator, BaderAnalyzer,
 *        and IsosurfaceExtractor.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/BaderAnalyzer.hpp"
#include "calculators/volumetric/IsosurfaceExtractor.hpp"
#include "calculators/volumetric/PlanarAverageCalculator.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <numbers>
#include <tuple>
#include <vector>

namespace correlation::calculators::volumetric {
namespace {

core::Cell makeCubicCell(double length_a) {
  return core::Cell({static_cast<real_t>(length_a), static_cast<real_t>(length_a),
                     static_cast<real_t>(length_a), static_cast<real_t>(90.0),
                     static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
}

core::VolumetricGrid makeSlabPotentialGrid() {
  const core::Cell cell({static_cast<real_t>(4.0), static_cast<real_t>(4.0),
                         static_cast<real_t>(20.0), static_cast<real_t>(90.0),
                         static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr size_t GRID_NX = 4;
  constexpr size_t GRID_NY = 4;
  constexpr size_t GRID_NZ = 40;
  std::vector<double> values(GRID_NX * GRID_NY * GRID_NZ, 0.0);

  for (size_t ix = 0; ix < GRID_NX; ++ix) {
    for (size_t iy = 0; iy < GRID_NY; ++iy) {
      for (size_t iz = 0; iz < GRID_NZ; ++iz) {
        const double z_coord = static_cast<double>(iz) * 0.5;
        const double pot =
            (z_coord < 10.0) ? (-5.0 + 2.0 * std::cos(2.0 * std::numbers::pi * z_coord / 2.0))
                             : 4.5;
        values[(ix * GRID_NY + iy) * GRID_NZ + iz] = pot;
      }
    }
  }
  return {cell, {GRID_NX, GRID_NY, GRID_NZ}, std::move(values), "potential", "eV"};
}

std::tuple<core::VolumetricGrid, core::VolumetricGrid, core::VolumetricGrid>
makeConservationGrids() {
  const core::Cell cell = makeCubicCell(8.0);
  constexpr size_t DIM = 16;
  std::vector<double> rho_a(DIM * DIM * DIM, 0.0);
  std::vector<double> rho_b(DIM * DIM * DIM, 0.0);
  std::vector<double> rho_ab(DIM * DIM * DIM, 0.0);

  for (size_t ix = 0; ix < DIM; ++ix) {
    const double frac_x = static_cast<double>(ix) / static_cast<double>(DIM);
    for (size_t iy = 0; iy < DIM; ++iy) {
      const double frac_y = static_cast<double>(iy) / static_cast<double>(DIM);
      for (size_t iz = 0; iz < DIM; ++iz) {
        const double frac_z = static_cast<double>(iz) / static_cast<double>(DIM);
        const size_t idx = (ix * DIM + iy) * DIM + iz;
        rho_a[idx] = 1.0 + 0.5 * std::cos(2.0 * std::numbers::pi * frac_x);
        rho_b[idx] = 2.0 + 0.3 * std::sin(2.0 * std::numbers::pi * frac_y);
        rho_ab[idx] = rho_a[idx] + rho_b[idx] + 0.2 * std::sin(2.0 * std::numbers::pi * frac_z);
      }
    }
  }
  return {
      core::VolumetricGrid(cell, {DIM, DIM, DIM}, std::move(rho_a), "rho_a", "e/A^3"),
      core::VolumetricGrid(cell, {DIM, DIM, DIM}, std::move(rho_b), "rho_b", "e/A^3"),
      core::VolumetricGrid(cell, {DIM, DIM, DIM}, std::move(rho_ab), "rho_ab", "e/A^3"),
  };
}

core::VolumetricGrid makeAsymmetricDimerGrid() {
  core::Cell cell = makeCubicCell(10.0);
  cell.addAtom("O", {static_cast<real_t>(2.5), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  cell.addAtom("Mg",
               {static_cast<real_t>(7.5), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});

  constexpr size_t DIM = 24;
  std::vector<double> density(DIM * DIM * DIM, 0.0);
  constexpr double SIGMA = 0.75;
  const double norm_coeff = 1.0 / std::pow(2.0 * std::numbers::pi * SIGMA * SIGMA, 1.5);

  for (size_t ix = 0; ix < DIM; ++ix) {
    for (size_t iy = 0; iy < DIM; ++iy) {
      for (size_t iz = 0; iz < DIM; ++iz) {
        const math::Vector3<real_t> pos{
            static_cast<real_t>(static_cast<double>(ix) * 10.0 / static_cast<double>(DIM)),
            static_cast<real_t>(static_cast<double>(iy) * 10.0 / static_cast<double>(DIM)),
            static_cast<real_t>(static_cast<double>(iz) * 10.0 / static_cast<double>(DIM)),
        };
        const auto disp0 = cell.minimumImage(pos - cell.atoms()[0].position());
        const auto disp1 = cell.minimumImage(pos - cell.atoms()[1].position());
        const auto r0_sq = static_cast<double>(math::dot(disp0, disp0));
        const auto r1_sq = static_cast<double>(math::dot(disp1, disp1));
        density[(ix * DIM + iy) * DIM + iz] =
            norm_coeff * (6.0 * std::exp(-r0_sq / (2.0 * SIGMA * SIGMA)) +
                          2.0 * std::exp(-r1_sq / (2.0 * SIGMA * SIGMA)));
      }
    }
  }
  return {cell, {DIM, DIM, DIM}, std::move(density), "charge_density", "e/A^3"};
}

core::VolumetricGrid makeSphereGrid(double radius) {
  const core::Cell cell = makeCubicCell(10.0);
  constexpr size_t DIM = 24;
  std::vector<double> field(DIM * DIM * DIM, 0.0);

  for (size_t ix = 0; ix < DIM; ++ix) {
    const double pos_x = static_cast<double>(ix) * 10.0 / static_cast<double>(DIM) - 5.0;
    for (size_t iy = 0; iy < DIM; ++iy) {
      const double pos_y = static_cast<double>(iy) * 10.0 / static_cast<double>(DIM) - 5.0;
      for (size_t iz = 0; iz < DIM; ++iz) {
        const double pos_z = static_cast<double>(iz) * 10.0 / static_cast<double>(DIM) - 5.0;
        field[(ix * DIM + iy) * DIM + iz] =
            radius * radius - (pos_x * pos_x + pos_y * pos_y + pos_z * pos_z);
      }
    }
  }
  return {cell, {DIM, DIM, DIM}, std::move(field), "sphere", "arb"};
}

TEST(VolumetricToolsTests, MacroscopicAverageFiltersOscillationAndComputesWorkFunction) {
  const core::VolumetricGrid grid = makeSlabPotentialGrid();
  const auto res = PlanarAverageCalculator::compute(grid, 2, 2.0, -0.5);
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_EQ(res->positions_a.size(), 40U);
  EXPECT_NEAR(res->vacuum_level, 4.5, 1e-9);
  EXPECT_NEAR(res->bulk_level, -5.0, 1e-9);
  ASSERT_TRUE(res->work_function_ev.has_value());
  EXPECT_NEAR(res->work_function_ev.value(), 5.0, 1e-9);
}

TEST(VolumetricToolsTests, SlicesAndChargeDensityDifferenceSatisfyConservation) {
  const auto [grid_a, grid_b, grid_ab] = makeConservationGrids();

  const std::vector<core::VolumetricGrid> subs{grid_a, grid_b};
  const auto diff = PlanarAverageCalculator::chargeDensityDifference(grid_ab, subs);
  ASSERT_TRUE(diff.has_value()) << diff.error();
  EXPECT_NEAR(diff->integrate(), 0.0, 1e-10);

  const auto ortho = PlanarAverageCalculator::sliceOrthogonal(grid_a, 2, 0.25);
  ASSERT_TRUE(ortho.has_value()) << ortho.error();
  EXPECT_EQ(ortho->nu, 16U);
  EXPECT_EQ(ortho->nv, 16U);
  EXPECT_NEAR(ortho->max_value, 1.5, 1e-9);
  EXPECT_NEAR(ortho->min_value, 0.5, 1e-9);

  const auto plane = PlanarAverageCalculator::slicePlane(grid_a, {0.0, 0.0, 0.0}, {8.0, 0.0, 0.0},
                                                         {0.0, 8.0, 0.0}, 9, 9);
  ASSERT_TRUE(plane.has_value()) << plane.error();
  EXPECT_EQ(plane->values.size(), 81U);
  EXPECT_NEAR(plane->values[0], 1.5, 1e-6);
}

TEST(VolumetricToolsTests, BaderAnalyzerConservesChargeAndPartitionsAsymmetricDimer) {
  const core::VolumetricGrid grid = makeAsymmetricDimerGrid();
  const auto res = BaderAnalyzer::analyze(grid, BaderOptions{.vacuum_tolerance = 1e-10});
  ASSERT_TRUE(res.has_value()) << res.error();

  ASSERT_EQ(res->atoms.size(), 2U);
  EXPECT_EQ(res->num_maxima, 2U);

  const double sum_charge = res->atoms[0].charge + res->atoms[1].charge + res->vacuum_charge;
  EXPECT_NEAR(sum_charge, grid.integrate(), 1e-10);
  EXPECT_NEAR(res->total_charge, grid.integrate(), 1e-10);

  const double sum_vol = res->atoms[0].volume_a3 + res->atoms[1].volume_a3 +
                         static_cast<double>(res->vacuum_voxels) * grid.voxelVolume();
  EXPECT_NEAR(sum_vol, 1000.0, 1e-6);

  EXPECT_NEAR(res->atoms[0].charge, 6.0, 0.05);
  EXPECT_NEAR(res->atoms[1].charge, 2.0, 0.05);
}

std::pair<double, double> computeSphereMeshErrors(const IsosurfaceMesh &mesh, double radius) {
  double max_rad_err = 0.0;
  double max_norm_err = 0.0;
  for (size_t idx = 0; idx < mesh.vertices.size(); ++idx) {
    const auto &vert = mesh.vertices[idx];
    const double rel_x = static_cast<double>(vert[0]) - 5.0;
    const double rel_y = static_cast<double>(vert[1]) - 5.0;
    const double rel_z = static_cast<double>(vert[2]) - 5.0;
    max_rad_err = std::max(max_rad_err, std::abs(std::sqrt(rel_x * rel_x + rel_y * rel_y +
                                                           rel_z * rel_z) -
                                                 radius));

    const auto &norm = mesh.normals[idx];
    const double nlen = std::sqrt(static_cast<double>(norm[0]) * norm[0] +
                                  static_cast<double>(norm[1]) * norm[1] +
                                  static_cast<double>(norm[2]) * norm[2]);
    max_norm_err = std::max(max_norm_err, std::abs(nlen - 1.0));
  }
  return {max_rad_err, max_norm_err};
}

TEST(VolumetricToolsTests, IsosurfaceExtractorMatchesAnalyticSphereAreaAndVolume) {
  constexpr double RADIUS = 2.5;
  const core::VolumetricGrid grid = makeSphereGrid(RADIUS);
  const auto mesh = IsosurfaceExtractor::extract(grid, 0.0);
  ASSERT_TRUE(mesh.has_value()) << mesh.error();

  EXPECT_EQ(mesh->vertices.size(), mesh->normals.size());
  EXPECT_FALSE(mesh->triangles.empty());

  const double exact_area = 4.0 * std::numbers::pi * RADIUS * RADIUS;
  const double exact_vol = (4.0 / 3.0) * std::numbers::pi * RADIUS * RADIUS * RADIUS;
  EXPECT_NEAR(mesh->surface_area_a2, exact_area, exact_area * 0.05);
  EXPECT_NEAR(mesh->enclosed_volume_a3, exact_vol, exact_vol * 0.05);

  const auto [max_rad_err, max_norm_err] = computeSphereMeshErrors(mesh.value(), RADIUS);
  EXPECT_LT(max_rad_err, 0.15);
  EXPECT_LT(max_norm_err, 1e-4);
}

TEST(VolumetricToolsTests, IsosurfaceExtractorReturnsEmptyForOutOfRangeIsovalue) {
  const core::VolumetricGrid grid = makeSphereGrid(2.5);
  const auto empty_mesh = IsosurfaceExtractor::extract(grid, 100.0);
  ASSERT_TRUE(empty_mesh.has_value());
  EXPECT_TRUE(empty_mesh->triangles.empty());
}

} // namespace
} // namespace correlation::calculators::volumetric
