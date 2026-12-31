/**
 * @file VolumetricSceneAdapterTests.cpp
 * @brief Unit tests for VolumetricSceneAdapter attaching positive/negative isosurfaces to Scene3D.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/VolumetricSceneAdapter.hpp"

#include <cmath>
#include <gtest/gtest.h>

namespace correlation::render3d {
namespace {

[[nodiscard]] core::VolumetricGrid makeDipoleGaussianGrid() {
  core::Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
  core::VolumetricGrid grid(cell, {12U, 12U, 12U}, "charge_diff", "e/A^3");
  for (size_t ix = 0U; ix < 12U; ++ix) {
    for (size_t iy = 0U; iy < 12U; ++iy) {
      for (size_t iz = 0U; iz < 12U; ++iz) {
        const double x = (static_cast<double>(ix) / 12.0) * 10.0;
        const double y = (static_cast<double>(iy) / 12.0) * 10.0;
        const double z = (static_cast<double>(iz) / 12.0) * 10.0;
        const double r1_sq = (x - 3.0) * (x - 3.0) + (y - 5.0) * (y - 5.0) + (z - 5.0) * (z - 5.0);
        const double r2_sq = (x - 7.0) * (x - 7.0) + (y - 5.0) * (y - 5.0) + (z - 5.0) * (z - 5.0);
        grid.at(ix, iy, iz) = std::exp(-r1_sq / 1.5) - std::exp(-r2_sq / 1.5);
      }
    }
  }
  return grid;
}

TEST(VolumetricSceneAdapterTests, AttachesPositiveAndSymmetricNegativeIsosurfaceMeshes) {
  const auto grid = makeDipoleGaussianGrid();
  Scene3D scene;

  VolumetricVisualOptions opts{};
  opts.isovalue = 0.25;
  opts.symmetric_negative = true;
  opts.opacity = 0.55F;

  const auto attached = VolumetricSceneAdapter::attachIsosurface(scene, grid, opts);
  ASSERT_TRUE(attached.has_value()) << attached.error();
  EXPECT_EQ(*attached, 2U);
  ASSERT_EQ(scene.meshes().size(), 2U);
  EXPECT_EQ(scene.meshes()[0].name, "isosurface_pos");
  EXPECT_EQ(scene.meshes()[1].name, "isosurface_neg");
  EXPECT_GT(scene.meshes()[0].indices.size(), 0U);
  EXPECT_GT(scene.meshes()[1].indices.size(), 0U);
  EXPECT_NEAR(scene.meshes()[0].opacity, 0.55F, 1e-5F);
}

} // namespace
} // namespace correlation::render3d
