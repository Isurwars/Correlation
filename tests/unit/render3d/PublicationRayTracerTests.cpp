/**
 * @file PublicationRayTracerTests.cpp
 * @brief Physical and visual validation tests for BVH PublicationRayTracer (ray-traced AO
 * monotonicity, soft shadow occlusion, PBR shading, and clean background).
 */

#include "core/Cell.hpp"
#include "render3d/Camera3D.hpp"
#include "render3d/PublicationRayTracer.hpp"
#include "render3d/Scene3D.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>

using namespace correlation;
using namespace correlation::render3d;

namespace {

[[nodiscard]] double centerLuminance(const PublicationRenderResult &res) noexcept {
  const std::size_t off =
      (((static_cast<std::size_t>(res.height) / 2U) * static_cast<std::size_t>(res.width)) +
       (static_cast<std::size_t>(res.width) / 2U)) *
      4U;
  return (0.299 * static_cast<double>(res.rgba_pixels[off + 0U])) +
         (0.587 * static_cast<double>(res.rgba_pixels[off + 1U])) +
         (0.114 * static_cast<double>(res.rgba_pixels[off + 2U]));
}

[[nodiscard]] Camera3D makeFrontCamera(std::uint32_t dim) noexcept {
  Camera3D cam;
  cam.setTarget({0.0F, 0.0F, 0.0F});
  cam.setDistance(10.0F);
  cam.setViewport(static_cast<float>(dim), static_cast<float>(dim));
  return cam;
}

} // namespace

TEST(PublicationRayTracerTests, AmbientOcclusionDarkensOccludedSphereAndPreservesWhiteBackground) {
  core::Cell open_cell;
  open_cell.addAtom("Cu", {0.0, 0.0, 0.0});
  const auto open_scene = Scene3D::fromCell(open_cell, 1.05, false, false);
  open_scene->setAtomScale(1.0F);

  // Add a surrounding ring of occluder atoms around the central atom (not blocking camera ray)
  core::Cell occluded_cell;
  occluded_cell.addAtom("Cu", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                               static_cast<real_t>(0.0)});
  occluded_cell.addAtom("Cu", {static_cast<real_t>(2.1), static_cast<real_t>(0.0),
                               static_cast<real_t>(1.2)});
  occluded_cell.addAtom("Cu", {static_cast<real_t>(-2.1), static_cast<real_t>(0.0),
                               static_cast<real_t>(1.2)});
  occluded_cell.addAtom("Cu", {static_cast<real_t>(0.0), static_cast<real_t>(2.1),
                               static_cast<real_t>(1.2)});
  occluded_cell.addAtom("Cu", {static_cast<real_t>(0.0), static_cast<real_t>(-2.1),
                               static_cast<real_t>(1.2)});
  const auto occluded_scene = Scene3D::fromCell(occluded_cell, 1.05, false, false);
  occluded_scene->setAtomScale(1.0F);

  PublicationRenderParams params;
  params.samples_per_pixel = 4U;
  params.ao_samples = 16U;
  params.ao_radius = 6.0F;
  params.ao_strength = 0.90F;
  params.key_light_intensity = 0.0F; // Pure ambient + AO test
  params.ambient_intensity = 0.90F;
  params.background_color = {.r = 255, .g = 255, .b = 255, .a = 255};

  const Camera3D cam = makeFrontCamera(64U);
  const auto open_img = PublicationRayTracer::render(*open_scene, cam, 64U, 64U, params);
  const auto occ_img = PublicationRayTracer::render(*occluded_scene, cam, 64U, 64U, params);

  EXPECT_EQ(open_img.rgba_pixels.size(), 64UL * 64UL * 4UL);
  EXPECT_GT(open_img.hit_fraction, 0.02);
  // Corner pixel (0, 0) must be exact clean white publication background
  EXPECT_EQ(open_img.rgba_pixels[0], 255U);
  EXPECT_EQ(open_img.rgba_pixels[1], 255U);
  EXPECT_EQ(open_img.rgba_pixels[2], 255U);
  // Occluded central sphere must be strictly darker than isolated sphere under ray-traced AO!
  EXPECT_LT(centerLuminance(occ_img), centerLuminance(open_img) - 10.0);
}

TEST(PublicationRayTracerTests, SoftShadowCasterDarkensShadowedAtom) {
  core::Cell lit_cell;
  lit_cell.addAtom("Si", {0.0, 0.0, 0.0});
  const auto lit_scene = Scene3D::fromCell(lit_cell, 1.05, false, false);
  lit_scene->setAtomScale(1.0F);

  core::Cell shadowed_cell;
  shadowed_cell.addAtom("Si", {0.0, 0.0, 0.0});
  // Place blocker directly along key light direction (0, 1, 0.5)
  shadowed_cell.addAtom("Si", {0.0, 3.0, 1.5});
  const auto shadowed_scene = Scene3D::fromCell(shadowed_cell, 1.05, false, false);
  shadowed_scene->setAtomScale(1.0F);

  PublicationRenderParams params;
  params.samples_per_pixel = 4U;
  params.ao_samples = 0U;
  params.key_light_dir = {0.0F, 1.0F, 0.5F};
  params.key_light_intensity = 1.2F;
  params.ambient_intensity = 0.2F;
  params.soft_shadow_angle_deg = 2.0F;

  const Camera3D cam = makeFrontCamera(64U);
  const auto lit_img = PublicationRayTracer::render(*lit_scene, cam, 64U, 64U, params);
  const auto shad_img = PublicationRayTracer::render(*shadowed_scene, cam, 64U, 64U, params);

  EXPECT_LT(centerLuminance(shad_img), centerLuminance(lit_img) - 20.0);
}
