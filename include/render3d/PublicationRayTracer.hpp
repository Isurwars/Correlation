/**
 * @file PublicationRayTracer.hpp
 * @brief Progressive BVH-accelerated Monte Carlo ray-traced Ambient Occlusion and Path-Traced
 * publication renderer for journal-quality atomistic figures.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "render3d/Camera3D.hpp"
#include "render3d/Scene3D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::render3d {

/**
 * @struct PublicationRenderParams
 * @brief Quality, lighting, material, and thin-lens camera parameters for publication rendering.
 */
struct PublicationRenderParams {
  std::uint32_t samples_per_pixel{8U}; ///< Stratified anti-aliasing / path samples per pixel.
  std::uint32_t ao_samples{8U};        ///< Cosine-weighted hemisphere AO rays per primary hit.
  float ao_radius{8.0F};               ///< Ambient occlusion ray max distance (Angstroms).
  float ao_strength{0.75F};            ///< AO darkening weight in [0, 1].
  std::uint32_t max_bounces{2U}; ///< Secondary reflection/bounce depth (0 = AO + direct only).
  float roughness{0.35F};        ///< Microfacet roughness in [0.05, 1.0].
  float metallic{0.10F};         ///< Metallic Fresnel reflectance weight in [0, 1].
  std::array<float, 3> key_light_dir{0.45F, 0.70F, 0.55F}; ///< Key directional light vector.
  float key_light_intensity{1.15F};                        ///< Key light radiance multiplier.
  float ambient_intensity{0.45F};                          ///< Hemisphere sky ambient intensity.
  float soft_shadow_angle_deg{4.0F}; ///< Angular radius of key light for soft shadow sampling.
  float dof_aperture{0.0F};          ///< Thin-lens aperture radius (0 = pinhole sharp).
  float dof_focus_distance{0.0F};    ///< Focus distance (0 = camera.distance()).
  RgbaColor background_color{.r = 255, .g = 255, .b = 255, .a = 255}; ///< Publication background.
  bool render_bonds{true};
  bool render_meshes{true};
  bool render_arrows{true};
};

/**
 * @struct PublicationRenderResult
 * @brief Rendered RGBA8 publication image and ray-tracing telemetry.
 */
struct PublicationRenderResult {
  std::uint32_t width{0U};
  std::uint32_t height{0U};
  std::vector<std::uint8_t>
      rgba_pixels; ///< Contiguous row-major RGBA8 buffer (width * height * 4).
  std::uint32_t samples_accumulated{0U};
  double hit_fraction{0.0}; ///< Fraction of primary pixels hitting scene geometry.
};

/**
 * @class PublicationRayTracer
 * @brief TBB-parallel iterative BVH ray tracer producing publication-grade figures with true
 * ray-traced Ambient Occlusion, soft shadows, PBR shading, and thin-lens depth of field.
 */
class PublicationRayTracer {
public:
  /**
   * @brief Renders a Scene3D from camera using iterative BVH ray tracing.
   * @param[in] scene Atomistic scene containing atoms, bonds, meshes, arrows, and slice plane.
   * @param[in] camera Active perspective or orthographic camera.
   * @param[in] width Output image width in pixels.
   * @param[in] height Output image height in pixels.
   * @param[in] params Rendering quality, lighting, material, and DoF parameters.
   * @return PublicationRenderResult with RGBA8 framebuffer and telemetry.
   */
  [[nodiscard]] static PublicationRenderResult render(const Scene3D &scene, const Camera3D &camera,
                                                      std::uint32_t width, std::uint32_t height,
                                                      PublicationRenderParams params = {});
};

} // namespace correlation::render3d
