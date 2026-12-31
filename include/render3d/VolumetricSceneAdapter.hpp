/**
 * @file VolumetricSceneAdapter.hpp
 * @brief Bridges VolumetricGrid isosurface meshes (IsosurfaceExtractor) into Scene3D MeshInstances
 *        for unified Vulkan viewport and TBB BVH publication ray-traced rendering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/volumetric/IsosurfaceExtractor.hpp"
#include "core/VolumetricGrid.hpp"
#include "render3d/Scene3D.hpp"

#include <expected>
#include <string>

namespace correlation::render3d {

/**
 * @struct VolumetricVisualOptions
 * @brief Styling and threshold options for attaching VolumetricGrid isosurfaces to Scene3D.
 */
struct VolumetricVisualOptions {
  double isovalue{0.05};             ///< Primary positive isovalue threshold.
  bool symmetric_negative{false};    ///< Also extract and attach the -isovalue lobe (e.g. delta-rho/spin).
  RgbaColor positive_color{.r = 240, .g = 195, .b = 60, .a = 255};  ///< Positive lobe RGBA color.
  RgbaColor negative_color{.r = 70, .g = 165, .b = 240, .a = 255};  ///< Negative lobe RGBA color.
  float opacity{0.62F};              ///< Translucent surface opacity in [0, 1].
  bool wireframe{false};             ///< Optional wireframe display mode.
  std::string name_prefix{"isosurface"}; ///< MeshInstance name prefix.
};

/**
 * @class VolumetricSceneAdapter
 * @brief Stateless adapter converting VolumetricGrid / IsosurfaceMesh into Scene3D MeshInstances.
 */
class VolumetricSceneAdapter {
public:
  /**
   * @brief Converts an extracted IsosurfaceMesh into a Scene3D MeshInstance.
   */
  [[nodiscard]] static MeshInstance
  toMeshInstance(const calculators::volumetric::IsosurfaceMesh &iso, std::string name,
                 RgbaColor color, float opacity = 0.62F, bool wireframe = false);

  /**
   * @brief Extracts positive (and optional symmetric negative) isosurfaces from `grid`
   *        and appends them as MeshInstances to `scene`.
   * @return Number of non-empty MeshInstances attached to `scene`, or an error string.
   */
  [[nodiscard]] static std::expected<size_t, std::string>
  attachIsosurface(Scene3D &scene, const core::VolumetricGrid &grid,
                   const VolumetricVisualOptions &opts = {});
};

} // namespace correlation::render3d
